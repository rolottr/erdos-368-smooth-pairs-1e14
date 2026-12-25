// Engine A for Erdos #368: Exact census of all 200-smooth consecutive pairs (n, n+1) up to X.
// Method: Even/Odd prime split (23 + 23 primes <= 200) -> sorted factor lists Se, So,
// symmetric sqrt(R1) window enumeration (u <= sqrt(R1) or v <= sqrt(R1)) over fine windows [L, R]
// with 1-element right overlap (2 threads). Peak RAM stays well under 2 GB even at X = 10^13.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;
using u128 = __uint128_t;

static constexpr int NP = 46;
static constexpr u32 PRIMES[NP] = {
    2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,
    101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199
};

static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline u64 isqrt64(u64 x) {
    u64 r = (u64)std::sqrt((long double)x);
    while ((u128)(r + 1) * (r + 1) <= x) ++r;
    while ((u128)r * r > x) --r;
    return r;
}

static void gen_half_unpacked(const std::vector<u32>& ps, u64 X,
                              std::vector<u64>& vals, std::vector<u8>& mps) {
    std::vector<u64> cur = {(1ULL << 8) | 1ULL};
    for (u32 p : ps) {
        size_t sz = cur.size();
        for (size_t i = 0; i < sz; ++i) {
            u64 v = cur[i] >> 8;
            u128 w = (u128)v * p;
            while (w <= X) {
                cur.push_back(((u64)w << 8) | (u64)p);
                w *= p;
            }
        }
    }
    std::sort(cur.begin(), cur.end());
    vals.resize(cur.size());
    mps.resize(cur.size());
    for (size_t i = 0; i < cur.size(); ++i) {
        vals[i] = cur[i] >> 8;
        mps[i] = (u8)(cur[i] & 0xFF);
    }
}

struct WinRes {
    u64 psi = 0;
    u64 cnt100[16] = {0};
    u64 cnt200[16] = {0};
    double min_rat[16];
    u64 min_n[16] = {0};
    u32 min_F[16] = {0};
    u64 xor_h = 0, sum_h = 0;
    std::vector<std::pair<u64, u32>> low_cands;
    WinRes() { for (int i = 0; i < 16; ++i) min_rat[i] = 1e9; }
};

static inline int decade_of(u64 n) {
    int d = 0;
    u64 t = 10;
    while (n >= t && d < 15) { t *= 10; ++d; }
    return d;
}

int main(int argc, char** argv) {
    u64 X = (argc >= 2) ? std::strtoull(argv[1], nullptr, 10) : 100000000ULL;
    auto t0 = std::chrono::steady_clock::now();

    std::vector<u32> pe, po;
    for (int i = 0; i < NP; ++i) {
        if (i % 2 == 0) pe.push_back(PRIMES[i]);
        else po.push_back(PRIMES[i]);
    }
    std::vector<u64> ev, ov;
    std::vector<u8> em, om;
    gen_half_unpacked(pe, X + 1, ev, em);
    gen_half_unpacked(po, X + 1, ov, om);
    auto t1 = std::chrono::steady_clock::now();
    std::printf("ENGINE=A X=%llu |Se|=%zu |So|=%zu prep_s=%.3f\n",
                (unsigned long long)X, ev.size(), ov.size(),
                std::chrono::duration<double>(t1 - t0).count());
    std::fflush(stdout);

    std::vector<std::pair<u64, u64>> wins;
    u64 cur = 1;
    while (cur <= X) {
        u64 step = std::max<u64>(1000000ULL, cur / 120ULL);
        if (X >= 100000000000ULL) step = std::min<u64>(step, X / 400ULL);
        u64 nxt = std::min<u64>(X, cur + step - 1);
        wins.push_back({cur, nxt});
        cur = nxt + 1;
    }

    std::atomic<size_t> next_w{0};
    WinRes wres[2];

    auto worker = [&](int tid) {
        WinRes& out = wres[tid];
        std::vector<u64> buf;
        buf.reserve(4000000);
        const u64* ev_p = ev.data(); const u8* em_p = em.data(); const size_t ne = ev.size();
        const u64* ov_p = ov.data(); const u8* om_p = om.data(); const size_t no = ov.size();

        while (true) {
            size_t wi = next_w.fetch_add(1);
            if (wi >= wins.size()) break;
            u64 L = wins[wi].first;
            u64 R = wins[wi].second;
            u64 R1 = R + 1;
            u64 S = isqrt64(R1);
            buf.clear();

            // Case 1: u <= S, all v in [ceil(L/u), floor(R1/u)]
            for (size_t i = 0; i < ne && ev_p[i] <= S; ++i) {
                u64 u = ev_p[i];
                u8 mp_u = em_p[i];
                u64 vlo = (L + u - 1) / u;
                u64 vhi = R1 / u;
                if (vlo > vhi) continue;
                size_t j = (size_t)(std::lower_bound(ov_p, ov_p + no, vlo) - ov_p);
                while (j < no && ov_p[j] <= vhi) {
                    u8 mp = mp_u > om_p[j] ? mp_u : om_p[j];
                    buf.push_back(((u * ov_p[j]) << 8) | mp);
                    ++j;
                }
            }
            // Case 2: v <= S, u in [max(S+1, ceil(L/v)), floor(R1/v)] (disjoint from Case 1!)
            for (size_t j = 0; j < no && ov_p[j] <= S; ++j) {
                u64 v = ov_p[j];
                u8 mp_v = om_p[j];
                u64 ulo = std::max<u64>(S + 1, (L + v - 1) / v);
                u64 uhi = R1 / v;
                if (ulo > uhi) continue;
                size_t i = (size_t)(std::lower_bound(ev_p, ev_p + ne, ulo) - ev_p);
                while (i < ne && ev_p[i] <= uhi) {
                    u8 mp = em_p[i] > mp_v ? em_p[i] : mp_v;
                    buf.push_back(((ev_p[i] * v) << 8) | mp);
                    ++i;
                }
            }

            std::sort(buf.begin(), buf.end());
            size_t bsz = buf.size();
            for (size_t i = 0; i < bsz; ++i) {
                u64 v = buf[i] >> 8;
                if (v <= R || (R == X && v == X + 1)) out.psi++;
            }
            for (size_t i = 0; i + 1 < bsz; ++i) {
                u64 n = buf[i] >> 8;
                if (n > R) break;
                if ((buf[i + 1] >> 8) == n + 1) {
                    u32 mp0 = (u32)(buf[i] & 0xFF);
                    u32 mp1 = (u32)(buf[i + 1] & 0xFF);
                    u32 F = mp0 > mp1 ? mp0 : mp1;
                    int d = decade_of(n);
                    out.cnt200[d]++;
                    if (F <= 100) out.cnt100[d]++;
                    u64 h = splitmix64((n << 8) ^ F);
                    out.xor_h ^= h;
                    out.sum_h += h;
                    if (n >= 100) {
                        double ln = std::log((double)n);
                        double rat = (double)F / (ln * ln);
                        if (rat < out.min_rat[d] || (rat == out.min_rat[d] && n < out.min_n[d])) {
                            out.min_rat[d] = rat; out.min_n[d] = n; out.min_F[d] = F;
                        }
                        if (rat < 0.085) out.low_cands.push_back({n, F});
                    }
                }
            }
        }
    };

    std::thread t_a(worker, 0), t_b(worker, 1);
    t_a.join(); t_b.join();

    u64 psi = wres[0].psi + wres[1].psi;
    u64 c100[16] = {0}, c200[16] = {0};
    double mrat[16]; u64 mn[16] = {0}; u32 mF[16] = {0};
    for (int d = 0; d < 16; ++d) {
        c100[d] = wres[0].cnt100[d] + wres[1].cnt100[d];
        c200[d] = wres[0].cnt200[d] + wres[1].cnt200[d];
        if (wres[0].min_rat[d] < wres[1].min_rat[d] ||
            (wres[0].min_rat[d] == wres[1].min_rat[d] && wres[0].min_n[d] < wres[1].min_n[d])) {
            mrat[d] = wres[0].min_rat[d]; mn[d] = wres[0].min_n[d]; mF[d] = wres[0].min_F[d];
        } else {
            mrat[d] = wres[1].min_rat[d]; mn[d] = wres[1].min_n[d]; mF[d] = wres[1].min_F[d];
        }
    }
    u64 xh = wres[0].xor_h ^ wres[1].xor_h;
    u64 sh = wres[0].sum_h + wres[1].sum_h;

    u64 cum100 = 0, cum200 = 0;
    for (int d = 0; d < 16; ++d) {
        cum100 += c100[d];
        cum200 += c200[d];
        if (c200[d] > 0) {
            std::printf("A_DEC d=%2d [10^%d,10^%d) d100=%llu d200=%llu cum100=%llu cum200=%llu min=%.12f@%llu(F=%u)\n",
                        d, d, d + 1, (unsigned long long)c100[d], (unsigned long long)c200[d],
                        (unsigned long long)cum100, (unsigned long long)cum200,
                        mrat[d], (unsigned long long)mn[d], mF[d]);
        }
    }
    std::vector<std::pair<u64, u32>> low = wres[0].low_cands;
    low.insert(low.end(), wres[1].low_cands.begin(), wres[1].low_cands.end());
    std::sort(low.begin(), low.end());
    double best = 1e9;
    for (auto [n, F] : low) {
        double ln = std::log((double)n);
        double rat = (double)F / (ln * ln);
        if (rat < best) {
            best = rat;
            std::printf("A_REC n=%llu F=%u rat=%.12f\n", (unsigned long long)n, F, rat);
        }
    }
    auto t2 = std::chrono::steady_clock::now();
    std::printf("A_DONE X=%llu psi_X1=%llu tot100=%llu tot200=%llu XOR=%016llx SUM=%016llx total_s=%.3f\n",
                (unsigned long long)X, (unsigned long long)psi,
                (unsigned long long)cum100, (unsigned long long)cum200,
                (unsigned long long)xh, (unsigned long long)sh,
                std::chrono::duration<double>(t2 - t0).count());
    return 0;
}
