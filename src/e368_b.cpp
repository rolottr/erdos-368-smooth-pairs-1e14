// Engine B for Erdos #368: COMPLETELY INDEPENDENT Low/High prime split (primes <= 43 vs primes 47..199),
// recursive DFS generation + symmetric sqrt(R1) enumeration + reverse window scheduling!
// Cross-checks Psi(X+1,200), every decade count/minimum, every record, and order-independent XOR/SUM digests.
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
static constexpr int SPLIT = 14; // Low: 14 primes (2..43), High: 32 primes (47..199)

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

static void dfs_smooth(const std::vector<u32>& ps, size_t idx, u64 cur, u8 mp, u64 lim, std::vector<u64>& out) {
    out.push_back((cur << 8) | mp);
    for (size_t i = idx; i < ps.size(); ++i) {
        u32 p = ps[i];
        u128 v = (u128)cur * p;
        while (v <= lim) {
            dfs_smooth(ps, i + 1, (u64)v, (u8)p, lim, out);
            v *= p;
        }
    }
}

static void gen_dfs_unpacked(const std::vector<u32>& ps, u64 lim,
                             std::vector<u64>& vals, std::vector<u8>& mps) {
    std::vector<u64> tmp;
    dfs_smooth(ps, 0, 1, 1, lim, tmp);
    std::sort(tmp.begin(), tmp.end());
    vals.resize(tmp.size());
    mps.resize(tmp.size());
    for (size_t i = 0; i < tmp.size(); ++i) {
        vals[i] = tmp[i] >> 8;
        mps[i] = (u8)(tmp[i] & 0xFF);
    }
}

struct WinRes {
    u64 psi = 0;
    u64 cnt100[16] = {0}, cnt200[16] = {0};
    double min_rat[16];
    u64 min_n[16] = {0};
    u32 min_F[16] = {0};
    u64 xor_h = 0, sum_h = 0;
    std::vector<std::pair<u64, u32>> low_cands;
    WinRes() { for (int i = 0; i < 16; ++i) min_rat[i] = 1e9; }
};

static inline int decade_of(u64 n) {
    int d = 0; u64 t = 10;
    while (n >= t && d < 15) { t *= 10; ++d; }
    return d;
}

int main(int argc, char** argv) {
    u64 X = (argc >= 2) ? std::strtoull(argv[1], nullptr, 10) : 100000000ULL;
    auto t0 = std::chrono::steady_clock::now();

    std::vector<u32> p_lo(PRIMES, PRIMES + SPLIT);
    std::vector<u32> p_hi(PRIMES + SPLIT, PRIMES + NP);
    std::vector<u64> lv, hv;
    std::vector<u8> lm, hm;
    gen_dfs_unpacked(p_lo, X + 1, lv, lm);
    gen_dfs_unpacked(p_hi, X + 1, hv, hm);

    auto t1 = std::chrono::steady_clock::now();
    std::printf("ENGINE=B X=%llu |Slo|=%zu |Shi|=%zu prep_s=%.3f\n",
                (unsigned long long)X, lv.size(), hv.size(),
                std::chrono::duration<double>(t1 - t0).count());
    std::fflush(stdout);

    // Different window grid, reverse order
    std::vector<std::pair<u64, u64>> wins;
    u64 cur = 1;
    while (cur <= X) {
        u64 step = std::max<u64>(777777ULL, cur / 150ULL);
        if (X >= 100000000000ULL) step = std::min<u64>(step, X / 500ULL);
        u64 nxt = std::min<u64>(X, cur + step - 1);
        wins.push_back({cur, nxt});
        cur = nxt + 1;
    }

    std::atomic<int64_t> next_w{(int64_t)wins.size() - 1};
    WinRes wres[2];

    auto worker = [&](int tid) {
        WinRes& out = wres[tid];
        std::vector<u64> buf;
        buf.reserve(4000000);
        const u64* lv_p = lv.data(); const u8* lm_p = lm.data(); const size_t nl = lv.size();
        const u64* hv_p = hv.data(); const u8* hm_p = hm.data(); const size_t nh = hv.size();

        while (true) {
            int64_t wi = next_w.fetch_sub(1);
            if (wi < 0) break;
            u64 L = wins[(size_t)wi].first;
            u64 R = wins[(size_t)wi].second;
            u64 R1 = R + 1;
            u64 S = isqrt64(R1);
            buf.clear();

            // Case 1: u in Slo with u <= S
            for (size_t i = 0; i < nl && lv_p[i] <= S; ++i) {
                u64 u = lv_p[i];
                u8 mp_u = lm_p[i];
                u64 vlo = (L + u - 1) / u;
                u64 vhi = R1 / u;
                if (vlo > vhi) continue;
                size_t j = (size_t)(std::lower_bound(hv_p, hv_p + nh, vlo) - hv_p);
                while (j < nh && hv_p[j] <= vhi) {
                    u8 mp = mp_u > hm_p[j] ? mp_u : hm_p[j];
                    buf.push_back(((u * hv_p[j]) << 8) | mp);
                    ++j;
                }
            }
            // Case 2: v in Shi with v <= S, u > S
            for (size_t j = 0; j < nh && hv_p[j] <= S; ++j) {
                u64 v = hv_p[j];
                u8 mp_v = hm_p[j];
                u64 ulo = std::max<u64>(S + 1, (L + v - 1) / v);
                u64 uhi = R1 / v;
                if (ulo > uhi) continue;
                size_t i = (size_t)(std::lower_bound(lv_p, lv_p + nl, ulo) - lv_p);
                while (i < nl && lv_p[i] <= uhi) {
                    u8 mp = lm_p[i] > mp_v ? lm_p[i] : mp_v;
                    buf.push_back(((lv_p[i] * v) << 8) | mp);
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

    std::thread ta(worker, 0), tb(worker, 1);
    ta.join(); tb.join();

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
    u64 cum100 = 0, cum200 = 0;
    for (int d = 0; d < 16; ++d) {
        cum100 += c100[d];
        cum200 += c200[d];
        if (c200[d] > 0) {
            std::printf("B_DEC d=%2d [10^%d,10^%d) d100=%llu d200=%llu cum100=%llu cum200=%llu min=%.12f@%llu(F=%u)\n",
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
            std::printf("B_REC n=%llu F=%u rat=%.12f\n", (unsigned long long)n, F, rat);
        }
    }
    auto t2 = std::chrono::steady_clock::now();
    std::printf("B_DONE X=%llu psi_X1=%llu tot100=%llu tot200=%llu XOR=%016llx SUM=%016llx total_s=%.3f\n",
                (unsigned long long)X, (unsigned long long)psi,
                (unsigned long long)cum100, (unsigned long long)cum200,
                (unsigned long long)(wres[0].xor_h ^ wres[1].xor_h),
                (unsigned long long)(wres[0].sum_h + wres[1].sum_h),
                std::chrono::duration<double>(t2 - t0).count());
    return 0;
}
