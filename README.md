# Erdős Problem #368 — Exact 200-Smooth Consecutive-Pair Census & Unconditional Global Minimum to $10^{14}$

## Problem Statement
For $n \ge 1$, let $F(n) = P^+(n(n+1))$ denote the largest prime factor of $n(n+1)$. Erdős Problem #<!-- const:problem -->368<!-- /const --> asks for the true order of magnitude of the minimal growth of $F(n)$ — in particular, whether $F(n) \gg (\log n)^2$ as $n \to \infty$, or how small $F(n) / (\log n)^2$ can become.

## Summary of Results (10,000× Extension Past $10^{10}$)
Building on the prior census up to $10^{10}$ (`davidbp87-droid/erdos-368-largest-prime-factor`, Dec 2026), we compute the **exact census of all <!-- const:smooth_bound -->200<!-- /const -->-smooth consecutive pairs** $(n, n+1)$ up to **$X = $<!-- const:cutoff_X -->10^{14}<!-- /const -->** (a **10,000× extension**) using two completely independent C++20 engines, agreeing bit-for-bit on all counts, decade minima, global ratio records, and order-independent `splitmix64` XOR/SUM digests:

| Cutoff $X$ | $\Psi(X+1, 200)$ | $\#\{n \le X : F(n) \le 100\}$ | $\#\{n \le X : F(n) \le 200\}$ | `XOR` digest | `SUM` digest |
|---:|---:|---:|---:|:---:|:---:|
| $10^8$ | 2,704,817 | 9,487 | 71,034 | `f8ffefbb628b9077` | `c85c63dcabf3153f` |
| $10^{10}$ *(prior baseline)* | 38,664,040 | <!-- const:baseline_tot100_1e10 -->12,149<!-- /const --> | <!-- const:baseline_tot200_1e10 -->155,021<!-- /const --> | `e5f0a226482932fc` | `7cc495039f5bfd42` |
| $10^{12}$ *(100×)* | 446,193,485 | 13,110 | 241,171 | `52be5a44f1ca8ff6` | `fff0c94a078bf6a0` |
| $10^{13}$ *(1,000×)* | 1,417,712,685 | 13,258 | 275,357 | `7186f62191d172ac` | `8cb36c9a6b5ea8a8` |
| **$10^{14}$ *(10,000×)*** | **<!-- const:psi_1e14_plus_1_200 -->4,331,437,068<!-- /const -->** | **<!-- const:tot100_1e14 -->13,339<!-- /const -->** | **<!-- const:tot200_1e14 -->301,561<!-- /const -->** | `<!-- const:xor_digest_1e14 -->4f43a6ef77e9bda1<!-- /const -->` | `<!-- const:sum_digest_1e14 -->d94521b722b38f15<!-- /const -->` |

### Three New Global Ratio Records & Unconditional Global Minimum on $[100, 10^{14}]$
The prior global minimum on $[100, 10^{10}]$ was $F(1{,}611{,}308{,}699)/(\ln n)^2 = 0.068972690418$ ($F = 31$). Extending to $10^{14}$ uncovers **three successive new global records**:

| $n$ | $F(n)$ | $F(n)/(\ln n)^2$ | Exact factorizations of $n$ and $n+1$ |
|---:|---:|---:|:---|
| 5,909,760 | 19 | `0.078152612269` | $2^8 \cdot 3^5 \cdot 5 \cdot 19$ and $11^2 \cdot 13^2 \cdot 17^2$ *(prior)* |
| 11,859,210 | 19 | `0.071611911475` | $2 \cdot 3^4 \cdot 5 \cdot 11^4$ and $7 \cdot 13 \cdot 19^4$ *(prior)* |
| 1,611,308,699 | 31 | `0.068972690418` | $7^4 \cdot 11 \cdot 13^2 \cdot 19^2$ and $2^2 \cdot 3^6 \cdot 5^2 \cdot 23 \cdot 31^2$ *(prior)* |
| **45,105,689,160** | **41** | **`0.068125269852`** | $2^3 \cdot 3^5 \cdot 5 \cdot 7 \cdot 19 \cdot 23 \cdot 37 \cdot 41$ and $13^2 \cdot 17^2 \cdot 31^4$ *(new #1)* |
| **63,927,525,375** | **41** | **`0.066228915038`** | $3^3 \cdot 5^3 \cdot 7^7 \cdot 23$ and $2^{13} \cdot 11^4 \cdot 13 \cdot 41$ *(new #2)* |
| **<!-- const:global_min_n -->421,138,799,639<!-- /const -->** | **<!-- const:global_min_F -->43<!-- /const -->** | **`<!-- const:global_min_ratio -->0.060019738586<!-- /const -->`** | $17 \cdot 19 \cdot 23^2 \cdot 31 \cdot 43^3$ and $2^3 \cdot 3^5 \cdot 5 \cdot 13^4 \cdot 37 \cdot 41$ *(new global min)* |

**Unconditional completeness:** Any $n \le 10^{14}$ with $F(n) > 200$ has $F(n) \ge $<!-- const:next_prime_above_bound -->211<!-- /const -->, hence
$$\frac{F(n)}{(\ln n)^2} \ge \frac{211}{(14 \ln 10)^2} \approx 0.203048 > 0.060019738586.$$
Therefore $n = 421{,}138{,}799{,}639$ ($F = 43$) is **unconditionally** the global minimizer of $F(n)/(\ln n)^2$ over all $n \in [100, 10^{14}]$.

### Decade-by-Decade Breakdown
| Decade | $d_{100}$ | $d_{200}$ | $\text{cum}_{100}$ | $\text{cum}_{200}$ | Decade minimizer $n$ | $F(n)$ | $F(n)/(\ln n)^2$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| $[10^0, 10^1)$ | 9 | 9 | 9 | 9 | — | — | — |
| $[10^1, 10^2)$ | 90 | 90 | 99 | 99 | — | — | — |
| $[10^2, 10^3)$ | 336 | 532 | 435 | 631 | 224 | 7 | 0.239022768464 |
| $[10^3, 10^4)$ | 898 | 1,990 | 1,333 | 2,621 | 4,374 | 7 | 0.099598826967 |
| $[10^4, 10^5)$ | 1,561 | 5,414 | 2,894 | 8,035 | 89,375 | 19 | 0.146183537673 |
| $[10^5, 10^6)$ | 2,176 | 11,737 | 5,070 | 19,772 | 123,200 | 13 | 0.094617659625 |
| $[10^6, 10^7)$ | 2,335 | 20,528 | 7,405 | 40,300 | 5,909,760 | 19 | 0.078152612269 |
| $[10^7, 10^8)$ | 2,082 | 30,734 | 9,487 | 71,034 | 11,859,210 | 19 | 0.071611911475 |
| $[10^8, 10^9)$ | 1,583 | 39,288 | 11,070 | 110,322 | 370,256,249 | 31 | 0.079638023203 |
| $[10^9, 10^{10})$ | 1,079 | 44,699 | 12,149 | 155,021 | 1,611,308,699 | 31 | 0.068972690418 |
| $[10^{10}, 10^{11})$ | 622 | 45,022 | 12,771 | 200,043 | 63,927,525,375 | 41 | 0.066228915038 |
| $[10^{11}, 10^{12})$ | 339 | 41,128 | 13,110 | 241,171 | 421,138,799,639 | 43 | **0.060019738586** |
| $[10^{12}, 10^{13})$ | 148 | 34,186 | 13,258 | 275,357 | 1,109,496,723,125 | 47 | 0.061100362109 |
| $[10^{13}, 10^{14})$ | 81 | 26,204 | 13,339 | 301,561 | 20,628,591,204,480 | 59 | 0.062773001560 |

Notably, the per-decade count $d_{200}$ peaks in $[10^{10}, 10^{11})$ at `45,022` and declines steadily thereafter (`41,128` -> `34,186` -> `26,204`), consistent with Størmer's theorem (there are only finitely many 200-smooth consecutive pairs in total).

## Dual Independent Implementations
- `src/e368_a.cpp`: Even/odd prime split (23 + 23 primes $\le 200$), iterative smooth-list generation, symmetric $\sqrt{R+1}$ window enumeration in forward window order (121.11s at $10^{14}$ on 2 cores).
- `src/e368_b.cpp`: Low/high prime split (primes $\le 43$ vs $47..199$), recursive DFS generation, symmetric $\sqrt{R+1}$ enumeration on a different window grid in reverse order (121.16s at $10^{14}$ on 2 cores).

## Verification
```sh
python3 verify.py
python3 verify.py --self-test
```
Both commands use Python 3 standard library only and finish in `< 1 s`.
