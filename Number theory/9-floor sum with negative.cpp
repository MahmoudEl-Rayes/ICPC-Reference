// ============================================================================
// ADVANCED FLOOR SUM (LIKE-EUCLIDEAN ALGORITHMS)
// Supports arbitrary signed a, b (including negative), non-zero c, and any n.
// ============================================================================

#include <cassert>
#include <iostream>
#include <vector>

using namespace std;

const long long MOD = 1e9 + 7;

long long safe_mod(long long x) {
    x %= MOD;
    if (x < 0) x += MOD;
    return x;
}

long long power(long long base, long long exp) {
    long long res = 1;
    base = safe_mod(base);
    while (exp > 0) {
        if (exp & 1) res = (res * base) % MOD;
        base = (base * base) % MOD;
        exp >>= 1;
    }
    return res;
}

// True Euclidean floor division & non-negative remainder (requires c > 0)
long long floor_div(long long a, long long c) {
    long long q = a / c, r = a % c;
    if (r < 0) --q;
    return q;
}

long long floor_mod(long long a, long long c) {
    long long r = a % c;
    if (r < 0) r += c;
    return r;
}

// ----------------------------------------------------------------------------
// 1. Standard Exact Floor Sum (Inclusive up to n)
// Computes: Sum_{i=0..n} floor((a*i + b) / c)
// Uses __int128 to prevent overflow. Complexity: O(log(max(|a|, |c|)))
// ----------------------------------------------------------------------------
__int128 FloorSumAP(long long a, long long b, long long c, long long n) {
    assert(c != 0);
    if (n < 0) return 0;
    if (c < 0) { a = -a; b = -b; c = -c; }

    if (a == 0) {
        return (__int128)floor_div(b, c) * (n + 1);
    }
    if (a < 0 || b < 0 || a >= c || b >= c) {
        long long qa = floor_div(a, c), ra = floor_mod(a, c);
        long long qb = floor_div(b, c), rb = floor_mod(b, c);
        __int128 s1 = (__int128)n * (n + 1) / 2;
        return s1 * qa + (__int128)(n + 1) * qb + FloorSumAP(ra, rb, c, n);
    }

    long long m = ((__int128)a * n + b) / c;
    if (m == 0) return 0;
    return (__int128)m * n - FloorSumAP(c, c - b - 1, a, m - 1);
}

// ----------------------------------------------------------------------------
// 2. 3-Variable Like-Euclidean (Modulo MOD)
// Computes:
//   f = Sum_{i=0..n} floor((a*i + b) / c)
//   g = Sum_{i=0..n} i * floor((a*i + b) / c)
//   h = Sum_{i=0..n} floor((a*i + b) / c)^2
// Complexity: O(log(max(|a|, |c|)))
// ----------------------------------------------------------------------------
struct dat3 {
    long long f, g, h;
    dat3(long long f = 0, long long g = 0, long long h = 0) : f(f), g(g), h(h) {}
};

const long long INV2 = power(2, MOD - 2);
const long long INV6 = power(6, MOD - 2);

dat3 queryFloorSum3(long long a, long long b, long long c, long long n) {
    assert(c != 0);
    if (n < 0) return dat3(0, 0, 0);
    if (c < 0) { a = -a; b = -b; c = -c; }

    long long nm = safe_mod(n);
    long long s0 = (nm + 1) % MOD;
    long long s1 = nm * s0 % MOD * INV2 % MOD;
    long long s2 = nm * s0 % MOD * ((2 * nm + 1) % MOD) % MOD * INV6 % MOD;

    if (a == 0) {
        long long bc = safe_mod(floor_div(b, c));
        long long f = s0 * bc % MOD;
        long long g = s1 * bc % MOD;
        long long h = s0 * bc % MOD * bc % MOD;
        return dat3(f, g, h);
    }

    if (a < 0 || b < 0 || a >= c || b >= c) {
        long long qa = floor_div(a, c), ra = floor_mod(a, c);
        long long qb = floor_div(b, c), rb = floor_mod(b, c);
        dat3 nxt = queryFloorSum3(ra, rb, c, n);

        long long ac = safe_mod(qa);
        long long bc = safe_mod(qb);

        long long f = (nxt.f + ac * s1 + bc * s0) % MOD;
        long long g = (nxt.g + ac * s2 + bc * s1) % MOD;
        long long h = nxt.h;
        h = (h + 2 * bc % MOD * nxt.f) % MOD;
        h = (h + 2 * ac % MOD * nxt.g) % MOD;
        h = (h + ac * ac % MOD * s2) % MOD;
        h = (h + bc * bc % MOD * s0) % MOD;
        h = (h + 2 * ac % MOD * bc % MOD * s1) % MOD;
        return dat3(f, g, h);
    }

    long long m = ((__int128)a * n + b) / c;
    if (m == 0) return dat3(0, 0, 0);

    dat3 nxt = queryFloorSum3(c, c - b - 1, a, m - 1);
    long long mm = safe_mod(m);

    long long f = safe_mod(mm * nm % MOD - nxt.f);
    long long g = safe_mod(mm * nm % MOD * s0 % MOD - nxt.h - nxt.f) * INV2 % MOD;
    long long h = safe_mod(nm * mm % MOD * mm % MOD - 2 * nxt.g % MOD - nxt.f);
    return dat3(f, g, h);
}

// ----------------------------------------------------------------------------
// 3. Generalized Like-Euclidean DP (Modulo MOD)
// Computes: ret.F[k1][k2] = Sum_{i=0..n} i^(k1) * floor((a*i + b) / c)^(k2)
// for all k1 + k2 <= K (with 0^0 = 1).
// Complexity: O(K^3 * log(max(|a|, |c|)))
// Call initGen() once before querying.
// ----------------------------------------------------------------------------
const int MAXK = 10;
long long ncr[MAXK + 3][MAXK + 3];
long long d[MAXK + 2][MAXK + 3]; // d[k][j] = coeff of t^j in Sum_{x=0..t} x^k

void initGen() {
    for (int i = 0; i <= MAXK + 2; ++i) {
        ncr[i][0] = ncr[i][i] = 1;
        for (int j = 1; j < i; ++j) {
            ncr[i][j] = (ncr[i - 1][j - 1] + ncr[i - 1][j]) % MOD;
        }
    }
    // Faulhaber recurrence: (k+1) * S_k(t) = (t+1)^(k+1) - Sum_{r=0..k-1} C(k+1, r) * S_r(t)
    for (int k = 0; k <= MAXK; ++k) {
        long long inv = power(k + 1, MOD - 2);
        for (int j = 0; j <= k + 1; ++j) {
            long long val = ncr[k + 1][j];
            for (int r = 0; r < k; ++r) {
                val = safe_mod(val - ncr[k + 1][r] * d[r][j] % MOD);
            }
            d[k][j] = val * inv % MOD;
        }
    }
}

// Computes Sum_{x=0..n} x^k mod MOD (with 0^0 = 1)
long long powerSum(long long n, int k) {
    if (n < 0) return 0;
    long long nm = safe_mod(n);
    long long res = 0, pw = 1;
    for (int j = 0; j <= k + 1; ++j) {
        res = (res + d[k][j] * pw) % MOD;
        pw = (pw * nm) % MOD;
    }
    return res;
}

struct datGen {
    long long F[MAXK + 1][MAXK + 1] = {};
};

datGen queryFloorSumGen(int K, long long a, long long b, long long c, long long n) {
    assert(c != 0 && K <= MAXK);
    datGen ret;
    if (n < 0) return ret;
    if (c < 0) { a = -a; b = -b; c = -c; }

    if (a == 0) {
        long long bc = safe_mod(floor_div(b, c));
        for (int k1 = 0; k1 <= K; ++k1) {
            ret.F[k1][0] = powerSum(n, k1);
            for (int k2 = 1; k1 + k2 <= K; ++k2) {
                ret.F[k1][k2] = ret.F[k1][k2 - 1] * bc % MOD;
            }
        }
        return ret;
    }

    if (a < 0 || a >= c) {
        long long qa = floor_div(a, c), ra = floor_mod(a, c);
        datGen nxt = queryFloorSumGen(K, ra, b, c, n);
        long long ac = safe_mod(qa);
        long long pw[MAXK + 2];
        pw[0] = 1;
        for (int i = 1; i <= K; ++i) pw[i] = pw[i - 1] * ac % MOD;

        for (int k1 = 0; k1 <= K; ++k1) {
            ret.F[k1][0] = powerSum(n, k1);
            for (int k2 = 1; k1 + k2 <= K; ++k2) {
                long long sum = 0;
                for (int y = 0; y <= k2; ++y) {
                    sum = (sum + ncr[k2][y] * pw[y] % MOD * nxt.F[k1 + y][k2 - y]) % MOD;
                }
                ret.F[k1][k2] = sum;
            }
        }
        return ret;
    }

    if (b < 0 || b >= c) {
        long long qb = floor_div(b, c), rb = floor_mod(b, c);
        datGen nxt = queryFloorSumGen(K, a, rb, c, n);
        long long bc = safe_mod(qb);
        long long pw[MAXK + 2];
        pw[0] = 1;
        for (int i = 1; i <= K; ++i) pw[i] = pw[i - 1] * bc % MOD;

        for (int k1 = 0; k1 <= K; ++k1) {
            ret.F[k1][0] = powerSum(n, k1);
            for (int k2 = 1; k1 + k2 <= K; ++k2) {
                long long sum = 0;
                for (int y = 0; y <= k2; ++y) {
                    sum = (sum + ncr[k2][y] * pw[y] % MOD * nxt.F[k1][k2 - y]) % MOD;
                }
                ret.F[k1][k2] = sum;
            }
        }
        return ret;
    }

    long long m = ((__int128)a * n + b) / c;
    if (m == 0) {
        for (int k1 = 0; k1 <= K; ++k1) ret.F[k1][0] = powerSum(n, k1);
        return ret;
    }

    datGen nxt = queryFloorSumGen(K, c, c - b - 1, a, m - 1);
    long long psumM[MAXK + 2], pre[MAXK + 2];
    for (int i = 0; i <= K; ++i) psumM[i] = powerSum(m - 1, i);

    for (int k1 = 0; k1 <= K; ++k1) {
        ret.F[k1][0] = powerSum(n, k1);
        int max_i = K - k1;
        for (int i = 0; i < max_i; ++i) {
            long long s = 0;
            for (int j = 0; j <= k1 + 1; ++j) {
                s = (s + d[k1][j] * nxt.F[i][j]) % MOD;
            }
            pre[i] = s;
        }
        for (int k2 = 1; k1 + k2 <= K; ++k2) {
            long long sum = 0;
            for (int i = 0; i < k2; ++i) {
                long long term1 = ncr[k2][i] * psumM[i] % MOD * ret.F[k1][0] % MOD;
                long long term2 = ncr[k2][i] * pre[i] % MOD;
                sum = safe_mod(sum + term1 - term2);
            }
            ret.F[k1][k2] = sum;
        }
    }
    return ret;
}