// ============================================================================
// 6. ADVANCED FLOOR SUM (LIKE-EUCLIDEAN ALGORITHMS)
// ============================================================================

#include <iostream>
#include <vector>

using namespace std;

const long long MOD = 1e9 + 7;

long long safe_mod(long long x) {
    x %= MOD;
    if (x < 0) x += MOD;
    return x;
}

long long mul(long long a, long long b) {
    return safe_mod(safe_mod(a) * safe_mod(b));
}

long long power(long long base, long long exp) {
    long long res = 1;
    base %= MOD;
    while (exp > 0) {
        if (exp % 2 == 1) res = (res * base) % MOD;
        base = (base * base) % MOD;
        exp /= 2;
    }
    return res;
}

// ----------------------------------------------------------------------------
// 1. Standard Floor Sum (Inclusive up to N)
// Computes: Sum from i = 0 to n of floor((a*i + b) / c)
// Complexity: O(log(max(a, c)))
// ----------------------------------------------------------------------------

long long FloorSumAP(long long a, long long b, long long c, long long n) {
    if (a == 0) return (b / c) * (n + 1);
    if (a >= c || b >= c) {
        return ((n * (n + 1)) / 2) * (a / c) + (n + 1) * (b / c) + 
               FloorSumAP(a % c, b % c, c, n);
    }
    long long m = (a * n + b) / c;
    if (m == 0) return 0;
    return m * n - FloorSumAP(c, c - b - 1, a, m - 1);
}
// ----------------------------------------------------------------------------
// 2. 3-Variable Like-Euclidean
// Computes:
// f = Sum[ floor((a*i+b)/c) ]
// g = Sum[ i * floor((a*i+b)/c) ]
// h = Sum[ floor((a*i+b)/c)^2 ]
// Complexity: O(log(max(a, c)))
// ----------------------------------------------------------------------------
struct dat {
    long long f, g, h;
    dat(long long f = 0, long long g = 0, long long h = 0) : f(f), g(g), h(h) {}
};

inline long long norm(long long x) {
    x %= MOD;
    return x < 0 ? x + MOD : x;
}

inline long long mul(long long a, long long b) {
    return (norm(a) * norm(b)) % MOD;
}

// Computes for 0 <= x <= n (requires a >= 0, b >= 0, c > 0):
// f = sum floor((ax+b)/c), g = sum x*floor((ax+b)/c), h = sum floor((ax+b)/c)^2
dat query(long long a, long long b, long long c, long long n) {
    if (n < 0) return {0, 0, 0};
    long long n1 = n % MOD;
    long long n2 = (n + 1) % MOD;
    long long sum1 = mul(mul(n1, n2), inv2);                  // sum_{x=0}^n x
    long long sum2 = mul(mul(n1, n2), mul(2 * n1 + 1, inv6)); // sum_{x=0}^n x^2

    if (!a) {
        long long q = (b / c) % MOD;
        return {mul(n2, q), mul(q, sum1), mul(n2, mul(q, q))};
    }
    if (a >= c || b >= c) {
        dat nxt = query(a % c, b % c, c, n);
        long long qa = (a / c) % MOD, qb = (b / c) % MOD;
        long long f = (nxt.f + mul(qa, sum1) + mul(qb, n2)) % MOD;
        long long g = (nxt.g + mul(qa, sum2) + mul(qb, sum1)) % MOD;
        long long h = (nxt.h
                       + 2 * mul(qb, nxt.f)
                       + 2 * mul(qa, nxt.g)
                       + mul(mul(qa, qa), sum2)
                       + mul(mul(qb, qb), n2)
                       + 2 * mul(mul(qa, qb), sum1)) % MOD;
        return {f, g, h};
    }
    long long m = ((__int128)a * n + b) / c;
    if (!m) return {0, 0, 0};
    dat nxt = query(c, c - b - 1, a, m - 1);
    long long m1 = m % MOD;
    long long f = norm(mul(m1, n1) - nxt.f);
    long long g = mul(mul(m1, mul(n1, n2)) - nxt.h - nxt.f, inv2);
    long long h = norm(mul(n1, mul(m1, m1 + 1)) - 2 * nxt.g - 2 * nxt.f - f);
    return {f, g, h};
}
// ----------------------------------------------------------------------------
// 3. Generalized Like-Euclidean DP
// Computes: Sum[ i^(k1) * floor((a*i+b)/c)^(k2) ] for all k1+k2 <= K
// Complexity: O(K^3 * log(max(a, c)))
// DEPENDENCIES: powerSum(n, k), bigMod(base, exp), ncr[n][k], d[n][k]
// ----------------------------------------------------------------------------
struct datGen {
    long long F[11][11] = {}; // zero-initialized; supports k1 + k2 <= 10
};

datGen queryFloorSumGen(long long k1, long long k2, long long a, long long b, long long c, long long n) {
    datGen ret;
    int K = k1 + k2;

    if (a == 0) {
        long long bc = (b / c) % MOD;
        for (int _k1 = 0; _k1 <= K; ++_k1) {
            ret.F[_k1][0] = powerSum(n, _k1);
            for (int _k2 = 1; _k1 + _k2 <= K; ++_k2) {
                ret.F[_k1][_k2] = (ret.F[_k1][_k2 - 1] * bc) % MOD;
            }
        }
        return ret;
    }

    if (a >= c) {
        datGen nxt = queryFloorSumGen(k1, k2, a % c, b, c, n);
        long long ac = (a / c) % MOD;
        long long pw[12]; pw[0] = 1;
        for (int i = 1; i <= K; ++i) pw[i] = (pw[i - 1] * ac) % MOD;

        for (int _k1 = 0; _k1 <= K; ++_k1) {
            ret.F[_k1][0] = powerSum(n, _k1);
            for (int _k2 = 1; _k1 + _k2 <= K; ++_k2) {
                long long sum = 0;
                for (int y = 0; y <= _k2; ++y) {
                    sum = (sum + ((ncr[_k2][y] * pw[y]) % MOD) * nxt.F[_k1 + y][_k2 - y]) % MOD;
                }
                ret.F[_k1][_k2] = sum;
            }
        }
    } else if (b >= c) {
        datGen nxt = queryFloorSumGen(k1, k2, a, b % c, c, n);
        long long bc = (b / c) % MOD;
        long long pw[12]; pw[0] = 1;
        for (int i = 1; i <= K; ++i) pw[i] = (pw[i - 1] * bc) % MOD;

        for (int _k1 = 0; _k1 <= K; ++_k1) {
            ret.F[_k1][0] = powerSum(n, _k1);
            for (int _k2 = 1; _k1 + _k2 <= K; ++_k2) {
                long long sum = 0;
                for (int y = 0; y <= _k2; ++y) {
                    sum = (sum + ((ncr[_k2][y] * pw[y]) % MOD) * nxt.F[_k1][_k2 - y]) % MOD;
                }
                ret.F[_k1][_k2] = sum;
            }
        }
    } else {
        long long m = ((__int128)a * n + b) / c;
        if (m == 0) {
            for (int _k1 = 0; _k1 <= K; ++_k1) ret.F[_k1][0] = powerSum(n, _k1);
            return ret;
        }

        datGen nxt = queryFloorSumGen(k1, k2, c, c - b - 1, a, m - 1);
        long long psumM[12], pre[12];
        for (int i = 0; i <= K; ++i) psumM[i] = powerSum(m - 1, i);

        for (int _k1 = 0; _k1 <= K; ++_k1) {
            ret.F[_k1][0] = powerSum(n, _k1);
            int max_i = K - _k1; // strictly bounds i + j <= K
            for (int i = 0; i < max_i; ++i) {
                long long s = 0;
                for (int j = 0; j <= _k1 + 1; ++j) {
                    s = (s + d[_k1][j] * nxt.F[i][j]) % MOD;
                }
                pre[i] = s;
            }
            for (int _k2 = 1; _k1 + _k2 <= K; ++_k2) {
                long long sum = 0;
                for (int i = 0; i < _k2; ++i) {
                    long long term1 = ((ncr[_k2][i] * psumM[i]) % MOD) * ret.F[_k1][0] % MOD;
                    long long term2 = (ncr[_k2][i] * pre[i]) % MOD;
                    sum = safe_mod(sum + term1 - term2);
                }
                ret.F[_k1][_k2] = sum;
            }
        }
    }
    return ret;
}