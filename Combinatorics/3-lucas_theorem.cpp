// nCr % p for huge n, r (<= 1e18) and small PRIME p (<= 1e6).
// Build: O(p) | Query: O(log_p r)
struct Lucas {
    int p;
    vector<long long> fact, inv;

    static long long power(long long a, long long b, int mod) {
        long long res = 1;
        for (a %= mod; b > 0; b >>= 1, a = a * a % mod)
            if (b & 1) res = res * a % mod;
        return res;
    }

    Lucas(int _p) : p(_p), fact(_p, 1), inv(_p, 1) {
        for (int i = 1; i < p; i++) fact[i] = fact[i - 1] * i % p;
        inv[p - 1] = power(fact[p - 1], p - 2, p);
        for (int i = p - 2; i >= 1; i--) inv[i] = inv[i + 1] * (i + 1) % p;
    }

    long long nCrSmall(int n, int r) const {
        if (r < 0 || r > n) return 0;
        return fact[n] * inv[r] % p * inv[n - r] % p;
    }

    long long nCr(long long n, long long r) const {
        if (r < 0 || r > n) return 0;
        long long res = 1;
        while (r > 0) {
            int ni = n % p, ri = r % p;
            if (ni < ri) return 0;
            res = res * nCrSmall(ni, ri) % p;
            n /= p; r /= p;
        }
        return res;
    }
};