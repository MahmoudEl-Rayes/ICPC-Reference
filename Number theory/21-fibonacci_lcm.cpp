// Computes LCM(F_{a[0]}, F_{a[1]}, ...) mod 'mod' using gcd(F_x, F_y) = F_{gcd(x, y)}.
// Requires prime 'mod' not dividing any F_{a[i]}. Best for small N (or small distinct GCDs).
struct FibLCM {
    long long mod;
    map<vector<long long>, long long> dp;

    FibLCM(long long _mod = 1e9 + 7) : mod(_mod) {}

    long long power(long long b, long long e) const {
        long long res = 1 % mod;
        b %= mod;
        while (e > 0) {
            if (e & 1) res = res * b % mod;
            b = b * b % mod;
            e >>= 1;
        }
        return res;
    }

    long long getFib(long long n) const {
        if (n <= 1) return n % mod;
        long long a = 0, b = 1;
        for (long long i = 1LL << (62 - __builtin_clzll(n)); i; i >>= 1) {
            long long na = (a * a + b * b) % mod;
            long long nb = (2 * a + b) % mod * b % mod;
            a = na; b = nb;
            if (n & i) {
                long long c = a + b;
                if (c >= mod) c -= mod;
                a = b; b = c;
            }
        }
        return b;
    }

    long long solve(vector<long long> a) {
        for (long long x : a) if (x == 0) return 0;
        sort(a.rbegin(), a.rend());
        while (!a.empty() && a.back() <= 2) a.pop_back();
        a.erase(unique(a.begin(), a.end()), a.end());

        if (a.empty()) return 1 % mod;
        if (a.size() == 1) return getFib(a[0]);
        if (dp.count(a)) return dp[a];

        vector<long long> b(a.begin(), a.end() - 1);
        long long res = solve(b);
        for (long long &x : b) x = std::gcd(x, a.back());
        res = res * getFib(a.back()) % mod * power(solve(b), mod - 2) % mod;
        return dp[a] = res;
    }
};