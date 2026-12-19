// Min-25 Sieve: computes sum_{i=1}^n f(i) mod MOD for multiplicative f(n) where f(p) is a polynomial.
// Complexity: O(n^(3/4) / log n). Safe for n up to ~1e11.
// Example below computes f(x) = x (modify fPrime, initial g[i], and f(p^e) in S()).
struct Min25 {
    static constexpr long long MOD = 1e9 + 7;
    long long n, sq;
    vector<long long> primes, sum_p, w, g;
    vector<int> id1, id2;

    int getId(long long x) const { return x <= sq ? id1[x] : id2[n / x]; }
    long long fPrime(long long p) const { return p % MOD; } // Modify: f(p)

    void init(long long _n) {
        n = _n;
        sq = (long long)sqrtl(n);
        while ((sq + 1) * (sq + 1) <= n) sq++;
        while (sq * sq > n) sq--;

        primes.clear(); sum_p.assign(1, 0); w.clear(); g.clear();
        id1.assign(sq + 2, 0); id2.assign(sq + 2, 0);

        vector<bool> isPrime(sq + 1, true);
        for (int i = 2; i <= sq; i++) {
            if (!isPrime[i]) continue;
            primes.push_back(i);
            sum_p.push_back((sum_p.back() + fPrime(i)) % MOD);
            for (long long j = 1LL * i * i; j <= sq; j += i) isPrime[j] = false;
        }

        for (long long l = 1, r; l <= n; l = r + 1) {
            r = n / (n / l);
            long long v = n / l;
            w.push_back(v);
            if (v <= sq) id1[v] = (int)w.size() - 1;
            else id2[n / v] = (int)w.size() - 1;

            // Modify: sum_{k=2}^v fPrime(k) mod MOD (here: sum k = v(v+1)/2 - 1)
            long long val = v % MOD;
            long long s = (val * (val + 1) / 2 - 1) % MOD;
            g.push_back(s < 0 ? s + MOD : s);
        }

        for (int j = 0; j < (int)primes.size(); j++) {
            long long p = primes[j], fp = fPrime(p);
            for (int i = 0; i < (int)w.size() && p * p <= w[i]; i++) {
                int k = getId(w[i] / p);
                g[i] = (g[i] - fp * (g[k] - sum_p[j]) % MOD) % MOD;
                if (g[i] < 0) g[i] += MOD;
            }
        }
    }

    long long S(long long x, int y) const {
        if (x <= 1 || (y > 0 && x <= primes[y - 1])) return 0;
        long long ans = (g[getId(x)] - sum_p[y]) % MOD;
        if (ans < 0) ans += MOD;

        for (int i = y; i < (int)primes.size() && primes[i] * primes[i] <= x; i++) {
            long long p = primes[i], p_pow = p;
            for (int e = 1; p_pow <= x / p; e++, p_pow *= p) {
                long long f_pe = p_pow % MOD;          // Modify: f(p^e)
                long long f_pe1 = (p_pow * p) % MOD;   // Modify: f(p^(e+1))
                ans = (ans + f_pe * S(x / p_pow, i + 1) + f_pe1) % MOD;
            }
        }
        return ans;
    }

    long long solve() const {
        if (n <= 0) return 0;
        return (S(n, 0) + 1) % MOD; // + f(1) = 1
    }
};