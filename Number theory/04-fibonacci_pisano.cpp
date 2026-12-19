// Fast Doubling: returns {F_n mod m, F_{n+1} mod m} in O(log n).
// Safe for any mod up to ~4e18 (uses __int128). F_0 = 0, F_1 = 1.
pair<long long, long long> fibFast(long long n, long long mod) {
    if (n == 0) return {0, 1 % mod};
    auto [a, b] = fibFast(n >> 1, mod);
    long long c = (long long)((__int128)a * ((2 * (__int128)b - a + mod) % mod) % mod);
    long long d = (long long)(((__int128)a * a + (__int128)b * b) % mod);
    if (n & 1) return {d, (long long)(((__int128)c + d) % mod)};
    return {c, d};
}

// Pisano Period pi(m): cycle length of Fibonacci mod m (for huge N: use F_{N % pi(m)}).
// Guaranteed pi(m) <= 6m. Complexity: O(m) — safe for m <= 1e7.
long long pisanoPeriod(long long m) {
    if (m <= 1) return 1;
    long long prev = 0, curr = 1;
    for (long long i = 1; i <= 6 * m; i++) {
        long long nxt = (prev + curr) % m;
        prev = curr;
        curr = nxt;
        if (prev == 0 && curr == 1) return i;
    }
    return -1;
}