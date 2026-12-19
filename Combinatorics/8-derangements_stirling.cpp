// Derangements D[0..n]: permutations with no fixed points. O(n).
vector<long long> derangements(int n, long long mod = 1e9 + 7) {
    vector<long long> D(n + 1, 0);
    if (n >= 0) D[0] = 1 % mod;
    for (int i = 2; i <= n; i++)
        D[i] = (i - 1) * (D[i - 1] + D[i - 2]) % mod;
    return D;
}

// Stirling Number of the 2nd Kind S(n, k): ways to partition n labeled items
// into k non-empty unlabeled subsets. O(k log n).
// Requires fact, invFact precomputed up to k, and powerMod().
long long stirling2(long long n, int k, const vector<long long> &fact,
                    const vector<long long> &invFact, long long mod = 1e9 + 7) {
    if (k < 0 || k > n) return 0;
    long long ans = 0;
    for (int j = 0; j <= k; j++) {
        long long term = fact[k] * invFact[j] % mod * invFact[k - j] % mod
                         * powerMod(j, n, mod) % mod;
        if ((k - j) & 1) ans = (ans - term + mod) % mod;
        else ans = (ans + term) % mod;
    }
    return ans * invFact[k] % mod;
}