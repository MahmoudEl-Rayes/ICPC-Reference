// Partition function p(0..n) mod 'mod' via Euler's Pentagonal Number Theorem.
// Complexity: O(N sqrt N). Passes N = 10^5 easily.
vector<long long> partitionFunction(int n, long long mod = 1e9 + 7) {
    if (n < 0) return {};
    vector<pair<int, int>> gp;
    for (int i = 1; ; i++) {
        long long g1 = 1LL * i * (3 * i - 1) / 2;
        if (g1 > n) break;
        int sgn = (i & 1) ? 1 : -1;
        gp.emplace_back(sgn, (int)g1);
        long long g2 = 1LL * i * (3 * i + 1) / 2;
        if (g2 <= n) gp.emplace_back(sgn, (int)g2);
    }

    vector<long long> ans(n + 1, 0);
    ans[0] = 1 % mod;
    for (int i = 1; i <= n; i++) {
        for (auto [sgn, g] : gp) {
            if (g > i) break;
            ans[i] = (ans[i] + sgn * ans[i - g]) % mod;
            if (ans[i] < 0) ans[i] += mod;
        }
    }
    return ans;
}