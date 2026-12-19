// Catalan Number C_n in O(N). Exact in signed long long up to N = 35 (overflows at N = 36).
// Mod prime M (for large N): C_n = fact[2n] * invFact[n] % M * invFact[n + 1] % M.
// Common uses: balanced parentheses, full binary trees, non-crossing chords, Dyck paths.
long long catalan(int n) {
    if (n <= 0) return 1;
    long long res = 1;
    for (int i = 1; i <= n; i++) {
        res = (long long)((__int128)res * 2 * (2 * i - 1) / (i + 1));
    }
    return res;
}