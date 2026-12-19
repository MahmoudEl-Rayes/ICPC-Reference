// Complexity: O(log_k(N))
// Largest power of prime k that divides n! (Legendre's Formula).
int Legendres_formula(int n, int k) {
    int res = 0;
    while (n) { n /= k; res += n; }
    return res;
}