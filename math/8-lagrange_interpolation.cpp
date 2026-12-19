long long powerMod(long long base, long long exp, long long mod) {
    long long res = 1;
    base = (base % mod + mod) % mod;
    while (exp > 0) {
        if (exp & 1) res = (long long)((__int128)res * base % mod);
        base = (long long)((__int128)base * base % mod);
        exp >>= 1;
    }
    return res;
}

// Evaluates degree-k polynomial P(x) mod 'mod' given y[i] = P(i) for i = 0..k.
// Requires 'mod' to be prime, mod > k, and mod <= 3e9.
// Note: if given P(1..k+1), pass (x - 1). Complexity: O(k).
long long lagrange(const vector<long long> &y, long long x, long long mod = 1e9 + 7) {
    int k = (int)y.size() - 1;
    if (k < 0) return 0;
    x = (x % mod + mod) % mod;
    if (x <= k) return (y[x] % mod + mod) % mod;

    vector<long long> pref(k + 1), suf(k + 1), fact(k + 1, 1), invFact(k + 1);
    for (int i = 1; i <= k; i++) fact[i] = fact[i - 1] * i % mod;
    invFact[k] = powerMod(fact[k], mod - 2, mod);
    for (int i = k - 1; i >= 0; i--) invFact[i] = invFact[i + 1] * (i + 1) % mod;

    pref[0] = x;
    for (int i = 1; i <= k; i++) pref[i] = pref[i - 1] * (x - i) % mod;
    suf[k] = x - k;
    for (int i = k - 1; i >= 0; i--) suf[i] = suf[i + 1] * (x - i) % mod;

    long long ans = 0;
    for (int i = 0; i <= k; i++) {
        long long num = (i > 0 ? pref[i - 1] : 1) * (i < k ? suf[i + 1] : 1) % mod;
        long long den = invFact[i] * invFact[k - i] % mod;
        long long yi = (y[i] % mod + mod) % mod;
        long long term = yi * num % mod * den % mod;
        if ((k - i) & 1) ans = (ans - term + mod) % mod;
        else ans = (ans + term) % mod;
    }
    return ans;
}