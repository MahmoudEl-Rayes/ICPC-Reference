// Counts integer solutions to x_1 + ... + x_k = sum with lower <= x_i <= upper (mod 'mod').
// Complexity: O(min(k, (sum - k*lower) / (upper - lower + 1))).
// Requires nCr(n, r) precomputed up to (sum - k*lower) + k - 1.
ll boundedStarsAndBars(ll sum, ll k, ll lower, ll upper,
                              ll mod = 1e9 + 7) {
    if (k < 0 || lower > upper) return 0;
    if (k == 0) return sum == 0 ? 1 % mod : 0;

    __int128 rem128 = (__int128)sum - (__int128)k * lower;
    __int128 limit128 = (__int128)upper - lower;
    if (rem128 < 0 || rem128 > (__int128)k * limit128) return 0;

    ll rem = (ll)rem128, ans = 0;
    for (ll i = 0; i <= k; i++) {
        ll term = nCr(k, i) * nCr(rem + k - 1, k - 1) % mod;
        if (i & 1) ans = (ans - term + mod) % mod;
        else ans = (ans + term) % mod;
        if ((__int128)rem <= limit128) break;
        rem -= (ll)(limit128 + 1);
    }
    return ans;
}
// Counts solutions to x_1 + ... + x_k = sum with lower <= x_i <= upper (mod global MOD).
// Complexity: O(min(k / 2, min(sum - k*lower, k*upper - sum) / (upper - lower + 1))).
// Requires nCr(n, r) precomputed under MOD up to min(rem, k*limit - rem) + k - 1.
ll boundedStarsAndBars(ll sum, ll k, ll lower, ll upper) {
    if (k < 0 || lower > upper) return 0;
    if (k == 0) return sum == 0 ? 1 % MOD : 0;
    if (k == 1) return (lower <= sum && sum <= upper) ? 1 % MOD : 0;

    __int128 rem128 = (__int128)sum - (__int128)k * lower;
    __int128 limit128 = (__int128)upper - lower;
    __int128 maxRem = (__int128)k * limit128;
    if (rem128 < 0 || rem128 > maxRem) return 0;

    // Symmetry: x_i -> lower + upper - x_i halves max rem and required nCr table size
    rem128 = min(rem128, maxRem - rem128);
    if (rem128 == 0) return 1 % MOD;

    ll rem = (ll)rem128, ans = 0;
    for (ll i = 0; i <= k; i++) {
        ll term = nCr(k, i) * nCr(rem + k - 1, k - 1) % MOD;
        if (i & 1) ans = (ans - term + MOD) % MOD;
        else ans = (ans + term) % MOD;
        if ((__int128)rem <= limit128) break;
        rem -= (ll)(limit128 + 1);
    }
    return ans;
}