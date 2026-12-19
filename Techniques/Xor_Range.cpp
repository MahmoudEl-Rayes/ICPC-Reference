// ============================================================================
// Prefix & Range XOR of Consecutive Integers [l..r]
// ============================================================================
// When to use:
//   - Compute `0 ^ 1 ^ ... ^ n` or `l ^ (l + 1) ^ ... ^ r` in O(1) time for
//     arbitrary 64-bit bounds up to `LLONG_MAX`.
//
// Complexities:
//   - xor_pref(n):       O(1)
//   - range_xor(l, r):   O(1)
//   - range_xor1(l, r):  O(1)
//   - Space:             O(1)
//
// Indexing & Traps:
//   - Defined for non-negative ranges `0 <= l <= r`. Empty range `l > r` returns 0.
//   - `xor_pref(n)` returns 0 for `n <= 0` (so `range_xor1(0, r)` works safely).
// ============================================================================

// Problem: Compute `0 ^ 1 ^ 2 ^ ... ^ n` in O(1).
// Idea: Consecutive aligned pairs `(2k) ^ (2k + 1) == 1`, so prefix XOR cycles
//       with period 4: `n` (mod 0), `1` (mod 1), `n + 1` (mod 2), `0` (mod 3).
// Traps: Returns 0 for `n <= 0`.
// Complexity: Time O(1), Space O(1).
ll xor_pref(ll n) {
    if (n <= 0) return 0;
    ll rem = n & 3;
    if (rem == 0) return n;
    if (rem == 1) return 1;
    if (rem == 2) return n + 1;
    return 0;
}

// Problem: Compute `l ^ (l + 1) ^ ... ^ r` in O(1) by pairing `(2k) ^ (2k + 1)`.
// Idea: Peel off an odd `l` and an even `r`; the remaining interval `[l..r]`
//       starts even and ends odd, splitting into `(r - l + 1) / 2` pairs each
//       XORing to 1.
// Traps: Returns 0 if `l > r`. Assumes `0 <= l, r` and `r - l < LLONG_MAX`.
// Complexity: Time O(1), Space O(1).
ll range_xor(ll l, ll r) {
    if (l > r) return 0;
    ll res = 0;
    if (l & 1) res ^= l++;
    if (!(r & 1) && l <= r) res ^= r--;
    if (l <= r && (((r - l + 1) / 2) & 1)) res ^= 1;
    return res;
}

// Problem: Compute `l ^ (l + 1) ^ ... ^ r` in O(1) via prefix XORs.
// Idea: `xor_pref(l - 1) ^ xor_pref(r)` cancels `0 ^ ... ^ (l - 1)`.
// Traps: Returns 0 if `l > r`. Safe at `l = 0` since `xor_pref(-1) = 0`.
// Complexity: Time O(1), Space O(1).
ll range_xor1(ll l, ll r) {
    if (l > r) return 0;
    return xor_pref(l - 1) ^ xor_pref(r);
}

int main() {
    cout << "xor_pref(0..7):";
    for (ll n = 0; n <= 7; n++) cout << " " << xor_pref(n);
    cout << "\n"; // 0 1 3 0 4 1 7 0

    cout << "range_xor(3, 9)  = " << range_xor(3, 9) << "\n";   // 2
    cout << "range_xor1(3, 9) = " << range_xor1(3, 9) << "\n";  // 2
    cout << "range_xor(0, 0)  = " << range_xor(0, 0) << "\n";   // 0
    cout << "range_xor(5, 3)  = " << range_xor(5, 3) << "\n";   // 0
    return 0;
}
