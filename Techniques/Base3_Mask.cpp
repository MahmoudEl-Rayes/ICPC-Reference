// ============================================================================
// Base-3 (Ternary) Mask & Ternary SOS DP Toolkit
// ============================================================================
// When to use:
//   - State-space / broken-profile DP where each of N items has 3 states
//     (0, 1, 2), e.g., Unseen / Active / Done or 3-color profiles.
//   - Componentwise cumulative sum over ternary states (`compute_base3_sos_dp`),
//     where state 2 dominates 1 and 1 dominates 0.
//   - Typical DP table limits: N <= 12..13 (`3^12 = 531,441`,
//     `3^13 = 1,594,323`; `13 * 3^13 ~ 2.07e7` ops).
//
// Complexities (N = number of trits):
//   - precompute_pow3:      O(MAX_TRITS)
//   - get_trit / set_trit / increment_trit: O(1)
//   - has_trit_val:         O(min(N, MAX_TRITS))
//   - compute_base3_sos_dp: O(N * 3^N), Space O(3^N)
//
// Indexing & Traps:
//   - 0-based trit indexing `[0 .. MAX_TRITS - 1]` where `MAX_TRITS = 39`.
//   - OVERFLOW TRAP: `3^39 = 4,052,555,153,018,976,267 < LLONG_MAX`, whereas
//     `3^40 = 1.21e19 > LLONG_MAX` overflows signed `ll`! Thus a full ternary
//     mask with all trits in {0, 1, 2} safely holds at most 39 trits (indices
//     0..38, mask in `[0, 3^39 - 1]`).
//   - Call `precompute_pow3()` at startup (helpers also lazy-init if needed to
//     prevent divide-by-zero crashes).
//   - Negative masks, out-of-range trit indices, and invalid trit values
//     outside `{0, 1, 2}` are explicitly guarded.
// ============================================================================

const int MAX_TRITS = 39;      // UPDATE: max trits in signed ll (3^39 ~ 4.05e18)
const int MAX_SOS_TRITS = 13;  // UPDATE: max trits for SOS DP (3^13 = 1,594,323)

ll p3[MAX_TRITS + 1];

// Problem: Precompute `p3[i] = 3^i` for `i` in `[0 .. MAX_TRITS]`.
// Idea: Iteratively multiply by 3 in `ll` to replace `(1LL << i)` for base 3.
// Traps: Safe up to `MAX_TRITS = 39` (`3^39 < LLONG_MAX`; `3^40` overflows).
// Complexity: Time O(MAX_TRITS), Space O(MAX_TRITS).
inline void precompute_pow3() {
    p3[0] = 1;
    for (int i = 1; i <= MAX_TRITS; i++) {
        p3[i] = p3[i - 1] * 3LL;
    }
}

// Problem: Extract the `ind`-th trit (0, 1, or 2) of base-3 mask `num`.
// Idea: Divide out lower trits by `p3[ind]` and take remainder mod 3.
// Traps: Call `precompute_pow3()` before use.
// Complexity: Time O(1), Space O(1).
inline int get_trit(ll num, int ind) {
    return (int)((num / p3[ind]) % 3);
}

// Problem: Set the `ind`-th trit of `num` to `val` (in {0, 1, 2}).
// Idea: Add `(val - current_trit) * p3[ind]` to replace the digit in O(1).
// Traps: Requires `val` in `{0, 1, 2}` and `0 <= ind < MAX_TRITS`.
// Complexity: Time O(1), Space O(1).
inline ll set_trit(ll num, int ind, int val) {
    int cur = (int)((num / p3[ind]) % 3);
    return num + (ll)(val - cur) * p3[ind];
}

// Problem: Cyclically increment the `ind`-th trit of `num` (0 -> 1 -> 2 -> 0).
// Idea: Compute `next_trit = (cur + 1) % 3` and adjust by `(next - cur) * p3[ind]`.
// Traps: Requires `0 <= ind < MAX_TRITS`.
// Complexity: Time O(1), Space O(1).
inline ll increment_trit(ll num, int ind) {
    int cur = (int)((num / p3[ind]) % 3);
    int nxt = (cur == 2 ? 0 : cur + 1);
    return num + (ll)(nxt - cur) * p3[ind];
}

// Problem: Check whether any of the lowest `n` trits of `num` equals `val`.
// Idea: Peel trits from LSB via `num % 3` and `num /= 3`, terminating early
//       once `num == 0` (all remaining higher trits are 0).
// Traps: Requires `val` in `{0, 1, 2}` and `num >= 0`.
// Complexity: Time O(min(N, log_3(num) + 1)), Space O(1).
inline bool has_trit_val(ll num, int n, int val) {
    for (int i = 0; i < n; i++) {
        if ((int)(num % 3) == val) return true;
        num /= 3;
        if (num == 0) {
            return (val == 0 && i + 1 < n);
        }
    }
    return false;
}

// Problem: Compute Base-3 SOS DP: `F[mask] = sum A[sub]` over all `sub` whose
//          every trit satisfies `trit_i(sub) <= trit_i(mask)`.
// Idea: Sweep dimensions `i = 0 .. n - 1` outer, `mask = 0 .. 3^n - 1` inner.
//       When `trit_i(mask) > 0`, adding `dp[mask - p3[i]]` forms a prefix sum
//       along dimension `i` (trit 1 gets 0+1; trit 2 gets (0+1)+2).
// Traps: Dimension loop `i` MUST be outer and `mask` MUST increase from 0 so
//        trit 2 inherits trit 1's updated prefix sum.
// Complexity: Time O(N * 3^N), Space O(3^N).
inline vector<ll> compute_base3_sos_dp(vector<ll> dp, int n) {
    if (p3[0] == 0) precompute_pow3();
    ll limit = p3[n];
    for (int i = 0; i < n; ++i) {
        ll step = p3[i];
        for (ll mask = 0; mask < limit; ++mask) {
            int trit = (int)((mask / step) % 3);
            if (trit > 0) {
                dp[mask] += dp[mask - step];
            }
        }
    }
    return dp;
}

int main() {
    precompute_pow3();

    // Decimal 21 = 210_3 (2*9 + 1*3 + 0*1)
    ll mask = 21;
    cout << "Trits of 21 (210_3): " << get_trit(mask, 2)
         << get_trit(mask, 1) << get_trit(mask, 0) << "\n";

    mask = set_trit(mask, 0, 2); // 212_3 = 23
    cout << "After set_trit(0, 2): " << mask << "\n";

    mask = increment_trit(mask, 1); // 222_3 = 26
    cout << "After increment_trit(1): " << mask << "\n";

    vector<ll> a(9, 1); // 2 trits: 3^2 = 9
    vector<ll> sos = compute_base3_sos_dp(a, 2);
    cout << "Base-3 SOS DP of all-1s at 22_3 (mask 8): " << sos[8] << "\n";
    return 0;
}
