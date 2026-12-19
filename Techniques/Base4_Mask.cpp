// ============================================================================
// Base-4 (Quaternary) Mask & Quaternary SOS DP Toolkit
// ============================================================================
// When to use:
//   - State-space / profile DP where each element has 4 states (0, 1, 2, 3),
//     such as 4-colorings, parenthesis/connectivity profiles, or 0..3 counts.
//   - Because `4 = 2^2`, each base-4 digit packs into 2 binary bits, replacing
//     slow `/` and `%` with O(1) bit shifts and masks.
//   - Componentwise SOS DP (`compute_base4_sos_dp`) in O(N * 4^N):
//     safe up to `N <= 11` (`4^11 = 4,194,304`), borderline at `N = 12`
//     (`12 * 4^12 ~ 2.01e8` ops, ~134 MB for `vector<ll>`).
//
// Complexities (N = number of base-4 digits):
//   - get_b4 / set_b4 / increment_b4: O(1)
//   - has_b4_val:                     O(min(N, MAX_B4_DIGITS))
//   - compute_base4_sos_dp:           O(N * 4^N), Space O(4^N)
//
// Indexing & Traps:
//   - 0-based digit indexing `[0 .. MAX_B4_DIGITS - 1]` where
//     `MAX_B4_DIGITS = 31` (62 bits, max mask `4^31 - 1 = 2^62 - 1`).
//   - SHIFT UB TRAP: Digit index 31 touches bits 62..63 (`3LL << 62` is signed
//     overflow UB!). Restrict signed `ll` masks to `ind < 31` and shift via
//     `ull` internally.
//   - Guard `val` in `[0, 3]` so `set_b4` never corrupts neighboring digits.
// ============================================================================

using ull = unsigned long long;

const int MAX_B4_DIGITS = 31; // UPDATE: max 2-bit digits in positive ll (62 bits)
const int MAX_SOS_B4 = 12;    // UPDATE: max digits for SOS DP (4^12 = 16,777,216)

// Problem: Extract the `ind`-th base-4 digit (0, 1, 2, or 3) of `mask`.
// Idea: Right-shift by `2 * ind` and keep the bottom 2 bits (`& 3`).
// Traps: Requires `0 <= ind < MAX_B4_DIGITS`.
// Complexity: Time O(1), Space O(1).
inline int get_b4(ll mask, int ind) {
    return (int)(((ull)mask >> (ind << 1)) & 3ULL);
}

// Problem: Set the `ind`-th base-4 digit of `mask` to `val` (in {0, 1, 2, 3}).
// Idea: Clear bits `[2*ind, 2*ind+1]` using `~(3ULL << (2*ind))`, then OR in
//       `val << (2*ind)`.
// Traps: Requires `0 <= ind < MAX_B4_DIGITS` and `val` in `[0, 3]`.
// Complexity: Time O(1), Space O(1).
inline ll set_b4(ll mask, int ind, int val) {
    int sh = ind << 1;
    ull u = (ull)mask;
    u = (u & ~(3ULL << sh)) | ((ull)val << sh);
    return (ll)u;
}

// Problem: Cyclically increment the `ind`-th base-4 digit (0 -> 1 -> 2 -> 3 -> 0).
// Idea: Read digit, compute `(cur + 1) & 3`, and write back via `set_b4`.
// Traps: Requires `0 <= ind < MAX_B4_DIGITS`.
// Complexity: Time O(1), Space O(1).
inline ll increment_b4(ll mask, int ind) {
    int cur = get_b4(mask, ind);
    return set_b4(mask, ind, (cur + 1) & 3);
}

// Problem: Check whether any of the lowest `n` base-4 digits of `mask` equals `val`.
// Idea: Scan digits `[0 .. min(n, MAX_B4_DIGITS) - 1]`; any digit at index
//       `>= MAX_B4_DIGITS` in a valid 62-bit mask is 0.
// Traps: Never shifts by `>= 64`.
// Complexity: Time O(min(N, MAX_B4_DIGITS)), Space O(1).
inline bool has_b4_val(ll mask, int n, int val) {
    int lim = min(n, MAX_B4_DIGITS);
    for (int i = 0; i < lim; i++) {
        if ((int)(((ull)mask >> (i << 1)) & 3ULL) == val) return true;
    }
    return (n > MAX_B4_DIGITS && val == 0);
}

// Problem: Compute Base-4 SOS DP: `F[mask] = sum A[sub]` over all `sub` whose
//          every base-4 digit satisfies `digit_i(sub) <= digit_i(mask)`.
// Idea: Sweep dimensions `i = 0 .. n - 1` outer, `mask = 0 .. 4^n - 1` inner.
//       Whenever `digit_i(mask) > 0`, add `dp[mask - 4^i]` to accumulate
//       prefix sums across `{0, 1, 2, 3}` along dimension `i`.
// Traps: Dimension loop `i` MUST be outer and `mask` MUST increase from 0.
// Complexity: Time O(N * 4^N), Space O(4^N).
inline vector<ll> compute_base4_sos_dp(vector<ll> dp, int n) {
    int limit = 1 << (n << 1);
    for (int i = 0; i < n; ++i) {
        int sh = i << 1;
        int step = 1 << sh;
        for (int mask = 0; mask < limit; ++mask) {
            int digit = (mask >> sh) & 3;
            if (digit > 0) {
                dp[mask] += dp[mask - step];
            }
        }
    }
    return dp;
}

int main() {
    // Decimal 27 = 123_4 (1*16 + 2*4 + 3*1)
    ll mask = 27;
    cout << "Digits of 27 (123_4): " << get_b4(mask, 2)
         << get_b4(mask, 1) << get_b4(mask, 0) << "\n";

    mask = set_b4(mask, 1, 0); // 103_4 = 19
    cout << "After set_b4(1, 0): " << mask << "\n";

    mask = increment_b4(mask, 0); // 100_4 = 16
    cout << "After increment_b4(0): " << mask << "\n";

    vector<ll> a(16, 1); // 2 digits: 4^2 = 16
    vector<ll> sos = compute_base4_sos_dp(a, 2);
    cout << "Base-4 SOS DP of all-1s at 33_4 (mask 15): " << sos[15] << "\n";
    return 0;
}
