// ============================================================================
// M-th Digit After the Decimal Point of a Fraction (a / b)
// ============================================================================
// When to use:
//   - Compute the exact `m`-th digit (1-indexed) after the decimal point in
//     the base-10 expansion of `a / b` (including `1 / n` via `a = 1, b = n`),
//     for arbitrarily large `m` up to `1e18`, in O(log m) time.
//   - Avoids floating-point precision limits and O(m) long division.
//
// Complexities:
//   - fast_power: O(log exp) time, O(1) space
//   - mth_digit:  O(log m) time, O(1) space
//
// Indexing & Traps:
//   - `m` is 1-indexed (`m = 1` is the tenths digit, immediately after '.').
//   - Returns `-1` on invalid inputs: division by zero (`b == 0`) or `m <= 0`.
//   - Negative `a` or `b` are handled via `abs()`.
//   - Intermediate modular products and `10 * rem` use `__int128` so `|b|`
//     up to `1e18` never overflows 64-bit `ll`.
// ============================================================================

// Problem: Compute `(base^exp) % mod` safely for 64-bit `ll` inputs without
//          64-bit multiplication overflow.
// Idea: Binary exponentiation using `__int128` for each modular product.
// Traps: Returns 0 if `mod <= 1`. Requires GCC/Clang 64-bit (`__int128`).
// Complexity: Time O(log exp), Space O(1).
ll fast_power(ll base, ll exp, ll mod) {
    if (mod <= 1) return 0;
    ll res = 1;
    base %= mod;
    if (base < 0) base += mod;
    while (exp > 0) {
        if (exp & 1) res = (ll)((__int128)res * base % mod);
        base = (ll)((__int128)base * base % mod);
        exp >>= 1;
    }
    return res;
}

// Problem: Return the `m`-th digit (1-indexed) after the decimal point of `a / b`,
//          or `-1` if `b == 0` or `m <= 0`.
// Idea: Strip signs (`a = abs(a)`, `b = abs(b)`). The remainder after shifting
//       `m - 1` decimal places is `rem = (a % b) * 10^(m - 1) mod b`.
//       The next long-division digit is `floor(10 * rem / b)`.
// Traps: Guard `b == 0` (division by zero) and `m <= 0`. Use `__int128` for
//        `r0 * p10 % b` and `10 * rem / b` so large `b ~ 1e18` never overflows.
// Complexity: Time O(log m), Space O(1).
int mth_digit(ll a, ll b, ll m) {
    if (b == 0 || m <= 0) return -1;
    a = abs(a);
    b = abs(b);
    ll rem = (ll)((__int128)(a % b) * fast_power(10, m - 1, b) % b);
    return (int)((__int128)10 * rem / b);
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // 1/7 = 0.142857142857...
    cout << "1/7 first 6 digits: ";
    for (int m = 1; m <= 6; m++) cout << mth_digit(1, 7, m);
    cout << "\n";

    // -7/4 = -1.750...
    cout << "-7/4 digits 1..3: "
         << mth_digit(-7, 4, 1) << mth_digit(-7, 4, 2) << mth_digit(-7, 4, 3) << "\n";

    cout << "Invalid (b=0): " << mth_digit(1, 0, 1) << "\n"; // -1
    return 0;
}
