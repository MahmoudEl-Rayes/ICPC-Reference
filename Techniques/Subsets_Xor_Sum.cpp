// ============================================================================
// Sum of XOR Sums of All Subsets
// ============================================================================
// When to use:
//   - Compute sum_{S subset of arr} XOR_sum(S) modulo MOD in O(N) instead of
//     brute-forcing all 2^N subsets.
//
// Complexities (N = array size):
//   - fast_power: O(log N)
//   - mul:        O(1)
//   - xorSum:     O(N)
//   - Space:      O(1)
//
// Indexing & Traps:
//   - Elements must be non-negative (negative values corrupt the bitwise OR).
//   - Guard `n <= 0` (returns 0 instead of computing 2^(-1)) and `mod <= 1`.
//   - Requires `mod <= 2e9` so `(a % mod) * (b % mod)` fits in signed `ll`.
//   - Uses `ll` elements so inputs up to 10^18 never overflow the bitwise OR.
// ============================================================================

const int MOD = 1e9 + 7; // UPDATE: problem modulo (must satisfy MOD <= 2e9)

// Problem: Compute `(base^exp) % mod` and `(a * b) % mod` safely in 64-bit `ll`.
// Idea: Standard binary exponentiation and normalized modular multiplication.
// Traps: Returns 0 if `mod <= 1`. Assumes `exp >= 0` and `mod <= 2e9`.
// Complexity: fast_power O(log exp), mul O(1), Space O(1).
ll mul(ll a, ll b, ll mod = MOD) {
    a = (a % mod + mod) % mod;
    b = (b % mod + mod) % mod;
    return (a * b) % mod;
}

ll fast_power(ll base, ll exp, ll mod = MOD) {
    ll res = 1;
    base = (base % mod + mod) % mod;
    while (exp > 0) {
        if (exp & 1LL) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

// Problem: Find the sum of the XOR sum of every subset of `arr[0..n-1]` mod `mod`.
// Idea: If bit `b` is set in at least one element (i.e., set in the bitwise OR
//       of all elements), then exactly half of all 2^n subsets (2^(n-1)) have
//       bit `b` set in their XOR sum. Thus Answer = (OR_all * 2^(n-1)) % mod.
// Traps: Returns 0 if `n == 0`. Works for `n = 1` (`2^0 = 1`). Elements must
//        be non-negative.
// Complexity: Time O(N), Space O(1).
ll xorSum(const vector<ll> &arr, int n, ll mod = MOD) {
    if (n == 0) return 0;
    ll bits = 0;
    for (int i = 0; i < n; ++i) {
        bits |= arr[i];
    }
    return mul(bits, fast_power(2LL, n - 1, mod), mod);
}

int main() {
    vector<ll> arr = {1, 2, 3}; // Subsets XORs: 0,1,2,3,3,2,1,0 -> sum = 12
    cout << "Sum of subset XORs ({1,2,3}): " << xorSum(arr, (int)arr.size()) << "\n"; // 12

    vector<ll> single = {7};
    cout << "Sum of subset XORs ({7}): " << xorSum(single, 1) << "\n"; // 7

    vector<ll> empty_arr;
    cout << "Sum of subset XORs ({}): " << xorSum(empty_arr, 0) << "\n"; // 0
    return 0;
}
