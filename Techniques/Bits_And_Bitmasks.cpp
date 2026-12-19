// ============================================================================
// Bits & Bitmasks Toolkit (Bit Twiddling, Submasks, Gosper's Hack & Bit Math)
// ============================================================================
// When to use:
//   - O(1) bit queries, toggles, LSB/MSB extraction, and power-of-2 checks.
//   - Submask DP over all masks in O(3^N) total (safe up to N <= 16; for
//     N >= 17..22 use SOS DP in O(N * 2^N) instead).
//   - Enumerating all K-bit subsets of N elements in lex order (Gosper's Hack).
//   - Prefix popcount sum over [0, N] in O(log N).
//
// Complexities (N = bit width or upper bound):
//   - Single-bit / LSB / MSB / LOG2 / next_same_popcount: O(1)
//   - enumerate_submasks(mask):                           O(2^popcount(mask))
//   - gospers_hack(n, k):                                 O(C(n, k))
//   - count_total_set_bits_0_to_n(n):                     O(log N)
//   - compute_sos_dp(dp, n):                              O(N * 2^N)
//
// Indexing & Traps:
//   - Bit indices are 0-based in [0..63]. All shifts use `ull` internally so
//     there is ZERO signed shift UB (`1 << 31` or `1LL << 63`).
//   - `__builtin_clz` / `__builtin_ctz` are UB on 0; all wrappers guard `x == 0`.
//   - `LOG2(x)` guards `x <= 0` (returns -1).
//   - Inline zero-allocation submask loop idiom:
//       for (int sub = mask; ; sub = (sub - 1) & mask) {
//           // process sub
//           if (sub == 0) break;
//       }
//   - `count_total_set_bits_0_to_n(n)` fits in signed `ll` up to `n < 2^58`
//     (~2.88e17); for larger `n`, change return type to `ull`.
// ============================================================================

using ull = unsigned long long;

const int MAX_SOS_BITS = 22; // UPDATE: max bit width for SOS DP (2^22 ~ 4.2e6)

// Problem: Read, set/clear, or flip the `ind`-th bit (0-based) of 64-bit `num`.
// Idea: Cast to `ull` before shifting so bit 63 never triggers signed shift UB.
// Traps: Requires `0 <= ind < 64`.
// Complexity: Time O(1), Space O(1).
inline bool get_bit(ll num, int ind) {
    return (((ull)num >> ind) & 1ULL) != 0;
}

inline ll set_bit(ll num, int ind, bool val = true) {
    ull u = (ull)num;
    u = val ? (u | (1ULL << ind)) : (u & ~(1ULL << ind));
    return (ll)u;
}

inline ll flip_bit(ll num, int ind) {
    return (ll)((ull)num ^ (1ULL << ind));
}

// Problem: Isolate or clear the lowest set bit, or toggle trailing 0/1 runs.
// Idea: Two's-complement identities on `ull`: `u & -u` isolates LSB,
//       `u & (u - 1)` clears LSB, `u | (u + 1)` sets lowest 0-bit,
//       `u | (u - 1)` fills trailing 0s, `u & (u + 1)` clears trailing 1s.
// Traps: Using `ull` avoids signed overflow UB on `LLONG_MIN` / `LLONG_MAX`.
//        On `num == 0`: `extract_last_bit` and `clear_last_set_bit` return 0.
// Complexity: Time O(1), Space O(1).
inline ll extract_last_bit(ll num) {
    return (ll)((ull)num & -(ull)num);
}

inline ll get_lsb_value(ll x) {
    return (ll)((ull)x & -(ull)x);
}

inline ll clear_last_set_bit(ll num) {
    return (ll)((ull)num & ((ull)num - 1ULL));
}

inline ll turn_on_last_zero(ll num) {
    return (ll)((ull)num | ((ull)num + 1ULL));
}

inline ll turn_on_last_consecutive_zeroes(ll num) {
    return (ll)((ull)num | ((ull)num - 1ULL));
}

inline ll clear_all_trailing_ones(ll num) {
    return (ll)((ull)num & ((ull)num + 1ULL));
}

// Problem: Test powers of 2, compute fast mod 2^k, and test divisibility by 2^k.
// Idea: A positive integer is a power of 2 iff `num & (num - 1) == 0`.
//       Divisibility by 2^k checks that the lowest k bits are all 0.
// Traps: `is_power_of_two(0)` is false. `mod_power_of_two` returns -1 if `mod`
//        is not a positive power of 2; for negative `num`, returns Euclidean
//        remainder in [0, mod - 1]. `is_divisible_by_power_of_two` guards
//        `k < 0` (false) and `k >= 64` (only 0 is divisible).
// Complexity: Time O(1), Space O(1).
inline bool is_power_of_two(ll num) {
    return num > 0 && (num & (num - 1LL)) == 0;
}

inline ll mod_power_of_two(ll num, ll mod) {
    if (!is_power_of_two(mod)) return -1;
    return num & (mod - 1LL);
}

inline bool is_divisible_by_power_of_two(ll num, int k) {
    if (k < 0) return false;
    if (k == 0) return true;
    if (k >= 64) return num == 0;
    return ((ull)num & ((1ULL << k) - 1ULL)) == 0;
}

// Problem: Zero-safe O(1) MSB/LSB indices, MSB value, floor(log2), and ctz.
// Idea: Wrap GCC hardware builtins (`__builtin_clz`, `__builtin_clzll`,
//       `__builtin_ctzll`) with explicit zero/non-positive guards.
// Traps: `get_msb_index(0) == -1`, `get_lsb_index(0) == -1`, `LOG2(<=0) == -1`,
//        `count_trailing_zeros(0) == 64`. For negative `x`, bit 63 is set so
//        `get_msb_index` returns 63 and `get_msb_value` returns `LLONG_MIN`.
// Complexity: Time O(1), Space O(1).
inline int get_msb_index(ll x) {
    if (x == 0) return -1;
    return 63 - __builtin_clzll((ull)x);
}

inline ll get_msb_value(ll x) {
    if (x == 0) return 0;
    return (ll)(1ULL << (63 - __builtin_clzll((ull)x)));
}

inline int get_lsb_index(ll x) {
    if (x == 0) return -1;
    return __builtin_ctzll((ull)x);
}

inline int LOG2(int x) {
    if (x <= 0) return -1;
    return 31 - __builtin_clz((unsigned int)x);
}

inline int LOG2(ll x) {
    if (x <= 0) return -1;
    return 63 - __builtin_clzll((ull)x);
}

inline int count_trailing_zeros(ll x) {
    if (x == 0) return 64;
    return __builtin_ctzll((ull)x);
}

// Problem: Enumerate all submasks of `mask` in descending order (including 0).
// Idea: Subtracting 1 clears the lowest set bit of `sub` and sets all lower
//       bits; ANDing with `mask` snaps them back to the largest smaller submask.
// Traps: Returns empty vector if `mask < 0`. Always includes 0 at the end
//        (even when `mask == 0`). For tight DP loops, inline the `for` loop
//        directly to avoid vector allocation.
// Complexity: Time O(2^popcount(mask)), Space O(2^popcount(mask)).
inline vector<int> enumerate_submasks(int mask) {
    vector<int> res;
    if (mask < 0) return res;
    for (int sub = mask; ; sub = (sub - 1) & mask) {
        res.push_back(sub);
        if (sub == 0) break;
    }
    return res;
}

// Problem: Compute the next larger positive 63-bit integer with the same
//          popcount as `x` (Snoob / Gosper's step).
// Idea: Add the lowest set bit (`ripple = u + (u & -u)`) to turn the rightmost
//       contiguous block of 1s into a carry bit, then push the remaining
//       `(block_len - 1)` ones down to the lowest bit positions via right shift.
// Traps: Returns 0 if `x <= 0`. Returns -1 if the next value would overflow
//        signed 63-bit `ll` (`ripple >= 2^63`). Avoids slow integer division.
// Complexity: Time O(1), Space O(1).
inline ll next_same_popcount(ll x) {
    if (x <= 0) return 0;
    ull u = (ull)x;
    ull smallest = u & -u;
    ull ripple = u + smallest;
    if (ripple >= (1ULL << 63)) return -1;
    ull ones = (u ^ ripple) >> (__builtin_ctzll(u) + 2);
    return (ll)(ripple | ones);
}

// Problem: Generate all `n`-bit masks with exactly `k` set bits in ascending
//          order (Gosper's Hack).
// Idea: Start at `(1 << k) - 1` and repeatedly advance with `next_same_popcount`
//       while `< (1ULL << n)`.
// Traps: Returns empty vector if `n < 0 || k < 0 || k > n || n > 62`.
//        When `k == 0`, returns `{0}`. Beware output size C(n, k) for large n.
// Complexity: Time O(C(n, k)), Space O(C(n, k)).
inline vector<ll> gospers_hack(int n, int k) {
    vector<ll> res;
    if (n < 0 || k < 0 || k > n || n > 62) return res;
    if (k == 0) {
        res.push_back(0);
        return res;
    }
    ull cur = (1ULL << k) - 1ULL;
    ull limit = 1ULL << n;
    while (cur < limit) {
        res.push_back((ll)cur);
        ull c = cur & -cur;
        ull r = cur + c;
        if (r >= limit) break;
        cur = r | ((cur ^ r) >> (__builtin_ctzll(cur) + 2));
    }
    return res;
}

// Problem: Count the total number of set bits across all integers in [0, n].
// Idea: Bit `i` alternates 0 and 1 in cycles of length `2^(i+1)`, with `2^i`
//       zeros followed by `2^i` ones in each cycle. Sum full cycles plus the
//       partial trailing cycle across all active bits `i`.
// Traps: Returns 0 if `n <= 0`. Uses `ull` internally so `n + 1` and `cycle`
//        never overflow; result fits in signed `ll` for `n < 2^58` (~2.88e17).
// Complexity: Time O(log N), Space O(1).
inline ll count_total_set_bits_0_to_n(ll n) {
    if (n <= 0) return 0;
    ull un = (ull)n;
    ull m = un + 1ULL;
    ull res = 0;
    for (int i = 0; i < 63; i++) {
        ull bit = 1ULL << i;
        if (bit > un) break;
        if (i == 62) {
            res += un - bit + 1ULL;
        } else {
            ull cycle = bit << 1;
            res += (m / cycle) * bit;
            ull rem = m % cycle;
            if (rem > bit) res += rem - bit;
        }
    }
    return (ll)res;
}

// Problem: Compute Sum Over Subsets `F[mask] = sum(A[sub])` for all submasks
//          of every `n`-bit mask.
// Idea: Transition one bit `i` at a time (outer loop) so every submask is
//       aggregated exactly once into its supermasks.
// Traps: Returns empty vector if `n < 0 || n > MAX_SOS_BITS` or
//        `(int)dp.size() != (1 << n)`. Bit loop `i` MUST remain outer.
// Complexity: Time O(N * 2^N), Space O(2^N).
inline vector<ll> compute_sos_dp(vector<ll> dp, int n) {
    if (n < 0 || n > MAX_SOS_BITS || (int)dp.size() != (1 << n)) return {};
    int limit = 1 << n;
    for (int i = 0; i < n; ++i) {
        for (int mask = 0; mask < limit; ++mask) {
            if (mask & (1 << i)) {
                dp[mask] += dp[mask ^ (1 << i)];
            }
        }
    }
    return dp;
}

int main() {
    cout << "Gosper's Hack (4 choose 2):";
    for (ll mask : gospers_hack(4, 2)) cout << " " << mask;
    cout << "\n";

    cout << "Submasks of 5 (101_2):";
    for (int sub : enumerate_submasks(5)) cout << " " << sub;
    cout << "\n";

    cout << "Total set bits in [0, 7]: " << count_total_set_bits_0_to_n(7) << "\n";

    vector<ll> sos = compute_sos_dp({1, 2, 4, 8}, 2);
    cout << "SOS DP of {1,2,4,8}: " << sos[0] << " " << sos[1]
         << " " << sos[2] << " " << sos[3] << "\n";
    return 0;
}
