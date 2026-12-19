// ============================================================================
// SOS DP (Sum Over Subsets & Sum Over Supersets)
// ============================================================================
// When to use:
//   - Compute aggregate functions (Sum, Max, Min, Or) over all submasks or
//     supermasks of every bitmask in [0 .. (1 << bits) - 1].
//   - Strictly faster than O(3^bits) submask enumeration when bits >= 15.
//   - Typical constraints: bits <= 20..22 (20 * 2^20 ~= 2e7 ops).
//   - Common trick (pairs with A[i] & A[j] == 0):
//       Build freq[x], run `sub = sosSubset(freq, bits)`.
//       Count of j with (x & A[j]) == 0 is `sub[(~x) & ((1 << bits) - 1)]`.
//   - Inverse transform (Mobius inversion over subset/superset lattice):
//       Replace `+=` with `-=` in the same loops.
//
// Complexities (B = bits, M = 2^B):
//   - sosSubset / sosSuperset: O(B * 2^B)
//   - Space:                   O(2^B)
//
// Indexing & Traps:
//   - Bit dimension `i` MUST be the OUTER loop and `mask` the INNER loop;
//     reversing them double-counts subsets.
//   - Guarded by MAX_BITS: returns empty vector if bits < 0 or bits > MAX_BITS.
//   - Input `a` may have size < (1 << bits) (padded with 0) or > (1 << bits)
//     (truncated to first 1 << bits entries).
//   - To switch from Sum to Max/Min: pad missing entries with -INF / +INF and
//     replace `+=` with `max` / `min`.
// ============================================================================

const int MAX_BITS = 20; // UPDATE: max bit width (2^20 = 1,048,576; keep <= 22 for 256MB)

// Problem: For every mask in [0 .. (1 << bits) - 1], compute
//          F[mask] = sum of a[x] over all submasks x of mask ((x & mask) == x).
// Idea: Process bits i = 0 .. bits - 1 one at a time. After step i, dp[mask]
//       aggregates all submasks that may differ from mask in bits [0..i].
//       When bit i is ON in mask, add dp[mask ^ (1 << i)] (bit i OFF).
// Traps: Bit loop `i` MUST be outer. Returns {} if bits < 0 or bits > MAX_BITS.
//        Uses ll to avoid 32-bit sum overflow across up to 2^bits elements.
// Complexity: Time O(bits * 2^bits), Space O(2^bits).
vector<ll> sosSubset(const vector<ll> &a, int bits) {
    if (bits < 0 || bits > MAX_BITS) return {};
    int sz = 1 << bits;
    vector<ll> dp(sz, 0);
    int lim = min(sz, (int)a.size());
    for (int i = 0; i < lim; i++) dp[i] = a[i];

    for (int i = 0; i < bits; i++) {
        for (int mask = 0; mask < sz; mask++) {
            if (mask & (1 << i)) {
                // UPDATE: Change += to max() / min() (and pad with -INF / +INF)
                dp[mask] += dp[mask ^ (1 << i)];
            }
        }
    }
    return dp;
}

// Problem: For every mask in [0 .. (1 << bits) - 1], compute
//          F[mask] = sum of a[x] over all supermasks x of mask ((x & mask) == mask).
// Idea: Process bits i = 0 .. bits - 1 one at a time. When bit i is OFF in
//       mask, pull from dp[mask ^ (1 << i)] (bit i ON) so dp[mask] aggregates
//       all supermasks differing from mask in bits [0..i].
// Traps: Bit loop `i` MUST be outer. Returns {} if bits < 0 or bits > MAX_BITS.
// Complexity: Time O(bits * 2^bits), Space O(2^bits).
vector<ll> sosSuperset(const vector<ll> &a, int bits) {
    if (bits < 0 || bits > MAX_BITS) return {};
    int sz = 1 << bits;
    vector<ll> dp(sz, 0);
    int lim = min(sz, (int)a.size());
    for (int i = 0; i < lim; i++) dp[i] = a[i];

    for (int i = 0; i < bits; i++) {
        for (int mask = sz - 1; mask >= 0; mask--) {
            if (!(mask & (1 << i))) {
                // UPDATE: Change += to max() / min() (and pad with -INF / +INF)
                dp[mask] += dp[mask ^ (1 << i)];
            }
        }
    }
    return dp;
}

int main() {
    int bits = 3; // Masks 0..7
    vector<ll> a = {1, 2, 3, 4, 5, 6, 7, 8};

    vector<ll> sub = sosSubset(a, bits);
    vector<ll> sup = sosSuperset(a, bits);

    cout << "Subset sum for mask 5 (101 -> {0,1,4,5}): " << sub[5] << "\n";
    cout << "Superset sum for mask 1 (001 -> {1,3,5,7}): " << sup[1] << "\n";

    // Disjoint-pair count example: pairs (i, j) with (arr[i] & arr[j]) == 0
    vector<int> arr = {1, 2, 4, 5};
    vector<ll> freq(1 << bits, 0);
    for (int x : arr) freq[x]++;
    vector<ll> sub_cnt = sosSubset(freq, bits);
    int full = (1 << bits) - 1;
    ll disjoint_pairs = 0;
    for (int x : arr) disjoint_pairs += sub_cnt[(~x) & full];
    cout << "Ordered pairs with (a[i] & a[j]) == 0: " << disjoint_pairs << "\n";
    return 0;
}
