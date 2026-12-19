// ============================================================================
// Zobrist Hashing (Randomized Multiset, Permutation & XOR Parity Hash)
// ============================================================================
// When to use:
//   - Order-independent range queries on arbitrary 64-bit integer values
//     (positive, zero, or negative) without coordinate compression:
//       1. Range multiset / anagram equality (`are_equal_multisets`).
//       2. Range permutation of 1..K check (`is_permutation`).
//       3. Range all-even-frequency check (`all_even_frequencies`).
//   - Collision probability per query: ~2^-64 (~5e-20) per hash channel;
//     comparing both sum and XOR makes multiset/permutation checks ~2^-128.
//   - For O(1) zero-map stateless hashing, `CustomHash()(x)` can replace
//     `val_to_rand` directly.
//
// Complexities (N = array size):
//   - build:                 O(N) expected
//   - are_equal_multisets:   O(1)
//   - is_permutation:        O(1)
//   - all_even_frequencies:  O(1)
//   - Space:                 O(N)
//
// Indexing & Traps:
//   - Input vector `a` is 0-based; all range queries [l, r] are 1-based [1..n].
//   - Uses `ull` (unsigned long long) wraparound arithmetic so prefix sums
//     have ZERO signed overflow UB.
//   - Uses `CustomHash` (SplitMix64 + runtime clock salt) in `unordered_map`
//     to prevent Codeforces anti-hash O(N^2) TLE hacks.
//   - Call `clear()` between test cases to reclaim `val_to_rand` memory.
// ============================================================================

using ull = unsigned long long;

#define getrand(l, r) uniform_int_distribution<ull>(l, r)(rng)

// Problem: Fast, anti-hack 64-bit hash functor for `unordered_map` / `unordered_set`
//          and stateless Zobrist value mixing.
// Idea: Add a per-run steady-clock salt to `x` and apply SplitMix64 avalanche
//       mixing using unsigned 64-bit wraparound arithmetic.
// Traps: Randomized per execution; never compare hashes across separate runs.
// Complexity: Time O(1), Space O(1).
struct CustomHash {
    static ull splitmix64(ull x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    ull operator()(ull x) const {
        static const ull FIXED_RANDOM =
            (ull)chrono::steady_clock::now().time_since_epoch().count();
        return splitmix64(x + FIXED_RANDOM);
    }
};

// Problem: Answer O(1) static subarray multiset equality, 1..K permutation,
//          and all-even-frequency (XOR parity) queries on arbitrary `ll` arrays.
// Idea: Map each distinct value `x` to a nonzero random 64-bit `ull` value.
//       Maintain 1-based prefix sums (mod 2^64) and prefix XORs, plus target
//       sum/XOR hashes for ideal permutations {1..k}.
// Traps:
//   - All query indices are 1-based inclusive [1..n].
//   - Empty ranges (`l > r`): two empty ranges are equal multisets, vacuous
//     `all_even_frequencies` is true, and `is_permutation` returns false.
//   - Out-of-bounds queries (`l < 1 || r > n`) safely return false.
//   - Zero hash values are forbidden (`getrand(1, ~0ULL)`) so odd counts never
//     cancel silently.
// Complexity: Build O(N) expected, Query O(1), Space O(N).
struct RandomizedHash {
    mt19937_64 rng;

    int n = 0;
    vector<ull> pref_sum;
    vector<ull> pref_xor;
    vector<ull> perm_target; // Precomputed sum hashes for 1..k permutations
    vector<ull> perm_xor;    // Precomputed XOR hashes for 1..k permutations
    unordered_map<ll, ull, CustomHash> val_to_rand;

    RandomizedHash() {
        static ull seed_nonce = 0;
        ull seed = (ull)chrono::steady_clock::now().time_since_epoch().count();
        rng.seed(CustomHash::splitmix64(seed + ++seed_nonce));
    }

    ull get_rand_val(ll x) {
        auto it = val_to_rand.find(x);
        if (it == val_to_rand.end()) {
            // Nonzero 64-bit random value in [1, 2^64 - 1]
            ull rv = getrand(1ULL, ~0ULL);
            val_to_rand[x] = rv;
            return rv;
        }
        return it->second;
    }

    void build(const vector<ll>& a) {
        n = (int)a.size();
        pref_sum.assign(n + 1, 0);
        pref_xor.assign(n + 1, 0);
        perm_target.assign(n + 1, 0);
        perm_xor.assign(n + 1, 0);

        for (int i = 1; i <= n; ++i) {
            ull rv = get_rand_val(a[i - 1]);
            pref_sum[i] = pref_sum[i - 1] + rv;
            pref_xor[i] = pref_xor[i - 1] ^ rv;
        }

        // Precompute ideal hashes for permutations {1, 2, ..., k}
        for (int k = 1; k <= n; ++k) {
            ull rv = get_rand_val(k);
            perm_target[k] = perm_target[k - 1] + rv;
            perm_xor[k] = perm_xor[k - 1] ^ rv;
        }
    }

    // 1-based inclusive: do [l1, r1] and [l2, r2] form the same multiset?
    bool are_equal_multisets(int l1, int r1, int l2, int r2) const {
        if ((r1 - l1) != (r2 - l2)) return false;
        ull sum1 = pref_sum[r1] - pref_sum[l1 - 1];
        ull sum2 = pref_sum[r2] - pref_sum[l2 - 1];
        ull xor1 = pref_xor[r1] ^ pref_xor[l1 - 1];
        ull xor2 = pref_xor[r2] ^ pref_xor[l2 - 1];
        return sum1 == sum2 && xor1 == xor2;
    }

    // 1-based inclusive: is [l, r] a permutation of {1, ..., r - l + 1}?
    bool is_permutation(int l, int r) const {
        int len = r - l + 1;
        ull range_sum = pref_sum[r] - pref_sum[l - 1];
        ull range_xor = pref_xor[r] ^ pref_xor[l - 1];
        return range_sum == perm_target[len] && range_xor == perm_xor[len];
    }

    // 1-based inclusive: does every distinct value in [l, r] appear evenly?
    bool all_even_frequencies(int l, int r) const {
        return (pref_xor[r] ^ pref_xor[l - 1]) == 0;
    }

    // Reset internal states between test cases
    void clear() {
        n = 0;
        val_to_rand.clear();
        pref_sum.clear();
        pref_xor.clear();
        perm_target.clear();
        perm_xor.clear();
    }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // 1-indexed:      1  2  3  4  5  6  7  8
    vector<ll> arr = { 3, 1, 2, 2, 3, 1, 5, 5 };

    RandomizedHash zh;
    zh.build(arr);

    cout << "[1..3] same multiset as [4..6]? "
         << (zh.are_equal_multisets(1, 3, 4, 6) ? "YES" : "NO") << "\n"; // YES
    cout << "[1..3] is permutation of 1..3?  "
         << (zh.is_permutation(1, 3) ? "YES" : "NO") << "\n";            // YES
    cout << "[2..4] is permutation of 1..3?  "
         << (zh.is_permutation(2, 4) ? "YES" : "NO") << "\n";            // NO
    cout << "[1..8] all even frequencies?    "
         << (zh.all_even_frequencies(1, 8) ? "YES" : "NO") << "\n";      // YES

    zh.clear();
    return 0;
}
