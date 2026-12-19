// ============================================================================
// Modulo-K Zobrist Hashing (K-Appearance Frequency Verification)
// ============================================================================
// When to use:
//   - Verify whether EVERY distinct value in subarray A[l..r] appears a
//     multiple of K times (generalizes XOR hashing from K = 2 to any K >= 1).
//   - Count subarrays where every element's frequency is divisible by K:
//     subarray [l, r] is valid iff `pref[r] == pref[l - 1]` (use `map<Hash, int>`).
//   - Check if A[l..r] can be partitioned into K identical multisets.
//   - False-positive probability per query <= K^(-DIGITS):
//       DIGITS = 40 gives ~8e-20 for K = 3 (3^40 ~ 1.2e19, birthday-safe for
//       N <= 1e5 subarray counting). For K = 2, prefer 64-bit XOR Zobrist
//       (`Zobrist_Hashing.cpp`) or raise DIGITS >= 60.
//
// Complexities (N = array size, D = DIGITS):
//   - build:    O(N * D)
//   - is_valid: O(D)
//   - Space:    O(N * D)
//
// Indexing & Traps:
//   - Input vector `a` is 0-based; range queries `is_valid(pref, l, r)` are
//     1-based inclusive [1..n].
//   - Call `clear_hash()` between test cases (REQUIRED if K changes!).
//   - Digit addition/subtraction uses overflow-free mod-K arithmetic so any
//     `1 <= K <= INT_MAX` works with zero signed overflow or negative wraparound.
// ============================================================================

using ull = unsigned long long;

// Problem: Fast, anti-hack 64-bit hash functor for `unordered_map` to prevent
//          Codeforces O(N^2) hash-collision TLE hacks.
// Idea: Add a per-run steady-clock salt and apply SplitMix64 avalanche mixing.
// Traps: Randomized per execution; never compare hashes across runs.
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

int K = 3;            // UPDATE: target multiplicity (K >= 1); call clear_hash() if changed
const int DIGITS = 40; // UPDATE: error <= K^(-DIGITS); >= 40 for K>=3, >= 60 for K=2

mt19937_64 rng_modk(chrono::steady_clock::now().time_since_epoch().count());
#define getrand(l, r) uniform_int_distribution<int>(l, r)(rng_modk)

// Problem: Represent a carryless base-K vector in (Z / K Z)^DIGITS supporting
//          exact digit-wise addition, subtraction, equality, and ordering.
// Idea: Adding any vector `c * K` times yields the all-zero vector; any non-
//       multiple leaves a nonzero digit with probability >= 1 - K^(-DIGITS).
// Traps: All digits stay in [0, K - 1]. `d[i] - (K - o.d[i])` avoids signed
//        32-bit overflow even when K is up to INT_MAX. Requires `K >= 1`.
// Complexity: Time O(DIGITS) per op, Space O(DIGITS).
struct Hash {
    array<int, DIGITS> d;
    Hash() { d.fill(0); }

    Hash operator+(const Hash& o) const {
        Hash res;
        if (K <= 1) return res;
        for (int i = 0; i < DIGITS; ++i) {
            int s = d[i] - (K - o.d[i]);
            res.d[i] = (s < 0 ? s + K : s);
        }
        return res;
    }

    Hash operator-(const Hash& o) const {
        Hash res;
        if (K <= 1) return res;
        for (int i = 0; i < DIGITS; ++i) {
            int s = d[i] - o.d[i];
            res.d[i] = (s < 0 ? s + K : s);
        }
        return res;
    }

    bool operator==(const Hash& o) const { return d == o.d; }
    bool operator<(const Hash& o) const { return d < o.d; }

    bool is_zero() const {
        for (int i = 0; i < DIGITS; ++i)
            if (d[i] != 0) return false;
        return true;
    }
};

unordered_map<ll, Hash, CustomHash> val_map;

// Problem: Reset value-to-vector mappings between test cases or when K changes.
// Idea: Clear global `val_map` so stale vectors modulo an old K are discarded.
// Traps: Must be called whenever K changes between test cases.
// Complexity: Time O(|val_map|), Space O(1).
void clear_hash() {
    val_map.clear();
}

// Problem: Return a consistent random nonzero mod-K vector for arbitrary `ll x`.
// Idea: Memoize a vector of `DIGITS` uniform integers in [0, K - 1] per distinct
//       key in `val_map`; force non-zero when `K > 1`.
// Traps: Works for negative values, 0, and arbitrary 64-bit `ll` keys.
// Complexity: Time O(DIGITS) on first lookup, O(1) expected cached; Space O(DIGITS).
Hash get_rand_val(ll x) {
    if (K <= 1) return Hash();
    auto it = val_map.find(x);
    if (it == val_map.end()) {
        Hash rv;
        for (int i = 0; i < DIGITS; ++i)
            rv.d[i] = getrand(0, K - 1);
        // Never assign the all-zero vector when K > 1
        if (rv.is_zero()) rv.d[0] = getrand(1, K - 1);
        val_map[x] = rv;
        return rv;
    }
    return it->second;
}

// Problem: Build 1-based prefix carryless mod-K hash array for 0-based `a`.
// Idea: `pref[i] = pref[i - 1] + get_rand_val(a[i - 1])`.
// Traps: Safe for empty input (`n = 0`), negative values, and value `0`.
// Complexity: Time O(N * DIGITS), Space O(N * DIGITS).
vector<Hash> build(const vector<ll>& a) {
    int n = (int)a.size();
    vector<Hash> pref(n + 1);
    for (int i = 1; i <= n; ++i) {
        pref[i] = pref[i - 1] + get_rand_val(a[i - 1]);
    }
    return pref;
}

// Problem: Check if every distinct value in 1-based range [l, r] appears a
//          multiple of K times.
// Idea: Subarray frequency vector is 0 (mod K) iff `pref[r] - pref[l - 1] == 0`.
// Traps: Requires `1 <= l <= r <= n` and `K >= 1`.
// Complexity: Time O(DIGITS), Space O(1).
bool is_valid(const vector<Hash>& pref, int l, int r) {
    return (pref[r] - pref[l - 1]).is_zero();
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // Check if every element in subarray appears a multiple of K = 3 times
    // 1-indexed:      1  2  3  4  5  6  7  8
    vector<ll> arr = { 5, 2, 5, 2, 5, 2, 8, 8 };

    K = 3;
    clear_hash();
    vector<Hash> pref = build(arr);

    // [1, 6] -> {5 (3x), 2 (3x)}
    cout << "Range [1, 6] all triples? "
         << (is_valid(pref, 1, 6) ? "YES" : "NO") << "\n"; // YES
    // [1, 4] -> {5 (2x), 2 (2x)}
    cout << "Range [1, 4] all triples? "
         << (is_valid(pref, 1, 4) ? "YES" : "NO") << "\n"; // NO
    // [1, 8] -> {5 (3x), 2 (3x), 8 (2x)}
    cout << "Range [1, 8] all triples? "
         << (is_valid(pref, 1, 8) ? "YES" : "NO") << "\n"; // NO

    clear_hash();
    return 0;
}
