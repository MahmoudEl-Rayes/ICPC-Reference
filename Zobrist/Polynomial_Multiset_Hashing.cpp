// ============================================================================
// Polynomial Multiset Hashing (Double-Modulo Power-Sum Hash)
// ============================================================================
// When to use:
//   - Commutative (order-independent) multiset hashing without hash maps:
//       H(S) = sum_{x in S} (B1^x mod MOD1, B2^x mod MOD2).
//   - O(1) subarray anagram / multiset equality (`is_same_multiset`),
//     O(1) 1..K permutation verification (`is_permutation`), and direct O(1)
//     multiset union (`+`) / difference (`-`).
//   - Double modulo (1e9+7 and 998244353) gives collision probability ~1e-18.
//   - Prefer this over `Zobrist_Hashing.cpp` when values are small [0..MAXV]
//     (zero `unordered_map` overhead); falls back to O(log MOD) `mod_pow` for
//     negative values or values > max_val.
//
// Complexities (N = array size, V = precomputed max_val <= MAXV):
//   - init_multiset_hash:  O(V)
//   - build_multiset_hash: O(N) for x in [0..V], O(N log MOD) if out-of-table
//   - get_hash / queries:  O(1)
//   - Space:               O(N + V)
//
// Indexing & Traps:
//   - Input vector `a` is 0-based; all range queries [l, r] are 1-based [1..n].
//   - Call `init_multiset_hash(max_val)` with `max_val >= N` if querying
//     `is_permutation` up to length N (clamped to MAXV to guard OOB/OOM).
//   - Randomized bases are chosen in [1000, MOD - 2] (excluding MOD - 1 = -1
//     which has order 2).
// ============================================================================

const ll MOD1 = 1000000007LL; // UPDATE: prime mod 1
const ll MOD2 = 998244353LL;  // UPDATE: prime mod 2
const int MAXV = 1000005;     // UPDATE: max precomputed value & permutation length

mt19937_64 rng_pmh(chrono::steady_clock::now().time_since_epoch().count());
#define getrand(l, r) uniform_int_distribution<ll>(l, r)(rng_pmh)

// Problem: Represent a double-modulo commutative multiset hash supporting
//          O(1) multiset union (`+`), difference (`-`), and equality (`==`).
// Idea: Store residues (h1 mod MOD1, h2 mod MOD2) in [0, MOD - 1].
// Traps: Both residues must stay normalized in [0, MOD - 1] so subtraction
//        never yields negative residues.
// Complexity: Time O(1) per op, Space O(1).
struct Hash {
    ll h1 = 0, h2 = 0;

    Hash operator+(const Hash& o) const {
        ll a = h1 + o.h1;
        if (a >= MOD1) a -= MOD1;
        ll b = h2 + o.h2;
        if (b >= MOD2) b -= MOD2;
        return {a, b};
    }

    Hash operator-(const Hash& o) const {
        ll a = h1 - o.h1;
        if (a < 0) a += MOD1;
        ll b = h2 - o.h2;
        if (b < 0) b += MOD2;
        return {a, b};
    }

    bool operator==(const Hash& o) const {
        return h1 == o.h1 && h2 == o.h2;
    }
};

// Global randomized bases and precomputed power / permutation tables
ll base1 = 0, base2 = 0;
vector<ll> pow1_tbl, pow2_tbl;
vector<Hash> perm_target;

// Problem: Compute (base^exp) % mod safely for non-negative `exp`.
// Idea: Binary exponentiation in 64-bit `ll` (mod < 2e9 so mod^2 < 4e18 < LLONG_MAX).
// Traps: Assumes `mod > 0` and `exp >= 0`.
// Complexity: Time O(log exp), Space O(1).
ll mod_pow(ll base, ll exp, ll mod) {
    ll res = 1;
    base %= mod;
    if (base < 0) base += mod;
    while (exp > 0) {
        if (exp & 1) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

// Problem: Initialize random bases and precompute B^x tables + 1..k permutation
//          targets for x in [0..max_val].
// Idea: Pick random bases in [1000, MOD - 2] (avoiding -1) and iterate powers.
// Traps: Clamps `max_val` to [0, MAXV] to guard against negative sizes or OOM.
//        Re-calling resets all tables cleanly between test cases.
// Complexity: Time O(max_val), Space O(max_val).
void init_multiset_hash(int max_val) {
    if (max_val < 0) max_val = 0;
    if (max_val > MAXV) max_val = MAXV;

    base1 = getrand(1000, MOD1 - 2);
    base2 = getrand(1000, MOD2 - 2);

    pow1_tbl.assign(max_val + 1, 1);
    pow2_tbl.assign(max_val + 1, 1);
    perm_target.assign(max_val + 1, {0, 0});

    for (int i = 1; i <= max_val; ++i) {
        pow1_tbl[i] = (pow1_tbl[i - 1] * base1) % MOD1;
        pow2_tbl[i] = (pow2_tbl[i - 1] * base2) % MOD2;
        perm_target[i] = perm_target[i - 1] + Hash{pow1_tbl[i], pow2_tbl[i]};
    }
}

// Problem: Map any 64-bit integer `x` (including negative or > max_val) to
//          (base1^x mod MOD1, base2^x mod MOD2).
// Idea: O(1) lookup when `0 <= x <= max_val`; otherwise reduce exponent modulo
//       `MOD - 1` (Fermat's Little Theorem) and compute via `mod_pow`.
// Traps: Requires `init_multiset_hash` to have initialized `base1`, `base2`.
// Complexity: Time O(1) in-table, O(log MOD) fallback; Space O(1).
Hash get_val_hash(ll x) {
    if (x >= 0 && x < (int)pow1_tbl.size()) {
        return {pow1_tbl[x], pow2_tbl[x]};
    }
    ll e1 = x % (MOD1 - 1);
    if (e1 < 0) e1 += MOD1 - 1;
    ll e2 = x % (MOD2 - 1);
    if (e2 < 0) e2 += MOD2 - 1;
    return {mod_pow(base1, e1, MOD1), mod_pow(base2, e2, MOD2)};
}

// Problem: Build 1-based prefix multiset hash array for 0-based input `a`.
// Idea: `pref[i] = pref[i - 1] + get_val_hash(a[i - 1])`.
// Traps: Auto-initializes bases if `init_multiset_hash` was not called yet.
//        Safe for empty input (`n = 0`), negative values, and value `0`.
// Complexity: Time O(N) for values in [0..max_val], Space O(N).
vector<Hash> build_multiset_hash(const vector<ll>& a) {
    if (pow1_tbl.empty()) init_multiset_hash(0);
    int n = (int)a.size();
    vector<Hash> pref(n + 1, {0, 0});
    for (int i = 1; i <= n; ++i) {
        pref[i] = pref[i - 1] + get_val_hash(a[i - 1]);
    }
    return pref;
}

// Problem: Return the multiset hash of 1-based inclusive range [l, r].
// Idea: `pref[r] - pref[l - 1]` under double-modulo arithmetic.
// Traps: Requires `1 <= l <= r <= n`.
// Complexity: Time O(1), Space O(1).
inline Hash get_hash(const vector<Hash>& pref, int l, int r) {
    return pref[r] - pref[l - 1];
}

// Problem: Check if 1-based subarrays [l1, r1] and [l2, r2] are identical multisets.
// Idea: Two ranges match iff they have equal length and equal power-sum hashes.
// Traps: Requires valid 1-based ranges.
// Complexity: Time O(1), Space O(1).
inline bool is_same_multiset(const vector<Hash>& pref, int l1, int r1, int l2, int r2) {
    if ((r1 - l1) != (r2 - l2)) return false;
    return get_hash(pref, l1, r1) == get_hash(pref, l2, r2);
}

// Problem: Check if 1-based subarray [l, r] is a permutation of {1..r-l+1}.
// Idea: Compare range hash against precomputed `perm_target[len]`.
// Traps: Ensure `init_multiset_hash(max_val)` was called with `max_val >= N`.
// Complexity: Time O(1), Space O(1).
inline bool is_permutation(const vector<Hash>& pref, int l, int r) {
    return get_hash(pref, l, r) == perm_target[r - l + 1];
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // 1-indexed:      1  2  3  4  5  6
    vector<ll> arr = { 3, 1, 2, 2, 3, 1 };

    // Initialize power tables up to max(N, MAX_VAL)
    init_multiset_hash(6);
    vector<Hash> pref = build_multiset_hash(arr);

    cout << "[1..3] same multiset as [4..6]? "
         << (is_same_multiset(pref, 1, 3, 4, 6) ? "YES" : "NO") << "\n"; // YES
    cout << "[1..3] is permutation of 1..3?  "
         << (is_permutation(pref, 1, 3) ? "YES" : "NO") << "\n";         // YES
    cout << "[2..4] is permutation of 1..3?  "
         << (is_permutation(pref, 2, 4) ? "YES" : "NO") << "\n";         // NO

    return 0;
}
