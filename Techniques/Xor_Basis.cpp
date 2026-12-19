// ============================================================================
// XOR Basis (Linear Algebra over F2) & F2 Gaussian Elimination Toolkit
// ============================================================================
// When to use:
//   - Max/min subset XOR, K-th distinct/all subset XOR, span membership,
//     counting subsets with target XOR, and vector space intersection.
//   - Range [L, R] subset XOR queries via greedy prefix basis (insert at idx = r,
//     query with min_idx = l) in O(LOG_D) per update/query.
//   - Solving N linear XOR equations over M boolean variables in O(N * M / 64)
//     using bitset (safe up to N, M <= 2000).
//
// Complexities (D = LOG_D <= 62, N = equations, M = variables):
//   - insert / can / get_max / get_min_xor_with / get_representation: O(D)
//   - normalize / merge / intersect / is_same_span:                   O(D^2)
//   - get_kth_xor_subset / get_kth_all_subsets / get_min_nonzero:     O(D^2)
//   - count_ways:                                                     O(D + log N)
//   - gauss_f2:                                                       O(N * M / 64)
//   - total_xor_sum_of_subsets:                                       O(N)
//
// Indexing & Traps:
//   - Values must be non-negative and fit in [0, (1ULL << LOG_D) - 1].
//   - `LOG_D` must satisfy 1 <= LOG_D <= 62 so `1LL << LOG_D` never overflows.
//   - `normalize()` converts `basis` to RREF in-place; do NOT call it on a
//     basis still used for range [L, R] queries (it invalidates `last_idx`).
//   - `get_kth_xor_subset(k)` and `get_kth_all_subsets(k, N)` are 1-indexed
//     (k = 1 returns 0, the empty subset XOR); returns -1 if out of range.
//   - `gauss_f2` requires `0 <= m < MAX_VARS`; column `m` holds the RHS bit.
// ============================================================================

const int LOG_D = 60;     // UPDATE: 30 for <= 10^9, 60 for <= 10^18 (max 62)
const int MAX_VARS = 2010; // UPDATE: must be strictly greater than M

// Problem: Maintain a linear basis over F2 supporting static/range XOR span
//          queries, max/min XOR, K-th XOR, counting, merging, and intersection.
// Idea: Store at most one basis vector `basis[i]` whose MSB is bit `i`. For
//       range [L, R] queries, greedily keep the vector with the largest index
//       `last_idx[i]` at each bit and push older vectors downward.
// Traps: Call `clear()` between testcases. Do not mix `normalize()` (RREF)
//        with range `min_idx` queries on the same instance. Negative masks or
//        masks >= 2^LOG_D are rejected.
// Complexity: O(LOG_D) per insert/query, O(LOG_D^2) for RREF/merge/intersect,
//             Space O(LOG_D).
struct XorBasis {
    array<ll, LOG_D> basis{};
    array<int, LOG_D> last_idx{};
    int cur_size = 0;

    XorBasis() { clear(); }

    void clear() {
        basis.fill(0);
        last_idx.fill(-1);
        cur_size = 0;
    }

    // Inserts `mask` at index `idx` (default 0 for static arrays).
    // Returns true if rank increased, false if dependent.
    bool insert(ll mask, int idx = 0) {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!((mask >> i) & 1)) continue;
            if (!basis[i]) {
                basis[i] = mask;
                last_idx[i] = idx;
                cur_size++;
                return true;
            }
            // Greedy index swap: keep the basis vector that appeared latest
            if (idx > last_idx[i]) {
                swap(basis[i], mask);
                swap(idx, last_idx[i]);
            }
            mask ^= basis[i];
        }
        return false;
    }

    // Checks if `mask` can be formed using only basis elements with idx >= min_idx
    bool can(ll mask, int min_idx = 0) const {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!((mask >> i) & 1)) continue;
            if (!basis[i] || last_idx[i] < min_idx) return false;
            mask ^= basis[i];
        }
        return mask == 0;
    }

    // Maximum achievable (start_val ^ XOR_sum(S)) using elements with idx >= min_idx
    ll get_max(ll start_val = 0, int min_idx = 0) const {
        ll res = start_val;
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (basis[i] && last_idx[i] >= min_idx) {
                res = max(res, res ^ basis[i]);
            }
        }
        return res;
    }

    // Minimum achievable (x ^ XOR_sum(S)) using elements with idx >= min_idx
    ll get_min_xor_with(ll x, int min_idx = 0) const {
        ll res = x;
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (basis[i] && last_idx[i] >= min_idx) {
                res = min(res, res ^ basis[i]);
            }
        }
        return res;
    }

    // Transforms basis into Reduced Row Echelon Form (RREF) so pivot bits are independent
    void normalize() {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!basis[i]) continue;
            for (int j = i - 1; j >= 0; --j) {
                if (basis[j] && ((basis[i] >> j) & 1)) {
                    basis[i] ^= basis[j];
                }
            }
        }
    }

    // K-th smallest DISTINCT XOR subset (1-indexed; k = 1 returns 0).
    // Returns -1 if k <= 0 or k > 2^cur_size.
    ll get_kth_xor_subset(ll k) {
        if (k <= 0) return -1;
        normalize();
        vector<ll> clean_basis;
        for (int i = 0; i < LOG_D; i++) {
            if (basis[i]) clean_basis.push_back(basis[i]);
        }

        int sz = (int)clean_basis.size();
        if (k > (1LL << sz)) return -1;

        ll idx = k - 1; // 0-indexed (idx = 0 is empty subset = 0)
        ll ans = 0;
        for (int i = 0; i < sz; i++) {
            if ((idx >> i) & 1) {
                ans ^= clean_basis[i];
            }
        }
        return ans;
    }

    // K-th smallest XOR over ALL 2^total_elements subsets (with multiplicity).
    // Every distinct XOR appears 2^(total_elements - cur_size) times.
    // Returns -1 if k <= 0 or k > 2^total_elements.
    ll get_kth_all_subsets(ll k, int total_elements) {
        if (k <= 0) return -1;
        int free_vars = total_elements - cur_size;
        if (free_vars >= 62) return 0; // 2^free_vars > max k
        ll dup_count = 1LL << free_vars;
        ll distinct_k = (k - 1) / dup_count + 1;
        return get_kth_xor_subset(distinct_k);
    }

    // Number of subsets of `total_elements` items that XOR to `mask` modulo `mod`
    ll count_ways(ll mask, int total_elements, ll mod) const {
        if (mod <= 1 || total_elements < cur_size || !can(mask)) return 0;
        ll ways = 1, base = 2 % mod;
        int free_vars = total_elements - cur_size;
        while (free_vars > 0) {
            if (free_vars & 1) ways = (ways * base) % mod;
            base = (base * base) % mod;
            free_vars >>= 1;
        }
        return ways;
    }

    // Smallest non-zero XOR achievable from the basis, or 0 if basis is empty
    ll get_min_nonzero() {
        normalize();
        for (int i = 0; i < LOG_D; i++) {
            if (basis[i]) return basis[i];
        }
        return 0;
    }

    // Merges another XOR basis into this one
    void merge(const XorBasis &other) {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (other.basis[i]) {
                insert(other.basis[i], other.last_idx[i]);
            }
        }
    }

    // Checks if two bases generate the exact same vector space
    bool is_same_span(const XorBasis &other) const {
        if (cur_size != other.cur_size) return false;
        for (int i = 0; i < LOG_D; i++) {
            if (other.basis[i] && !can(other.basis[i])) return false;
        }
        return true;
    }

    // True iff there exists a non-empty subset among `total_elements` with XOR = 0
    bool has_zero_subset(int total_elements) const {
        return total_elements > cur_size;
    }

    // Bitmask of which `basis[i]` vectors XOR to `target`, or -1 if impossible
    ll get_representation(ll target) const {
        ll used_basis_mask = 0;
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!((target >> i) & 1)) continue;
            if (!basis[i]) return -1;
            target ^= basis[i];
            used_basis_mask ^= (1LL << i);
        }
        return target == 0 ? used_basis_mask : -1;
    }

    // Vector space intersection (Span(*this) intersect Span(other)) in O(LOG_D^2)
    XorBasis intersect(const XorBasis &other) const {
        XorBasis res;
        array<ll, LOG_D> all = basis;
        array<ll, LOG_D> comb = basis; // Component in Span(*this) for each slot

        for (int i = 0; i < LOG_D; i++) {
            if (!other.basis[i]) continue;
            ll mask = other.basis[i];
            ll cur_comb = 0;
            bool dependent = true;

            for (int j = LOG_D - 1; j >= 0; --j) {
                if (!((mask >> j) & 1)) continue;
                if (all[j]) {
                    mask ^= all[j];
                    cur_comb ^= comb[j];
                } else {
                    all[j] = mask;
                    comb[j] = cur_comb;
                    dependent = false;
                    break;
                }
            }
            // Invariant: mask ^ cur_comb is in Span(other) and cur_comb is in Span(*this)
            if (dependent && mask == 0 && cur_comb != 0) {
                res.insert(cur_comb);
            }
        }
        return res;
    }
};

// Problem: Solve N linear XOR equations over M boolean variables and output
//          the lexicographically largest valid assignment `(ans[0]..ans[m-1])`.
// Idea: Reverse columns so elimination pivots from `x_{m-1}` down to `x_0`.
//       During back-substitution, setting every free variable to 1 greedily
//       maximizes `(x_0, x_1, ..., x_{m-1})` lexicographically.
// Traps: Requires `m < MAX_VARS` (bit `m` is the RHS constant). Returns -1
//        if inconsistent or `m >= MAX_VARS`.
// Complexity: Time O(N * M / 64 + N * M) (column reverse is O(N * M),
//             elimination is O(N * M / 64)), Space O(N * MAX_VARS / 64).
int gauss_f2(int n, int m, vector<bitset<MAX_VARS>> a, bitset<MAX_VARS> &ans) {
    if (m >= MAX_VARS) return -1;

    // Reverse columns so earlier variables become free before later ones
    for (int i = 0; i < n; i++) {
        bitset<MAX_VARS> tmp;
        for (int j = 0; j < m; j++) tmp[j] = a[i][m - j - 1];
        tmp[m] = a[i][m];
        a[i] = tmp;
    }

    int rank = 0;
    vector<int> pos(m, -1);
    for (int col = 0, row = 0; col < m && row < n; ++col) {
        int mx = row;
        for (int i = row; i < n; ++i) {
            if (a[i][col]) { mx = i; break; }
        }
        if (!a[mx][col]) continue;

        swap(a[mx], a[row]);
        pos[col] = row;

        for (int i = row + 1; i < n; ++i) {
            if (a[i][col]) a[i] ^= a[row];
        }
        ++row;
        ++rank;
    }

    // Check for inconsistent rows: 0 0 ... 0 = 1
    for (int i = rank; i < n; ++i) {
        if (a[i][m]) return -1;
    }

    ans.reset();
    // Backward substitution: set free variables to 1 for lex largest assignment
    for (int i = m - 1; i >= 0; i--) {
        if (pos[i] == -1) {
            ans[i] = true;
        } else {
            int k = pos[i];
            for (int j = i + 1; j < m; j++) {
                if (a[k][j]) ans[i] = ans[i] ^ ans[j];
            }
            ans[i] = ans[i] ^ a[k][m];
        }
    }

    // Reverse bits back to original variable order
    bitset<MAX_VARS> tmp;
    for (int j = 0; j < m; j++) tmp[j] = ans[m - j - 1];
    ans = tmp;

    int free_vars = 0;
    for (int i = 0; i < m; ++i) {
        if (pos[i] == -1) free_vars++;
    }
    return free_vars;
}

// Problem: Compute sum_{S subset of arr} XOR_sum(S) modulo `mod`.
// Idea: Any bit present in at least one element (bitwise OR of all elements)
//       is set in the XOR sum of exactly half (2^(N-1)) of all 2^N subsets.
// Traps: Returns 0 if `arr` is empty or `mod <= 1`. Requires non-negative
//        elements and `mod <= 2e9` so intermediate products fit in `ll`.
// Complexity: Time O(N), Space O(1).
ll total_xor_sum_of_subsets(const vector<ll> &arr, ll mod) {
    int n = (int)arr.size();
    if (n == 0 || mod <= 1) return 0;
    ll total_or = 0;
    for (ll x : arr) total_or |= x;

    ll p2 = 1;
    for (int i = 0; i < n - 1; i++) {
        p2 = (p2 * 2LL) % mod;
    }
    return ((total_or % mod) * p2) % mod;
}

int main() {
    XorBasis basis;
    vector<ll> arr = {3, 5, 6}; // Distinct span: {0, 3, 5, 6}, rank = 2
    for (int i = 0; i < (int)arr.size(); i++) {
        basis.insert(arr[i], i);
    }

    cout << "Max XOR: " << basis.get_max() << "\n";                      // 6
    cout << "Can 3 in [1..2]: " << basis.can(3, 1) << "\n";              // 1 (5 ^ 6 = 3)
    cout << "Can 3 in [2..2]: " << basis.can(3, 2) << "\n";              // 0 (only {6})
    cout << "1st..4th distinct XOR: "
         << basis.get_kth_xor_subset(1) << " "
         << basis.get_kth_xor_subset(2) << " "
         << basis.get_kth_xor_subset(3) << " "
         << basis.get_kth_xor_subset(4) << "\n";                         // 0 3 5 6
    cout << "Total subset XOR sum: "
         << total_xor_sum_of_subsets(arr, 1000000007LL) << "\n";         // 28

    // Linear system over F2: x0 ^ x1 = 1, x1 ^ x2 = 1 (m = 3)
    vector<bitset<MAX_VARS>> eq(2);
    eq[0][0] = 1; eq[0][1] = 1; eq[0][3] = 1;
    eq[1][1] = 1; eq[1][2] = 1; eq[1][3] = 1;
    bitset<MAX_VARS> sol;
    int free_vars = gauss_f2(2, 3, eq, sol);
    cout << "Gauss free vars: " << free_vars
         << ", lex-max sol: " << sol[0] << sol[1] << sol[2] << "\n";    // 1, 101
    return 0;
}
