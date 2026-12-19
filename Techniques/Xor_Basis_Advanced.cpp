// ============================================================================
// Advanced XOR Basis: Matroid, Dual Space, Cosets, Index Reconstruction & Count
// ============================================================================
// When to use:
//   - Maximum-weight linearly independent subset (F2 Matroid greedy).
//   - Orthogonal complement / dual space V_perp (coding theory, constraints).
//   - Canonical coset representative (equivalence of `a` and `b` modulo Span(V)).
//   - Uniform random sampling from the 2^rank elements in Span(V).
//   - Reconstructing the exact input array indices that XOR to a target `x`.
//   - Counting distinct XOR sums in the span strictly < x or <= x in O(LOG_D).
//
// Complexities (D = LOG_D <= 62, N = input items):
//   - max_weight_independent_set:           O(N log N + N * D)
//   - get_orthogonal_complement:            O(D^2)
//   - get_canonical_coset_rep:              O(D^2) (O(D) once RREF-normalized)
//   - get_random_element:                   O(D)
//   - insert_with_index:                    O(D^2 log D)
//   - reconstruct_indices:                  O(D^2 log D)
//   - count_strictly_less_than / <=:        O(D)
//
// Indexing & Traps:
//   - Values must be non-negative and fit in [0, (1ULL << LOG_D) - 1].
//   - `LOG_D` must satisfy 1 <= LOG_D <= 62 so `1LL << LOG_D` never overflows.
//   - `max_weight_independent_set` skips non-positive weights (remove that
//     guard if a full-rank basis is required even with negative weights).
//   - `reconstruct_indices(x)` returns `{}` for x = 0 and `{-1}` if impossible.
//   - Call `clear()` between testcases on both structs.
// ============================================================================

const int LOG_D = 60; // UPDATE: 30 for <= 10^9, 60 for <= 10^18 (max 62)

// Problem: Extend a standard F2 XOR basis with matroid optimization, dual
//          space V_perp, canonical coset representatives, and uniform sampling.
// Idea: RREF separates pivot bits from free bits, enabling O(D^2) orthogonal
//       complement construction and unique canonical coset reduction; linear
//       independence over F2 forms a matroid so descending-weight greedy is
//       globally optimal.
// Traps: `get_orthogonal_complement()` and `get_canonical_coset_rep()` normalize
//        a basis to RREF. Masks must lie in [0, 2^LOG_D - 1].
// Complexity: O(D) insert/sample, O(D^2) RREF/dual/coset, O(N log N + N * D)
//             for matroid greedy; Space O(D).
struct XorBasisAdvanced {
    array<ll, LOG_D> basis{};
    int cur_size = 0;

    XorBasisAdvanced() { clear(); }

    void clear() {
        basis.fill(0);
        cur_size = 0;
    }

    bool insert(ll mask) {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!((mask >> i) & 1)) continue;
            if (!basis[i]) {
                basis[i] = mask;
                cur_size++;
                return true;
            }
            mask ^= basis[i];
        }
        return false;
    }

    bool can(ll mask) const {
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!((mask >> i) & 1)) continue;
            if (!basis[i]) return false;
            mask ^= basis[i];
        }
        return mask == 0;
    }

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

    // 1. Maximum weight linearly independent subset (items = {weight, mask})
    static pair<ll, vector<ll>> max_weight_independent_set(vector<pair<ll, ll>> items) {
        sort(items.rbegin(), items.rend());

        XorBasisAdvanced greedy_basis;
        ll total_weight = 0;
        vector<ll> chosen;

        for (int idx = 0; idx < (int)items.size(); idx++) {
            ll weight = items[idx].first;
            ll mask = items[idx].second;
            if (weight <= 0) break; // Non-positive weights never help an independent set
            if (!greedy_basis.insert(mask)) continue;
            total_weight += weight;
            chosen.push_back(mask);
        }
        return {total_weight, chosen};
    }

    // 2. Orthogonal complement / dual space V_perp:
    //    { y in [0, 2^LOG_D - 1] : popcount(x & y) % 2 == 0 for all x in V }.
    //    Rank-Nullity: rank(V) + rank(V_perp) = LOG_D.
    XorBasisAdvanced get_orthogonal_complement() {
        normalize();

        vector<int> pivot_cols;
        vector<int> free_cols;
        bool is_pivot[LOG_D] = {};

        for (int i = 0; i < LOG_D; i++) {
            if (basis[i]) {
                is_pivot[i] = true;
                pivot_cols.push_back(i);
            }
        }
        for (int j = 0; j < LOG_D; j++) {
            if (!is_pivot[j]) free_cols.push_back(j);
        }

        XorBasisAdvanced dual_basis;
        for (int j : free_cols) {
            ll dual_vec = 1LL << j;
            for (int i : pivot_cols) {
                if ((basis[i] >> j) & 1) {
                    dual_vec |= (1LL << i);
                }
            }
            dual_basis.insert(dual_vec);
        }
        return dual_basis;
    }

    // 3. Canonical coset representative of x + Span(V).
    //    `a` can reach `b` via basis XORs iff rep(a) == rep(b).
    ll get_canonical_coset_rep(ll x) {
        normalize();
        for (int i = LOG_D - 1; i >= 0; --i) {
            if (!basis[i]) continue;
            if ((x >> i) & 1) {
                x ^= basis[i];
            }
        }
        return x;
    }

    // 4. Uniformly sample a random element from the 2^cur_size elements in Span(V)
    ll get_random_element(mt19937_64 &rng) const {
        ll res = 0;
        for (int i = 0; i < LOG_D; i++) {
            if (basis[i] && (rng() & 1ULL)) {
                res ^= basis[i];
            }
        }
        return res;
    }
};

// Problem: Track original input indices forming each basis vector to reconstruct
//          an exact subset XORing to target `x`, and count distinct XOR sums < x
//          or <= x in the span without requiring RREF normalization.
// Idea: Store sorted list `who[b]` of input indices XORing to `basis[b]`,
//       canceling even-parity duplicates on XOR. For `< x` counting, walk MSB
//       to LSB tracking prefix match `m` and halving remaining subtree size `cnt`
//       at each active pivot.
// Traps: Valid masks lie in [0, (1ULL << LOG_D) - 1]. `reconstruct_indices(0)`
//        returns `{}`; impossible targets return `{-1}`. Guard `x <= 0` and
//        `x >= 2^LOG_D` in counting queries to avoid overflow on `x + 1`.
// Complexity: insert/reconstruct O(D^2 log D), count O(D), Space O(D^2).
struct XorBasisExtensions {
    ll basis[LOG_D]{};
    vector<int> who[LOG_D]; // who[b] stores input array indices XORing to basis[b]
    int comp_sz = 0;

    XorBasisExtensions() { clear(); }

    void clear() {
        for (int b = 0; b < LOG_D; b++) {
            basis[b] = 0;
            who[b].clear();
        }
        comp_sz = 0;
    }

    // Inserts `msk` coming from input index `idx`
    void insert_with_index(ll msk, int idx) {
        vector<int> cur = {idx};
        for (int b = LOG_D - 1; b >= 0; --b) {
            if (!((msk >> b) & 1)) continue;
            if (!basis[b]) {
                basis[b] = msk;
                who[b] = cur;
                ++comp_sz;
                return;
            }
            msk ^= basis[b];

            // Merge index lists and cancel elements appearing an even number of times
            vector<int> merged;
            merged.reserve(cur.size() + who[b].size());
            merged.insert(merged.end(), cur.begin(), cur.end());
            merged.insert(merged.end(), who[b].begin(), who[b].end());
            sort(merged.begin(), merged.end());

            cur.clear();
            for (int i = 0, j; i < (int)merged.size(); i = j) {
                j = i + 1;
                while (j < (int)merged.size() && merged[j] == merged[i]) ++j;
                if (((j - i) & 1) == 1) {
                    cur.push_back(merged[i]);
                }
            }
        }
    }

    // Returns sorted input indices XORing to `x`, `{}` if x == 0, or `{-1}` if impossible
    vector<int> reconstruct_indices(ll x) const {
        vector<int> answer;
        for (int b = LOG_D - 1; b >= 0; --b) {
            if (!((x >> b) & 1)) continue;
            if (!basis[b]) return {-1};
            answer.insert(answer.end(), who[b].begin(), who[b].end());
            x ^= basis[b];
        }
        if (x != 0) return {-1};
        if (answer.empty()) return answer;

        sort(answer.begin(), answer.end());
        vector<int> result;
        for (int i = 0, j; i < (int)answer.size(); i = j) {
            j = i + 1;
            while (j < (int)answer.size() && answer[j] == answer[i]) ++j;
            if (((j - i) & 1) == 1) {
                result.push_back(answer[i]);
            }
        }
        return result;
    }

    // Counts how many distinct XOR sums in the span are strictly < x
    ll count_strictly_less_than(ll x) const {
        if (x <= 0) return 0;
        if (x >= (1LL << LOG_D)) return 1LL << comp_sz;
        ll ret = 0;
        ll cnt = 1LL << comp_sz;
        ll m = 0;

        for (int i = LOG_D - 1; i >= 0; --i) {
            if (basis[i]) {
                ll half = cnt >> 1;
                if ((x >> i) & 1) {
                    ret += half;
                    if (!((m >> i) & 1)) m ^= basis[i];
                } else {
                    if ((m >> i) & 1) m ^= basis[i];
                }
                cnt = half;
            } else {
                // No basis vector controls bit i; check if prefix diverges from x
                if (((x ^ m) >> i) & 1) {
                    return ((x >> i) & 1) ? (ret + cnt) : ret;
                }
            }
        }
        return ret;
    }

    // Counts how many distinct XOR sums in the span are <= x
    ll count_less_than_or_equal(ll x) const {
        if (x < 0) return 0;
        if (x >= (1LL << LOG_D) - 1) return 1LL << comp_sz;
        return count_strictly_less_than(x + 1);
    }
};

int main() {
    // 1. Matroid greedy: max weight linearly independent subset
    vector<pair<ll, ll>> items = {{10, 3}, {20, 5}, {15, 6}};
    pair<ll, vector<ll>> best = XorBasisAdvanced::max_weight_independent_set(items);
    cout << "Max weight independent set: " << best.first << "\n"; // 35 (5 and 6)

    // 2. Cosets & orthogonal complement
    XorBasisAdvanced adv;
    adv.insert(3);
    adv.insert(5);
    cout << "Coset rep(7) == rep(1): "
         << (adv.get_canonical_coset_rep(7) == adv.get_canonical_coset_rep(1)) << "\n"; // 1
    XorBasisAdvanced dual = adv.get_orthogonal_complement();
    cout << "Rank(V) + Rank(V_perp): " << adv.cur_size + dual.cur_size << "\n"; // LOG_D

    // 3. Index reconstruction & range counting
    XorBasisExtensions ext;
    vector<ll> arr = {3, 5, 6}; // Span: {0, 3, 5, 6}; Indices: 0->3, 1->5, 2->6
    for (int i = 0; i < (int)arr.size(); i++) {
        ext.insert_with_index(arr[i], i);
    }
    vector<int> indices = ext.reconstruct_indices(6);
    cout << "Indices forming 6:";
    for (int idx : indices) cout << " " << idx; // 0 1
    cout << "\n";
    cout << "Distinct XOR sums < 5: " << ext.count_strictly_less_than(5) << "\n"; // 2
    cout << "Distinct XOR sums <= 5: " << ext.count_less_than_or_equal(5) << "\n"; // 3
    return 0;
}
