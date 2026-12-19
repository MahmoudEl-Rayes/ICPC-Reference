// ============================================================================
// XOR Basis Rank Query (Count Distinct Span XORs <= X or in [L, R])
// ============================================================================
// When to use:
//   - Given an array, answer many queries: "how many distinct subset XOR sums
//     are <= X?" or "how many distinct subset XOR sums lie in [L, R]?"
//   - Finding the 1-based rank of a value X among all 2^rank distinct XOR sums
//     (if X is in the span, `get_rank(X)` is its exact 1-based position).
//
// Complexities (D = max_bits <= 62, R = rank <= D):
//   - insert:         O(D)
//   - build_rref:     O(D^2)
//   - get_rank:       O(R)
//   - get_rank_range: O(R)
//   - Space:          O(D)
//
// Indexing & Traps:
//   - `max_bits` is clamped to [0, 62] so `1LL << max_bits` never overflows.
//   - Inserted values must be in [0, (1ULL << max_bits) - 1].
//   - ALWAYS call `build_rref()` after inserting and before `get_rank()`.
//   - `get_rank(X)` includes the empty subset (XOR = 0), so `get_rank(0) == 1`
//     even on an empty basis, and `get_rank(X) == 0` for `X < 0`.
//   - Call `clear()` between testcases.
// ============================================================================

const int DEFAULT_BITS = 60; // UPDATE: 30 for <= 10^9, 60 for <= 10^18 (max 62)

// Problem: Count distinct subset XOR sums <= X or inside [L, R] over an F2
//          XOR basis in O(rank) per query after O(D^2) RREF preprocessing.
// Idea: Convert the basis to RREF sorted by pivot bit. Walk pivots top-down,
//       first checking free bits strictly above the current pivot where `X`
//       and `current_val` already diverge (deciding the entire subtree at once),
//       then branching on the independent pivot bit.
// Traps: Must call `build_rref()` before queries. Handles empty basis, X < 0,
//        X = 0, X >= 2^max_bits, X not in span, and L > R / L = 0 safely.
// Complexity: insert O(D), build_rref O(D^2), get_rank O(rank), Space O(D).
struct XORBasis {
    vector<ll> basis;
    vector<ll> rref_basis;
    int max_bits;

    XORBasis(int bits = DEFAULT_BITS) {
        max_bits = max(0, min(bits, 62));
        clear();
    }

    void clear() {
        basis.assign(max_bits, 0);
        rref_basis.clear();
    }

    void insert(ll x) {
        for (int i = max_bits - 1; i >= 0; i--) {
            if ((x >> i) & 1) {
                if (!basis[i]) {
                    basis[i] = x;
                    return;
                }
                x ^= basis[i];
            }
        }
    }

    // Builds ascending RREF pivot list; must be called before get_rank queries
    void build_rref() {
        rref_basis.clear();
        vector<ll> temp = basis;

        for (int i = max_bits - 1; i >= 0; i--) {
            if (!temp[i]) continue;
            for (int j = i - 1; j >= 0; j--) {
                if (temp[j] && ((temp[i] >> j) & 1)) {
                    temp[i] ^= temp[j];
                }
            }
            rref_basis.push_back(temp[i]);
        }
        reverse(rref_basis.begin(), rref_basis.end());
    }

    // Returns count of distinct XOR sums in the span that are <= X
    ll get_rank(ll X) const {
        if (X < 0) return 0;
        int sz = (int)rref_basis.size();
        if (X >= (1LL << max_bits)) return 1LL << sz;

        ll cnt = 0;
        ll current_val = 0;

        for (int i = sz - 1; i >= 0; i--) {
            int b = 63 - __builtin_clzll(rref_basis[i]);
            // Check free bits strictly above pivot `b` (no pivot <= i can alter them)
            ll diff = (X ^ current_val) >> (b + 1);
            if (diff != 0) {
                int top = 63 - __builtin_clzll(diff) + b + 1;
                return ((X >> top) & 1) ? (cnt + (1LL << (i + 1))) : cnt;
            }
            // In RREF, bit `b` of current_val is guaranteed to be 0
            if ((X >> b) & 1) {
                cnt += (1LL << i);
                current_val ^= rref_basis[i];
            }
        }

        if (current_val <= X) cnt++;
        return cnt;
    }

    // Returns count of distinct XOR sums in the span within [L, R]
    ll get_rank_range(ll L, ll R) const {
        if (L > R || R < 0) return 0;
        if (L <= 0) return get_rank(R);
        return get_rank(R) - get_rank(L - 1);
    }
};

int main() {
    XORBasis xb(30);
    vector<ll> arr = {6, 1}; // Distinct span: {0, 1, 6, 7}
    for (ll x : arr) xb.insert(x);
    xb.build_rref();

    cout << "Rank(0): " << xb.get_rank(0) << "\n";                 // 1 ({0})
    cout << "Rank(5): " << xb.get_rank(5) << "\n";                 // 2 ({0, 1})
    cout << "Rank(6): " << xb.get_rank(6) << "\n";                 // 3 ({0, 1, 6})
    cout << "Range [1, 6]: " << xb.get_rank_range(1, 6) << "\n";   // 2 ({1, 6})
    cout << "Range [0, 7]: " << xb.get_rank_range(0, 7) << "\n";   // 4
    return 0;
}
