// 1D Sparse Table (Static Range Queries)
// 0-based indexing, inclusive queries [l, r] (0 <= l <= r < n).
// Cache-friendly level-first layout st[k][i] covering [i, i + 2^k - 1].
// O(1) query() for idempotent ops (min, max, gcd, &, |).
// O(log N) query_log() for any associative op (sum, xor, prod, matrices).
// For O(1) non-idempotent static queries, use Disjoint_Sparse_Table.cpp.

// Problem: Static range aggregate queries over an immutable 1D array.
// Idea: Precompute st[k][i] = merge of a[i .. i + 2^k - 1] for 0 <= k <= floor(log2(n)).
//       Level-first storage st[k][i] keeps inner build loops sequential in memory.
//       Idempotent query [l, r] overlaps two blocks of size 2^k where k = __lg(r - l + 1).
//       Non-idempotent query_log decomposes [l, r] into disjoint power-of-2 blocks left-to-right.
// Traps:
//   - Static array only (no updates).
//   - query(l, r) requires idempotence (merge(x, x) == x); use query_log for sum/xor/prod.
//   - __lg(0) is UB; build() guards n == 0, and queries require 0 <= l <= r < n.
// Complexity: Build O(N log N), query O(1), query_log O(log N), Space O(N log N).
struct SparseTable {
    static constexpr ll ID = 4e18; // UPDATE: 4e18 min, -4e18 max, 0 gcd/sum/xor/|, ~0LL &

    int n;
    vector<vector<ll>> st;

    static ll merge(ll a, ll b) {
        return min(a, b); // UPDATE: change to max, gcd, &, |, +, ^, etc.
    }

    SparseTable() : n(0) {}
    SparseTable(const vector<ll>& a) { build(a); }

    void build(const vector<ll>& a) {
        n = (int)a.size();
        if (n == 0) { st.clear(); return; }
        int lg = __lg(n);
        st.assign(lg + 1, {});
        st[0] = a;
        for (int k = 1; k <= lg; ++k) {
            int half = 1 << (k - 1), len = 1 << k;
            st[k].resize(n - len + 1);
            for (int i = 0; i + len <= n; ++i)
                st[k][i] = merge(st[k - 1][i], st[k - 1][i + half]);
        }
    }

    // O(1) query for idempotent ops (min, max, gcd, &, |), inclusive [l, r]
    ll query(int l, int r) const {
        int k = __lg(r - l + 1);
        return merge(st[k][l], st[k][r - (1 << k) + 1]);
    }

    // O(log N) disjoint-block query for any associative op, inclusive [l, r]
    ll query_log(int l, int r) const {
        ll ans = ID;
        for (int k = __lg(r - l + 1); k >= 0; --k)
            if (l + (1 << k) - 1 <= r) ans = merge(ans, st[k][l]), l += 1 << k;
        return ans;
    }
};
