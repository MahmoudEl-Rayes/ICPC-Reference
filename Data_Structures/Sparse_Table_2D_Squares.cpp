// 2D Square Sparse Table (Static O(1) k x k Square Submatrix Queries)
// 0-based indexing: query(r, c, k) covers square [r..r+k-1] x [c..c+k-1].
// Supported ops: idempotent ops only (min, max, gcd, &, |).
//
// SQUARE 2D SPARSE TABLE vs FULL 4D RECTANGULAR 2D SPARSE TABLE:
//   - Use THIS (Square 2D Sparse Table) when queries are k x k squares (e.g., largest
//     valid square via binary search + O(1) check, sliding k x k window max/min).
//     Build & Space: O(N * M * log(min(N, M))) -> ONLY ONE log factor!
//     Fits 1000 x 1000 easily (~67 MB with ll, ~33 MB with int).
//   - Use Full 4D Rectangular 2D Sparse Table (Sparsetable 2D.cpp) when queries are
//     arbitrary H x W rectangles (H != W) and N, M <= 500.
//     Build & Space: O(N * M * log N * log M) -> TWO log factors (~250+ MB at 500x500).

// Problem: Static O(1) idempotent range queries (min/max/gcd/&/|) over any k x k
//          square submatrix [r..r+k-1] x [c..c+k-1] of an N x M grid.
// Idea: 3D table st[p][r][c] stores the aggregate of the 2^p x 2^p square with top-left
//       (r, c) for 0 <= p <= floor(log2(min(N, M))). Each level merges 4 quadrants of
//       size 2^(p-1). A k x k query overlaps 4 corners of size 2^p where p = __lg(k)
//       and d = k - (1 << p): (r, c), (r+d, c), (r, c+d), (r+d, c+d).
// Traps:
//   - Requires idempotence (merge(x, x) == x) because the 4 sub-squares overlap.
//   - Valid queries: 1 <= k <= min(n - r, m - c), 0 <= r < n, 0 <= c < m.
//   - Change ll to int if memory is tight (~33 MB vs ~67 MB at 1000 x 1000).
// Complexity: Build O(N * M * log(min(N, M))), Query O(1),
//             Space O(N * M * log(min(N, M))).
struct SparseTable2DSquare {
    int n, m;
    vector<vector<vector<ll>>> st; // UPDATE: change ll to int if memory is tight

    static ll merge(ll a, ll b) {
        return max(a, b); // UPDATE: change to min, gcd, &, | as needed
    }

    SparseTable2DSquare() : n(0), m(0) {}
    SparseTable2DSquare(const vector<vector<ll>>& grid) { build(grid); }

    void build(const vector<vector<ll>>& grid) {
        n = (int)grid.size();
        m = (n > 0 ? (int)grid[0].size() : 0);
        int mn = min(n, m);
        if (mn == 0) { st.clear(); return; }
        int lg = __lg(mn);
        st.assign(lg + 1, {});
        st[0] = grid;
        for (int p = 1; p <= lg; ++p) {
            int half = 1 << (p - 1), len = 1 << p;
            int rn = n - len + 1, cm = m - len + 1;
            st[p].assign(rn, vector<ll>(cm));
            for (int r = 0; r < rn; ++r) {
                for (int c = 0; c < cm; ++c) {
                    ll a = merge(st[p - 1][r][c], st[p - 1][r + half][c]);
                    ll b = merge(st[p - 1][r][c + half], st[p - 1][r + half][c + half]);
                    st[p][r][c] = merge(a, b);
                }
            }
        }
    }

    // O(1) query on k x k square [r..r+k-1] x [c..c+k-1] (0-based, k >= 1)
    ll query(int r, int c, int k) const {
        int p = __lg(k), d = k - (1 << p);
        ll a = merge(st[p][r][c], st[p][r + d][c]);
        ll b = merge(st[p][r][c + d], st[p][r + d][c + d]);
        return merge(a, b);
    }
};
