// Iterative 2D Segment Tree (Bottom-Up)
// 0-based indexing: rows [0..n-1], cols [0..m-1], inclusive queries [r1..r2] x [c1..c2].
// Memory: (2*n) x (2*m) of ll (~32 MB at 1000x1000, ~128 MB at 2000x2000).
// For larger sparse grids (e.g., 1e5 x 1e5), use 2D Fenwick (reversible) or QuadTree.

// Problem: Point updates and 2D submatrix range queries on an N x M grid.
// Idea: 2D bottom-up segment tree of size (2*n) x (2*m). Row leaves live at [n..2n-1]
//       and col leaves at [m..2m-1]. build() fills leaf rows bottom-up, then merges
//       internal rows [n-1..1] across all column nodes. update() updates leaf row x = r+n
//       along its column ancestors, then pulls ancestor rows i = x>>1..1 at each affected
//       column node j. query() decomposes [r1..r2] in X and [c1..c2] in Y via half-open
//       bottom-up loops [l, r+1).
// Traps:
//   - Requires associative AND commutative merge (sum, min, max, gcd, xor, &, |) because
//     bottom-up non-power-of-2 trees reorder children across internal nodes.
//   - Point updates only (no 2D range lazy propagation).
//   - Valid inputs: 0 <= r1 <= r2 < n, 0 <= c1 <= c2 < m.
// Complexity: Build O(N * M), Point Update O(log N * log M), Query O(log N * log M),
//             Space O(N * M).
struct SegTree2D {
    static constexpr ll ID = 0; // UPDATE: 0 for sum/xor/gcd/|, 4e18 for min, -4e18 for max, ~0LL for &

    int n, m;
    vector<vector<ll>> seg;

    static ll merge(ll a, ll b) {
        return a + b; // UPDATE: change to min(a, b), max(a, b), gcd(a, b), a ^ b, etc.
    }

    SegTree2D() : n(0), m(0) {}
    SegTree2D(int n, int m) : n(n), m(m), seg(2 * n, vector<ll>(2 * m, ID)) {}
    SegTree2D(const vector<vector<ll>>& grid) { build(grid); }

    // O(N * M) build from 0-based grid[0..n-1][0..m-1]
    void build(const vector<vector<ll>>& grid) {
        n = (int)grid.size();
        m = (n > 0 ? (int)grid[0].size() : 0);
        seg.assign(2 * n, vector<ll>(2 * m, ID));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < m; ++j) seg[i + n][j + m] = grid[i][j];
            for (int j = m - 1; j >= 1; --j)
                seg[i + n][j] = merge(seg[i + n][j << 1], seg[i + n][j << 1 | 1]);
        }
        for (int i = n - 1; i >= 1; --i)
            for (int j = 1; j < 2 * m; ++j)
                seg[i][j] = merge(seg[i << 1][j], seg[i << 1 | 1][j]);
    }

    // O(log N * log M) point set: grid[r][c] = val (0-based)
    void update(int r, int c, ll val) {
        int x = r + n, y = c + m;
        seg[x][y] = val;
        for (int j = y >> 1; j >= 1; j >>= 1)
            seg[x][j] = merge(seg[x][j << 1], seg[x][j << 1 | 1]);
        for (int i = x >> 1; i >= 1; i >>= 1)
            for (int j = y; j >= 1; j >>= 1)
                seg[i][j] = merge(seg[i << 1][j], seg[i << 1 | 1][j]);
    }

    ll query_y(int x, int c1, int c2) const {
        ll res = ID;
        for (c1 += m, c2 += m + 1; c1 < c2; c1 >>= 1, c2 >>= 1) {
            if (c1 & 1) res = merge(res, seg[x][c1++]);
            if (c2 & 1) res = merge(res, seg[x][--c2]);
        }
        return res;
    }

    // O(log N * log M) query over inclusive [r1..r2] x [c1..c2] (0-based)
    ll query(int r1, int c1, int r2, int c2) const {
        ll res = ID;
        for (r1 += n, r2 += n + 1; r1 < r2; r1 >>= 1, r2 >>= 1) {
            if (r1 & 1) res = merge(res, query_y(r1++, c1, c2));
            if (r2 & 1) res = merge(res, query_y(--r2, c1, c2));
        }
        return res;
    }
};
