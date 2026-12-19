// 2D Fenwick Tree with Range Updates and Range Queries (2D RURQ BIT)
// Adds val to any sub-rectangle [x1..x2] x [y1..y2] and queries sub-rectangle sums via 4 internal BITs.
// Use when both 2D rectangle updates and 2D rectangle sum queries are needed on a dense grid.
//
// Indexing & Bounds:
// - Strictly 1-based: 1 <= x1 <= x2 <= n, 1 <= y1 <= y2 <= m, inclusive rectangles.
// - Values are long long (supports negative updates).
//
// Complexity:
// - Init: O(N * M), Range Update: O(log N * log M), Range Query: O(log N * log M).
// - Space: O(4 * N * M) (~32 bytes/cell; fits ~2000 x 2000 in 256 MB).
//
// Usage:
//   Fenwick2D ft(n, m);
//   ft.range_update(x1, y1, x2, y2, val);      // Add val to [x1..x2] x [y1..y2]
//   long long s = ft.range_query(x1, y1, x2, y2); // Sum of [x1..x2] x [y1..y2]
//
// Traps & Tips:
// - 1-based ONLY: x1 <= 0 or y1 <= 0 causes an infinite loop in add_internal().
// - Requires x1 <= x2 and y1 <= y2 (does NOT auto-swap or return 0 on inverted bounds).
// - Watch overflow: tree4 stores val * x * y, and query computes sum1 * (x + 1) * (y + 1);
//   ensure |total_val| * N * M < 9e18 (use __int128 if values are ~1e12 on a 1000 x 1000 grid).
// - Only supports range ADD + range SUM (not range assign or min/max).
#include <vector>

using namespace std;

struct Fenwick2D {
    int n, m;
    // 4 trees required to do math magic for range updates/queries
    vector<vector<long long>> tree1, tree2, tree3, tree4;

    Fenwick2D(int n, int m) : n(n), m(m) {
        tree1.assign(n + 1, vector<long long>(m + 1, 0));
        tree2.assign(n + 1, vector<long long>(m + 1, 0));
        tree3.assign(n + 1, vector<long long>(m + 1, 0));
        tree4.assign(n + 1, vector<long long>(m + 1, 0));
    }

    // Point update on the internal trees
    void add_internal(int x, int y, long long val) {
        for (int i = x; i <= n; i += i & -i) {
            for (int j = y; j <= m; j += j & -j) {
                tree1[i][j] += val;
                tree2[i][j] += val * x;
                tree3[i][j] += val * y;
                tree4[i][j] += val * x * y;
            }
        }
    }

    // Range Update: add val to all cells in [x1..x2] x [y1..y2] (1-based inclusive)
    void range_update(int x1, int y1, int x2, int y2, long long val) {
        // Apply 2D difference array logic
        add_internal(x1, y1, val);
        add_internal(x1, y2 + 1, -val);
        add_internal(x2 + 1, y1, -val);
        add_internal(x2 + 1, y2 + 1, val);
    }

    // Query prefix sum from (1,1) to (x,y)
    long long query_internal(int x, int y) {
        long long sum1 = 0, sum2 = 0, sum3 = 0, sum4 = 0;
        for (int i = x; i > 0; i -= i & -i) {
            for (int j = y; j > 0; j -= j & -j) {
                sum1 += tree1[i][j];
                sum2 += tree2[i][j];
                sum3 += tree3[i][j];
                sum4 += tree4[i][j];
            }
        }
        return sum1 * (x + 1) * (y + 1) - sum2 * (y + 1) - sum3 * (x + 1) + sum4;
    }

    // Range Query: sum of cells in [x1..x2] x [y1..y2] (1-based inclusive)
    long long range_query(int x1, int y1, int x2, int y2) {
        // Standard 2D prefix sum inclusion-exclusion
        return query_internal(x2, y2)
               - query_internal(x1 - 1, y2)
               - query_internal(x2, y1 - 1)
               + query_internal(x1 - 1, y1 - 1);
    }
};