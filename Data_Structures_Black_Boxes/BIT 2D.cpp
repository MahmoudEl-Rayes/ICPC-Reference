// 2D Fenwick Tree / Binary Indexed Tree (Point Add, Rectangle Sum)
// Maintains dynamic 2D grid sums, rectangle point counts, and 2D dominance queries.
// Also supports 2D Range Add + Point Query via 4 difference-array point updates and pre(r, c).
//
// Indexing & Bounds:
// - Strictly 1-based: x in [1, n], y in [1, m], inclusive rectangle [x1..x2] x [y1..y2].
// - Values are long long (supports negative updates).
//
// Complexity:
// - Init: O(N * M), Point add: O(log N * log M), Rectangle query: O(log N * log M).
// - Space: O(N * M) (practical up to N * M ~ 1e7, e.g., 3000 x 3000).
//
// Usage:
//   BIT_2D grid(n, m);
//   grid.add(2, 3, 10);
//   long long s = grid.query(1, 1, 4, 4); // Sum in [1..4] x [1..4]
//   // 2D Range Add + Point Query trick: add(x1,y1,+v), add(x1,y2+1,-v), add(x2+1,y1,-v), add(x2+1,y2+1,+v); val = pre(r,c).
//
// Traps & Tips:
// - Passing x <= 0 or y <= 0 into add() triggers assert(x > 0 && y > 0) (prevents 0-index infinite loop).
// - query() auto-swaps if x1 > x2 or y1 > y2, so an "empty" inverted rectangle does NOT return 0!
//   If empty queries can occur, check `if (x1 > x2 || y1 > y2) return 0;` before calling query().
// - Only for invertible operations (+, ^); for 2D min/max use 2D Sparse Table or 2D SegTree.
// - Huge coordinates (10^9): compress first or use BIT of Dynamic SegTrees / Offline CDQ.
#include <iostream>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;

struct BIT_2D {
    int n, m;
    vector<vector<long long>> fen;

    BIT_2D(int _n, int _m) : n(_n), m(_m), fen(_n + 1, vector<long long>(_m + 1, 0)) {}

    // 1-based indexing
    void add(int x, int y, long long val) {
        assert(x > 0 && y > 0); // Protection against 0-index infinite loops
        for (int i = x; i <= n; i += i & -i)
            for (int j = y; j <= m; j += j & -j)
                fen[i][j] += val;
    }

    long long pre(int x, int y) {
        long long s = 0;
        for (int i = x; i >= 1; i -= i & -i)
            for (int j = y; j >= 1; j -= j & -j)
                s += fen[i][j];
        return s;
    }

    // Works correctly even if coordinates are passed out of order
    long long query(int x1, int y1, int x2, int y2) {
        if (x1 > x2) swap(x1, x2);
        if (y1 > y2) swap(y1, y2);
        return pre(x2, y2)
               - pre(x1 - 1, y2)
               - pre(x2, y1 - 1)
               + pre(x1 - 1, y1 - 1);
    }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // =========================================================================
    // 1. 2D RANGE SUM WITH POINT UPDATE (5x5 Grid)
    // =========================================================================
    BIT_2D grid(5, 5);

    grid.add(2, 3, 10); // Add 10 at cell (2, 3)
    grid.add(4, 4, 20); // Add 20 at cell (4, 4)
    grid.add(3, 2, 5);  // Add 5 at cell (3, 2)

    // Standard query [2..4] x [2..4] -> contains all three updates
    cout << "Rectangle [2..4] x [2..4]: " << grid.query(2, 2, 4, 4) << "\n"; // Expected: 35

    // Reversed coordinate query [4..2] x [4..2] -> auto-swapped to [2..4] x [2..4]
    cout << "Reversed [4..2] x [4..2]:  " << grid.query(4, 4, 2, 2) << "\n"; // Expected: 35

    // =========================================================================
    // 2. COUNTING POINTS IN A RECTANGLE
    // =========================================================================
    BIT_2D plane(100, 100);

    plane.add(10, 10, 1); // Insert point at (10, 10)
    plane.add(20, 50, 1); // Insert point at (20, 50)
    plane.add(80, 80, 1); // Insert point at (80, 80)

    // Count points inside window [1..50] x [1..60] -> contains (10,10) and (20,50)
    cout << "Points in [1..50] x [1..60]: " << plane.query(1, 1, 50, 60) << "\n"; // Expected: 2

    return 0;
}