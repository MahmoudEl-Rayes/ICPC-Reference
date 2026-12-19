// Prefix Maximum Fenwick Tree (BIT_Max)
// Maintains prefix maximum over [1, p] under monotonic (non-decreasing) point updates.
// Use for LIS / Weighted LIS, 2D dominance / box stacking, and O(N log N) sweep-line DP.
//
// Indexing & Bounds:
// - Strictly 1-based: indices in [1, n], prefix query [1, p] inclusive.
// - Values are long long; default identity INF = -2e18 (supports negative values > -2e18).
//
// Complexity:
// - Init: O(N), Point chmax update: O(log N), Prefix max query: O(log N).
// - Space: O(N).
//
// Usage:
//   BIT_Max bit(n);               // 1-based indices [1, n], initialized to -2e18
//   bit.update(5, 50);            // a[5] = max(a[5], 50)
//   long long mx = bit.query(10); // Max over [1, 10]
//
// Traps & Tips:
// - Prefix queries [1, p] ONLY: max is not invertible, so arbitrary [l, r] is impossible.
// - Non-decreasing updates ONLY: cannot decrease or delete a value without rebuilding.
// - Calling update(0, x) causes an infinite loop (0 & -0 == 0); shift 0-based indices by +1.
// - query(0) safely returns INF (-2e18). Coordinate-compress large domains into [1, K].
// - For Prefix MIN: change INF to 2e18 and replace max() with min() in update() and query().
// - For Suffix Max [p, n]: map index p -> (n + 1 - p) in both update() and query().
#include <vector>
#include <algorithm>
using namespace std;

struct BIT_Max {
    int n;
    vector<long long> fen;
    long long INF;

    BIT_Max(int _n) {
        n = _n;
        INF = -2e18; // Very small number representing -infinity
        fen.assign(n + 1, INF);
    }

    // Updates index p (1-based) with value x: fen[p] = max(fen[p], x)
    void update(int p, long long x) {
        for (; p <= n; p += p & -p)
            fen[p] = max(fen[p], x);
    }

    // Returns the maximum value in the prefix range [1, p] (1-based)
    long long query(int p) {
        long long res = INF;
        for (; p >= 1; p -= p & -p)
            res = max(res, fen[p]);
        return res;
    }
};