// Fenwick Tree / Binary Indexed Tree (Point Add, Range Sum)
// Maintains dynamic prefix/range sums (also ideal for inversions and frequency tables).
// Prefer over Segment Tree for point-add / range-sum due to tiny code and ~3x lower constant.
//
// Indexing & Bounds:
// - External interface is 0-based: indices in [0, n - 1], inclusive range query [l, r].
// - Internally shifted by +1 to [1, n]; values use long long (supports negatives).
//
// Complexity:
// - Init: O(N), Point add: O(log N), Prefix/Range query: O(log N).
// - Space: O(N).
//
// Usage:
//   FenwickTree ft(n);        // Indices [0, n - 1], initialized to 0
//   ft.add(0, 5);             // a[0] += 5
//   ft.add(2, 10);            // a[2] += 10
//   long long s = ft.query(0, 2); // Sum of [0, 2] inclusive -> 15
//
// Traps & Tips:
// - Passing i < 0 into add(i, val) causes an infinite loop when i == -1 (0-bit in 1-based).
// - query(l, r) safely returns 0 when l > r and handles l == 0 via pre(-1) == 0.
// - Multi-testcase: construct a fresh FenwickTree(n) per test case.
// - Only works for invertible operations (+, ^); for min/max use BIT_Max (prefix only) or SegTree.
struct FenwickTree {
    vector<long long> BIT;
    int n;
    // Allocates size + 1 to comfortably fit 1-based internal indices
    FenwickTree(int size) : n(size), BIT(size + 1, 0) {}
    // 0-indexed point update
    void add(int i, long long val) {
        for (++i; i <= n; i += i & -i)
            BIT[i] += val;
    }
    // 0-indexed prefix sum query [0, i]
    long long pre(int i) {
        long long sum = 0;
        // ++i safely shifts the 0-based input to 1-based internal indexing
        for (++i; i > 0; i -= i & -i)
            sum += BIT[i];
        return sum;
    }
    // 0-indexed range sum query [l, r]
    long long query(int l, int r) {
        if (l > r) return 0;
        return pre(r) - pre(l - 1);
    }
};