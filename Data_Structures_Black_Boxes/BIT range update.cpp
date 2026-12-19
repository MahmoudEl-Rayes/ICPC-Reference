// Range-Update Range-Query Fenwick Tree (RURQ_BIT)
// Supports range addition (+x on [l, r]) and range sum queries via two BITs:
// prefix_sum(p) = sum(fen1, p) * p - sum(fen2, p). Faster & shorter than Lazy SegTree for sum.
//
// Indexing & Bounds:
// - Public interface is 0-based: indices in [0, n - 1], inclusive intervals [l, r].
// - Internally 1-based; values use long long (supports negative updates and initial values).
//
// Complexity:
// - Build from vector: O(N), Range Add: O(log N), Range Sum Query: O(log N).
// - Space: O(N).
//
// Usage:
//   RURQ_BIT ft(arr);             // Or RURQ_BIT ft(n) for all zeros
//   ft.update(1, 3, 100);         // Add 100 to indices [1, 3] inclusive
//   long long s = ft.query(0, 4); // Sum of [0, 4] inclusive
//
// Traps & Tips:
// - Out-of-bounds or inverted ranges (l > r, l < 0, r >= n) are safely ignored / return 0.
// - Watch overflow on x * (l - 1) and s1 * orig_p: keep |sum_of_updates| * N < 9e18 (or use __int128).
// - Only supports range ADD + range SUM (for range ASSIGN or min/max, use Lazy Segment Tree).
// - Multi-testcase: construct a fresh RURQ_BIT per test case.
#include <iostream>
#include <vector>
using namespace std;

struct RURQ_BIT {
    int n;
    vector<long long> fen1, fen2;

    // 1. Empty Tree Constructor
    RURQ_BIT(int _n) : n(_n), fen1(_n + 2, 0), fen2(_n + 2, 0) {}

    // 2. O(N) Build Constructor (Clean & Strictly Correct)
    RURQ_BIT(const vector<long long> &v) : RURQ_BIT(v.size()) {
        // Step 1: Initialize difference values in O(N)
        for (int i = 1; i <= n; i++) {
            long long diff = v[i - 1] - (i > 1 ? v[i - 2] : 0);
            fen1[i] = diff;
            fen2[i] = diff * (i - 1);
        }
        // Step 2: Push values to immediate parents in O(N)
        for (int i = 1; i <= n; i++) {
            int parent = i + (i & -i);
            if (parent <= n) {
                fen1[parent] += fen1[i];
                fen2[parent] += fen2[i];
            }
        }
    }

    // Internal 1-based point addition
    void add(vector<long long> &fen, int p, long long x) {
        for (; p <= n; p += p & -p)
            fen[p] += x;
    }

    // 0-BASED INTERFACE: Adds 'x' to all elements in inclusive range [l, r]
    void update(int l, int r, long long x) {
        if (l > r || l < 0 || r >= n) return;
        ++l; ++r; // Shift to 1-based internal indexing
        add(fen1, l, x);
        add(fen1, r + 1, -x);
        add(fen2, l, x * (l - 1));
        add(fen2, r + 1, -x * r);
    }

    // Internal 1-based prefix sum [1, p]
    long long pre(int p) {
        long long s1 = 0, s2 = 0;
        long long orig_p = p;
        for (; p >= 1; p -= p & -p) {
            s1 += fen1[p];
            s2 += fen2[p];
        }
        return s1 * orig_p - s2;
    }

    // 0-BASED INTERFACE: Returns sum of inclusive range [l, r]
    long long query(int l, int r) {
        if (l > r || l < 0 || r >= n) return 0;
        return pre(r + 1) - pre(l); // pre(r+1) covers [0..r] in 0-based
    }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // =========================================================================
    // SIMULATION: 0-Indexed Array {10, 20, 30, 40, 50}
    // =========================================================================
    vector<long long> arr = {10, 20, 30, 40, 50};
    RURQ_BIT ft(arr); // Built cleanly in O(N)

    cout << "Initial sum [1, 3]: " << ft.query(1, 3) << "\n"; // 20 + 30 + 40 = 90

    // Range Add: Add 100 to indices [1, 3] -> {10, 120, 130, 140, 50}
    ft.update(1, 3, 100);

    cout << "After update [1, 3]: " << ft.query(1, 3) << "\n"; // 120 + 130 + 140 = 390
    cout << "Total array sum:   " << ft.query(0, 4) << "\n"; // 10 + 390 + 50 = 450

    return 0;
}