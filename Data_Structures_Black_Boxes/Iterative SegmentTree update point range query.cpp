// Iterative (Bottom-Up) Segment Tree (Point Set, Range Query - Commutative Ops)
// Ultra-fast, zero-recursion segment tree using exactly 2*N memory for commutative ops
// (Sum, Min, Max, GCD, XOR). Use over recursive SegTree when TL/ML is tight.
//
// Indexing & Bounds:
// - 0-based array indices [0, n - 1].
// - Range queries are HALF-OPEN [l, r) (for inclusive [L, R], call query(L, R + 1)).
// - Values are long long; set ID = 0 (Sum/XOR/GCD), 2e18 (Min), -2e18 (Max).
//
// Complexity:
// - Build: O(N), Point Update: O(log N), Range Query: O(log N).
// - Space: O(2 * N).
//
// Usage:
//   IterativeSegTree st(n, 0);               // 0 = identity for Sum
//   for (int i = 0; i < n; i++) st.tree[n + i] = arr[i];
//   st.build();
//   st.update(p, new_val);                   // Sets a[p] = new_val
//   long long ans = st.query(l, r + 1);      // Inclusive [l, r] via half-open [l, r + 1)
//
// Traps & Tips:
// - COMMUTATIVE OPERATIONS ONLY: update() calls merge(tree[p], tree[p ^ 1]) and query() folds
//   into a single res variable. For NON-COMMUTATIVE ops (matrices, max-subarray, hashes), use
//   Data_Structures/Iterative_Segment_Tree.cpp (which uses tree[p<<1], tree[p<<1|1] and resL/resR).
// - Empty range query(l, l) cleanly returns ID; works for any n >= 1 (no power-of-2 padding needed).
// - To do point-add instead of point-set, change `tree[p += n] = value` to `tree[p += n] += value`.

#include <vector>
#include <numeric>   // For std::gcd
#include <algorithm> // For std::min, std::max

using namespace std;

struct IterativeSegTree {
    int n;
    vector<long long> tree;
    long long ID; // The identity element

    // ==========================================================
    // CHANGE THIS FUNCTION BASED ON YOUR PROBLEM (Sum, Min, GCD)
    // ==========================================================
    inline long long merge(long long a, long long b) {
        return a + b;
        // return min(a, b);
        // return max(a, b);
        // return std::gcd(a, b);
        // return a ^ b;
    }
    // ==========================================================

    // 1. Initialize with size and the mathematical Identity Element
    IterativeSegTree(int n, long long ID) : n(n), tree(2 * n, ID), ID(ID) {}

    // 2. Build the tree in O(N) after manually setting the leaf nodes in tree[n + i]
    void build() {
        for (int i = n - 1; i > 0; --i)
            tree[i] = merge(tree[i << 1], tree[i << 1 | 1]);
    }

    // 3. Point Update: Sets the value at 0-indexed position 'p' to 'value'
    void update(int p, long long value) {
        for (tree[p += n] = value; p > 1; p >>= 1)
            tree[p >> 1] = merge(tree[p], tree[p ^ 1]);
    }

    // 4. Range Query: Returns the merged result in the half-open interval [l, r)
    long long query(int l, int r) {
        long long res = ID;
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) res = merge(res, tree[l++]);
            if (r & 1) res = merge(res, tree[--r]);
        }
        return res;
    }
};