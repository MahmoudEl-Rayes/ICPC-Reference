// Static Merge Sort Tree (Fractional Cascading Alternative)
// A segment tree where each node stores a sorted vector of all elements
// in its range. Used to answer 2D queries, such as "how many elements in range
// [l, r] are less than or equal to k?".
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [l, r).
//
// Time Complexities:
// - Build: O(N log N) (Highly optimized using std::merge)
// - Range Query: O(log^2 N) (Visits O(log N) nodes, does binary search in each)
//
// Space Complexity: O(N log N)
//
// Usage:
// vector<int> arr = {5, 1, 9, 3, 4};
// MergeSortTree mst(arr);
//
// // Query: How many elements in indices [1, 3] (values: 1, 9, 3) are <= 4?
// // Remember: Right boundary is exclusive, so pass 4.
// int count = mst.query(1, 4, 4); // Returns 2 (the numbers 1 and 3)

#include <vector>
#include <algorithm>

using namespace std;

struct MergeSortTree {
// Optimized macros for cleaner recursive function signatures
#define L (ni << 1 | 1)
#define R (L + 1)
#define mid ((lx + rx) >> 1)
#define Left L, lx, mid
#define Right R, mid, rx
#define Default 0, 0, tree_size

    int tree_size;
    vector<vector<int>> SegData;

    // 1. Empty Allocation
    MergeSortTree(int n) {
        tree_size = 1;
        while (tree_size < n) tree_size <<= 1;
        // tree_size << 1 allocates exactly enough space for a 0-indexed root tree
        SegData.assign(tree_size << 1, vector<int>());
    }

    // 2. Direct Build Constructor
    MergeSortTree(vector<int> &v) : MergeSortTree(v.size()) {
        Build(v, Default);
    }

    // Internal Recursive Build
    void Build(vector<int> &v, int ni, int lx, int rx) {
        if (rx - lx == 1) {
            if (lx < v.size()) SegData[ni].push_back(v[lx]);
            return;
        }
        Build(v, Left);
        Build(v, Right);
        // Merge two sorted child vectors into a single sorted parent vector in O(N)
        SegData[ni].resize(SegData[L].size() + SegData[R].size());
        std::merge(SegData[L].begin(), SegData[L].end(),
                   SegData[R].begin(), SegData[R].end(),
                   SegData[ni].begin());
    }

    // Public Build Wrapper
    void Build(vector<int> &v) {
        Build(v, Default);
    }

    // Public Query Wrapper: Counts how many elements are <= k in the range [l, r)
    int query(int l, int r, int k) {
        return query(l, r, k, Default);
    }

    // Internal Recursive Query
    int query(int l, int r, int k, int ni, int lx, int rx) {
        if (rx <= l || r <= lx) return 0; // Out of bounds

        if (l <= lx && rx <= r) {
            // Fully covered node: find count of elements <= k in O(log N)
            return std::upper_bound(SegData[ni].begin(), SegData[ni].end(), k) - SegData[ni].begin();
        }

        int lf = query(l, r, k, Left);
        int ri = query(l, r, k, Right);

        return lf + ri;
    }

// Clean up macros to prevent scope pollution
#undef L
#undef R
#undef mid
#undef Left
#undef Right
#undef Default
};


// --------------------------------

/*int p1 = 0, p2 = 0;
int sz1 = SegData[L].size(), sz2 = SegData[R].size();

// Pre-allocate memory to avoid multiple reallocations
SegData[ni].reserve(sz1 + sz2);

while (p1 < sz1 && p2 < sz2) {
    if (SegData[L][p1] <= SegData[R][p2]) {
        SegData[ni].push_back(SegData[L][p1++]);
    } else {
        SegData[ni].push_back(SegData[R][p2++]);
    }
}

// Append remaining elements from the left child, if any
while (p1 < sz1) {
    SegData[ni].push_back(SegData[L][p1++]);
}

// Append remaining elements from the right child, if any
while (p2 < sz2) {
    SegData[ni].push_back(SegData[R][p2++]);
}*/
