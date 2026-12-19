// Index-Based Persistent Segment Tree
// Replaces slow dynamic allocation (pointers) with a global vector
// of nodes. This prevents Memory Limit Exceeded (MLE) and Time Limit
// Exceeded (TLE) caused by massive heap allocations in competitive programming.
// Index 0 is strictly reserved as the NULL node.
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Build: O(N)
// - Point Update: O(log N)
// - Range Query: O(log N)
//
// Space Complexity:
// - Initial Build: O(N)
// - Per Update: O(log N) additional nodes.
//
// Usage:
// n = 5;
// vector<int> arr = {1, 2, 3, 4, 5};
//
// // IMPORTANT: Reset tree before each test case!
// tree.assign(1, Node());
//
// vector<int> versions;
// versions.push_back(Build(arr)); // Version 0
// versions.push_back(update(2, 10, versions[0])); // Version 1
//
// int old_sum = query(versions[0], 1, 4);
// int new_sum = query(versions[1], 1, 4);

#include <vector>
using namespace std;

struct Node {
    int l = 0, r = 0;
    long long sum = 0; // Upgraded to long long for safety

    Node(long long val = 0) : sum(val) {}
    Node(int left_child, int right_child, long long total_sum)
            : l(left_child), r(right_child), sum(total_sum) {}
};

// Global tree array. Index 0 is the dummy NULL node.
vector<Node> tree(1);

// Allocates a leaf node and returns its index
int create_node(long long val = 0) {
    tree.push_back(Node(val));
    return tree.size() - 1;
}

// Allocates an internal node linking to two children
int create_node(int l, int r) {
    tree.push_back(Node(l, r, tree[l].sum + tree[r].sum));
    return tree.size() - 1;
}

// Optimized mid calculation
#define mid ((lx+rx)>>1ll)

int n; // Global array size

// 1. Builds the initial Version 0 of the segment tree in O(N)
int Build(vector<int> &a, int lx = 0, int rx = n) {
    if (rx - lx == 1) return create_node(a[lx]);
    int left_child = Build(a, lx, mid);
    int right_child = Build(a, mid, rx);
    return create_node(left_child, right_child);
}

// 2. Point Update: Returns the ROOT INDEX of a brand-new version in O(log N)
int update(int idx, long long val, int ni, int lx = 0, int rx = n) {
    if (rx - lx == 1) return create_node(val);
    if (idx < mid)
        return create_node(update(idx, val, tree[ni].l, lx, mid), tree[ni].r);
    return create_node(tree[ni].l, update(idx, val, tree[ni].r, mid, rx));
}

// 3. Range Query: Standard query, passing the root index of the specific version
long long query(int ni, int l, int r, int lx = 0, int rx = n) {
    // !ni prevents reading garbage data if exploring unallocated paths
    if (!ni || rx <= l || r <= lx) return 0ll;
    if (l <= lx && rx <= r) return tree[ni].sum;
    return query(tree[ni].l, l, r, lx, mid) + query(tree[ni].r, l, r, mid, rx);
}

#undef mid