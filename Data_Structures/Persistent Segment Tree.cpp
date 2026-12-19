// Pointer-Based Persistent Segment Tree
// A segment tree where every update creates a new "version" of the tree
// instead of overwriting the old one. By only creating new nodes for the path that
// changes and reusing the rest (sharing pointers), it saves both time and memory.
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Build: O(N)
// - Point Update: O(log N) (Creates ~ log N new nodes per update)
// - Range Query: O(log N)
//
// Space Complexity:
// - Initial Build: O(N)
// - Per Update: O(log N) additional memory.
//
// Usage:
// n = 5;
// vector<int> arr = {1, 2, 3, 4, 5};
// vector<Node*> versions; // Stores the root of each version
//
// // Version 0 (Initial Array)
// versions.push_back(Build(arr));
//
// // Version 1 (Update index 2 to value 10 based on Version 0)
// versions.push_back(update(2, 10, versions[0]));
//
// // Query sum of range [1, 4) in Version 0 vs Version 1
// int old_sum = query(versions[0], 1, 4);
// int new_sum = query(versions[1], 1, 4);

#include <vector>
using namespace std;

struct Node {
    Node *l{}, *r{};
    int sum{};
    Node(int val = 0) : sum(val) {}
    Node(Node *l, Node *r) : sum(l->sum + r->sum), l(l), r(r) {}
};

// Optimized mid calculation
#define mid ((lx+rx)>>1ll)

int n; // Global array size

// 1. Builds the initial Version 0 of the segment tree in O(N)
Node *Build(vector<int> &a, int lx = 0, int rx = n) {
    if (rx - lx == 1) return new Node(a[lx]);
    return new Node(Build(a, lx, mid), Build(a, mid, rx));
}

// 2. Point Update: Returns the ROOT of a brand-new version of the tree in O(log N)
Node *update(int idx, int val, const Node *ni, int lx = 0, int rx = n) {
    if (rx - lx == 1) return new Node(val);
    if (idx < mid)
        return new Node(update(idx, val, ni->l, lx, mid), ni->r);
    return new Node(ni->l, update(idx, val, ni->r, mid, rx));
}

// 3. Range Query: Standard query, but pass the root of the specific version you want
int query(Node *ni, int l, int r, int lx = 0, int rx = n) {
    if (rx <= l || r <= lx) return 0ll;
    if (l <= lx && rx <= r) return ni->sum;
    return query(ni->l, l, r, lx, mid) + query(ni->r, l, r, mid, rx);
}

#undef mid