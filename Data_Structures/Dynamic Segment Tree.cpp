// Dynamic Segment Tree (Pointer-Based)
// A segment tree that supports point updates and range queries over a
// massive domain (up to 1e9 or 1e18) by dynamically allocating nodes only when
// they are visited. Completely avoids the need for Coordinate Compression.
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Point Update: O(log(MAX_VAL))
// - Range Query: O(log(MAX_VAL))
//
// Space Complexity: O(Q log(MAX_VAL))
// Each update creates exactly the height of the tree in new nodes (~30 nodes for 1e9).
//
// Usage:
// Node *root = NULL;
// update(50000, 20, root); // Adds 20 to index 50000
// ll sum = query(1, 50001, root); // Queries sum in range [1, 50000]

#include <iostream>
using namespace std;

#define ll long long

struct Node {
    Node *l{}, *r{};
    ll sum{};
    Node(ll val = 0) : sum(val) {}
};

// Safely retrieve the sum, handling unallocated (NULL) nodes naturally
ll getSum(const Node *ni) { return ni ? ni->sum : 0; }

#define mid ((lx + rx) >> 1ll)
const ll N = 1e9 + 9; // The massive maximum domain size

// Point Update: Adds 'val' to index 'idx'.
// Notice Node *&ni is passed by reference to dynamically link new nodes to their parents!
void update(int idx, int val, Node *&ni, int lx = 0, int rx = N) {
    if (!ni) ni = new Node(); // Dynamically allocate if unvisited

    // Leaf node reached
    if (rx - lx == 1) {
        ni->sum += val;
        return;
    }

    // Recurse left or right
    if (idx < mid)
        update(idx, val, ni->l, lx, mid);
    else
        update(idx, val, ni->r, mid, rx);

    // Update current node's sum using the safe getter
    ni->sum = getSum(ni->l) + getSum(ni->r);
}

// Range Query: Returns the sum in the half-open interval [l, r)
ll query(int l, int r, Node *ni, int lx = 0, int rx = N) {
    // If the node doesn't exist, its sum is logically 0
    if (rx <= l || r <= lx || !ni) return 0ll;

    // Fully covered interval
    if (l <= lx && rx <= r) return ni->sum;

    // Partially covered interval
    return query(l, r, ni->l, lx, mid) + query(l, r, ni->r, mid, rx);
}
void clearTree(Node *ni) {
    if (!ni) return;
    clearTree(ni->l);
    clearTree(ni->r);
    delete ni;
}
#undef mid

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    Node *root = NULL;

    // Example Updates
    update(5, 10, root);
    update(1000000000, 50, root);
    update(50000, 20, root);

    // Example Queries
    cout << query(1, 10, root) << "\n";      // Expected: 10 (from idx 5)
    cout << query(1, 50000, root) << "\n";   // Expected: 10 (idx 50000 is not inclusive)
    cout << query(0, N, root) << "\n";       // Expected: 80 (Total sum)

    return 0;
}