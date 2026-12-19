// Dynamic Segment Tree (Array-Based Memory Pool)
// A highly optimized segment tree for massive domains (up to 1e9).
// Uses a pre-allocated array and 32-bit integer indices instead of 64-bit pointers.
// This completely avoids the slow overhead of `new` and reduces memory usage by 33%.
//
// --- THE ZERO-INDEX TRICK ---
// Index 0 is strictly reserved to represent a "Null" or unvisited node.
// Because global arrays are 0-initialized, `tree[0].sum` will always safely
// evaluate to 0. This elegantly removes the need for bounds checking or
// custom getter functions when adding children together.
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Point Update: O(log(MAX_VAL))
// - Range Query: O(log(MAX_VAL))
//
// Space Complexity: O(Q log(MAX_VAL))
//
// Usage:
// int root = 0; // Starts pointing to the empty 0-node
// update(50000, 20, root);
// ll sum = query(1, 50001, root);

#include <iostream>
#include <vector>
using namespace std;

#define ll long long

const int N = 1e9 + 9; // The massive maximum domain size

struct Node {
    int l = 0, r = 0; // 32-bit indices save massive memory over 64-bit pointers
    ll sum = 0;
};

// ---------------------------------------------------------
// MEMORY POOL
// Q = Number of updates. Max nodes = Q * log2(N)
// For 100,000 queries over 1e9, ~3.2 million nodes are needed.
// ---------------------------------------------------------
const int MAX_NODES = 4000000;
Node tree[MAX_NODES];
int node_cnt = 1; // Index 0 is strictly reserved as the "NULL" node

// Point Update: Adds 'val' to index 'idx'
// Notice int &u is passed by reference to dynamically link new indices!
void update(int idx, int val, int &u, int lx = 0, int rx = N) {
    if (!u) u = node_cnt++; // O(1) allocation from the pool

    // Leaf node reached
    if (rx - lx == 1) {
        tree[u].sum += val;
        return;
    }

    int mid = lx + (rx - lx) / 2; // Safer midpoint calculation (prevents overflow)
    if (idx < mid)
        update(idx, val, tree[u].l, lx, mid);
    else
        update(idx, val, tree[u].r, mid, rx);

    // No getter needed! If a child doesn't exist, its index is 0, and tree[0].sum is 0.
    tree[u].sum = tree[tree[u].l].sum + tree[tree[u].r].sum;
}

// Range Query: Returns the sum in the half-open interval [l, r)
ll query(int l, int r, int u, int lx = 0, int rx = N) {
    // If the node doesn't exist (u == 0), its sum is 0
    if (!u || rx <= l || r <= lx) return 0ll;

    // Fully covered interval
    if (l <= lx && rx <= r) return tree[u].sum;

    int mid = lx + (rx - lx) / 2;
    return query(l, r, tree[u].l, lx, mid) + query(l, r, tree[u].r, mid, rx);
}

int main() {
    // Fast I/O
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int root = 0; // Root is initially 0 (NULL)

    // Example Updates
    update(5, 10, root);
    update(1000000000, 50, root);
    update(50000, 20, root);

    // Example Queries
    cout << query(1, 10, root) << "\n";      // Expected: 10
    cout << query(1, 50000, root) << "\n";   // Expected: 10
    cout << query(0, N, root) << "\n";       // Expected: 80
    // reset
    for(int i = 0; i < node_cnt; i++) {
        tree[i] = Node();
    }
    node_cnt = 1;
    int root = 0;
    // ------------------------------

    return 0;
}