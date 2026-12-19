// Dynamic Segment Tree with Lazy Propagation (Generalized Memory Pool)
// Supports any range update and query over a massive domain (e.g., 1e18).
// Replaces dynamic allocation (`new`) with a static memory pool and 32-bit indices
// for massive performance gains and heavily reduced memory usage.
//
// --- HOW TO CONFIGURE OPERATIONS ---
// 1. Set the Identity Element (ID): Sum/XOR: 0, Min: 2e18, Max: -2e18
// 2. Modify `merge()` for your query operation (e.g., Sum, Min, Max).
// 3. Modify `apply()` for your update operation (e.g., Add, Set).
//
// --- THE ZERO-INDEX TRICK ---
// Index 0 acts as a universal NULL node. Because `Node::val` defaults to `ID`,
// `tree[0].val` is automatically `ID`. This completely eliminates the need for
// a `getVal()` helper function or messy bounds checking when merging children!
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Range Update: O(log(MAX_VAL))
// - Range Query: O(log(MAX_VAL))
//
// Space Complexity: O(Q log(MAX_VAL))

#include <iostream>
#include <algorithm>
#include <vector>
using namespace std;

#define ll long long

const ll N = 1e9 + 9; // The massive maximum domain size
const ll ID = 0;      // Identity Element (0 for Sum, 2e18 for Min)

// 1. Array-based Node structure
struct Node {
    int l = 0, r = 0;
    ll val = ID; // Defaults to ID, so tree[0].val is safely exactly ID!
    ll lazy = 0;
    bool is_lazy = false; // CRITICAL: Safely supports setting a range to 0
};

// 2. Memory Pool
const int MAX_NODES = 8000000;
Node tree[MAX_NODES];
int node_cnt = 1; // Index 0 is strictly reserved as the "NULL" node

// ==========================================================
// 1. QUERY MATH: How to combine two child nodes
// ==========================================================
inline ll merge(ll a, ll b) {
    return a + b;
    // return min(a, b);
    // return max(a, b);
}

// ==========================================================
// 2. UPDATE MATH: How to apply a lazy tag to a node
// ==========================================================
inline void apply(int u, ll lx, ll rx, ll v) {
    if (!u) return; // IMPORTANT: Never apply updates to the dummy NULL node!

    // --- FOR RANGE ADDITION ---
    tree[u].val += (rx - lx) * v;
    tree[u].lazy += v;

    // --- FOR RANGE SET (A[i] = v) ---
    // tree[u].val = (rx - lx) * v;
    // tree[u].lazy = v;

    // --- IF QUERY IS MIN/MAX INSTEAD OF SUM ---
    // Remove the `* (rx - lx)` multiplier from the .val assignment above!

    tree[u].is_lazy = true;
}

// Pushes the lazy tag down to the children in the pool
void push(int u, ll lx, ll rx) {
    if (!tree[u].is_lazy) return;

    if (rx - lx > 1) {
        ll mid = lx + (rx - lx) / 2;

        // Allocate from pool if they don't exist
        if (!tree[u].l) tree[u].l = node_cnt++;
        if (!tree[u].r) tree[u].r = node_cnt++;

        // Push pending math to children
        apply(tree[u].l, lx, mid, tree[u].lazy);
        apply(tree[u].r, mid, rx, tree[u].lazy);
    }

    // Clear current node's tags
    tree[u].is_lazy = false;
    tree[u].lazy = 0;
}

// Range Update: Applies 'val' to all elements in the half-open interval [l, r)
void update(ll l, ll r, ll val, int &u, ll lx = 0, ll rx = N) {
    // Out of bounds
    if (rx <= l || r <= lx) return;

    if (!u) u = node_cnt++;

    // Fully covered interval
    if (l <= lx && rx <= r) {
        apply(u, lx, rx, val);
        return;
    }

    push(u, lx, rx);

    ll mid = lx + (rx - lx) / 2;
    update(l, r, val, tree[u].l, lx, mid);
    update(l, r, val, tree[u].r, mid, rx);

    // Because tree[0].val == ID, missing children perfectly merge with existing ones natively!
    tree[u].val = merge(tree[tree[u].l].val, tree[tree[u].r].val);
}

// Range Query: Returns the merged result in the half-open interval [l, r)
ll query(ll l, ll r, int u, ll lx = 0, ll rx = N) {
    // If node doesn't exist (u == 0), tree[0].val (which is ID) gets naturally ignored
    if (!u || rx <= l || r <= lx) return ID;

    // Fully covered interval
    if (l <= lx && rx <= r) return tree[u].val;

    push(u, lx, rx);

    ll mid = lx + (rx - lx) / 2;
    return merge(query(l, r, tree[u].l, lx, mid),
                 query(l, r, tree[u].r, mid, rx));
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int root = 0; // 0 represents NULL

    // Example Range Updates
    update(5, 10, 10, root);
    update(8, 50000, 20, root);

    // Example Queries
    cout << query(5, 8, root) << "\n";      // Expected: 30
    cout << query(8, 10, root) << "\n";     // Expected: 60
    cout << query(10, 50000, root) << "\n"; // Expected: 999800

    return 0;
}