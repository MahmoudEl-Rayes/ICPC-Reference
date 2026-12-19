// Dynamic Segment Tree with Lazy Propagation (Array-Based/Memory Pool)
// Supports Range Updates and Range Queries over a massive domain
// (up to 1e9 or 1e18).
//
// --- OPTIMIZATIONS APPLIED ---
// 1. Memory Pool: Replaced `new Node()` with a global array. Allocation is O(1).
// 2. 32-bit Indices: Replaced 8-byte pointers with 4-byte integers (`l`, `r`).
// 3. Zero-Index Trick: Index 0 acts as NULL. `tree[0].sum` is always 0, eliminating
//    the need for a `getSum()` helper function.
// 4. Removed Macros: `#define mid` replaced with safe inline `ll mid = lx + (rx - lx) / 2;`

#include <iostream>
#include <vector>
using namespace std;

#define ll long long

// Array-based node structure
struct Node {
    int l = 0, r = 0; // 32-bit indices instead of pointers
    ll sum = 0, lazy = 0;
};

const ll N = 1e9 + 9; // The massive maximum domain size

// ---------------------------------------------------------
// MEMORY POOL
// Adjust MAX_NODES based on number of queries (Q * log(N) * ~4)
// ---------------------------------------------------------
const int MAX_NODES = 8000000;
Node tree[MAX_NODES];
int node_cnt = 1; // Index 0 is reserved as the "NULL" node

// Pushes the lazy tag down to the children
void push(int u, ll lx, ll rx) {
    if (!tree[u].lazy || rx - lx <= 1) return;

    ll mid = lx + (rx - lx) / 2;

    // Dynamically allocate children from the pool if they don't exist
    if (!tree[u].l) tree[u].l = node_cnt++;
    if (!tree[u].r) tree[u].r = node_cnt++;

    // Push to left child
    tree[tree[u].l].sum += (mid - lx) * tree[u].lazy;
    tree[tree[u].l].lazy += tree[u].lazy;

    // Push to right child
    tree[tree[u].r].sum += (rx - mid) * tree[u].lazy;
    tree[tree[u].r].lazy += tree[u].lazy;

    tree[u].lazy = 0; // Clear current node's tag
}

// Range Update: Adds 'val' to all elements in the half-open interval [l, r)
void update(ll l, ll r, ll val, int &u, ll lx = 0, ll rx = N) {
    // Out of bounds
    if (rx <= l || r <= lx) return;

    // Dynamically allocate from pool if unvisited
    if (!u) u = node_cnt++;

    // Fully covered interval
    if (l <= lx && rx <= r) {
        tree[u].sum += (rx - lx) * val;
        tree[u].lazy += val;
        return;
    }

    // Push pending lazy tags before branching
    push(u, lx, rx);

    ll mid = lx + (rx - lx) / 2;
    update(l, r, val, tree[u].l, lx, mid);
    update(l, r, val, tree[u].r, mid, rx);

    // Update current node's sum (tree[0].sum is safely 0 for unallocated children)
    tree[u].sum = tree[tree[u].l].sum + tree[tree[u].r].sum;
}

// Range Query: Returns the sum in the half-open interval [l, r)
ll query(ll l, ll r, int u, ll lx = 0, ll rx = N) {
    // If the node doesn't exist (u == 0), its sum is logically 0
    if (!u || rx <= l || r <= lx) return 0ll;

    // Fully covered interval
    if (l <= lx && rx <= r) return tree[u].sum;

    // Push pending lazy tags before traversing
    push(u, lx, rx);

    ll mid = lx + (rx - lx) / 2;
    return query(l, r, tree[u].l, lx, mid) + query(l, r, tree[u].r, mid, rx);
}

int main() {
    // Fast I/O
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int root = 0; // 0 represents NULL

    // Example Range Updates (Adding 10 to [5, 10) and 20 to [8, 50000))
    update(5, 10, 10, root);
    update(8, 50000, 20, root);

    // Example Queries
    cout << query(5, 8, root) << "\n";      // Expected: 30 (3 elements * 10)
    cout << query(8, 10, root) << "\n";     // Expected: 60 (2 elements * 30)
    cout << query(10, 50000, root) << "\n"; // Expected: 999800 (49990 elements * 20)
    // reset
    for(int i = 0; i <= node_cnt; i++) {
        tree[i].l = tree[i].r = 0;
        tree[i].sum = tree[i].lazy = 0;
    }
    node_cnt = 1;
    root = 0;
    return 0;
}