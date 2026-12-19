// Dynamic Segment Tree with Lazy Propagation (Pointer-Based)
// Supports Range Updates and Range Queries over a massive domain
// (up to 1e9 or 1e18) by dynamically allocating nodes.
//
// --- LAZY PROPAGATION MECHANICS ---
// Before a lazy tag is pushed down to children, the `push()` function checks
// if those children exist. If they don't, it dynamically allocates them. This
// guarantees that pending updates are safely stored even for unvisited branches.
//
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// Time Complexities:
// - Range Update: O(log(MAX_VAL))
// - Range Query: O(log(MAX_VAL))
//
// Space Complexity: O(Q log(MAX_VAL))
//
// Usage:
// Node *root = NULL;
// update(1, 50000, 10, root); // Adds 10 to all elements in range [1, 49999]
// ll sum = query(10, 20, root); // Queries sum in range [10, 19]

#include <iostream>
using namespace std;

#define ll long long

struct Node {
    Node *l{}, *r{};
    ll sum{}, lazy{};
    Node(ll val = 0) : sum(val) {}
};

// Safely retrieve the sum, handling unallocated (NULL) nodes naturally
ll getSum(const Node *ni) { return ni ? ni->sum : 0; }

#define mid ((lx + rx) >> 1ll)
const ll N = 1e9 + 9; // The massive maximum domain size

// Pushes the lazy tag down to the children
void push(Node *ni, ll lx, ll rx) {
    if (!ni || !ni->lazy) return;

    // If not a leaf node, push tags down
    if (rx - lx > 1) {
        // Dynamically allocate children if they don't exist yet!
        if (!ni->l) ni->l = new Node();
        if (!ni->r) ni->r = new Node();

        ni->l->sum += (mid - lx) * ni->lazy;
        ni->l->lazy += ni->lazy;

        ni->r->sum += (rx - mid) * ni->lazy;
        ni->r->lazy += ni->lazy;
    }

    ni->lazy = 0;
}

// Range Update: Adds 'val' to all elements in the half-open interval [l, r)
void update(ll l, ll r, ll val, Node *&ni, ll lx = 0, ll rx = N) {
    // Out of bounds
    if (rx <= l || r <= lx) return;

    // Dynamically allocate if unvisited
    if (!ni) ni = new Node();

    // Fully covered interval
    if (l <= lx && rx <= r) {
        ni->sum += (rx - lx) * val;
        ni->lazy += val;
        return;
    }

    // Push pending lazy tags before branching
    push(ni, lx, rx);

    // Recurse left and right
    update(l, r, val, ni->l, lx, mid);
    update(l, r, val, ni->r, mid, rx);

    // Update current node's sum
    ni->sum = getSum(ni->l) + getSum(ni->r);
}

// Range Query: Returns the sum in the half-open interval [l, r)
ll query(ll l, ll r, Node *ni, ll lx = 0, ll rx = N) {
    // If the node doesn't exist, its sum is logically 0
    if (!ni || rx <= l || r <= lx) return 0ll;

    // Fully covered interval
    if (l <= lx && rx <= r) return ni->sum;

    // Push pending lazy tags before traversing
    push(ni, lx, rx);

    // Partially covered interval
    return query(l, r, ni->l, lx, mid) + query(l, r, ni->r, mid, rx);
}

#undef mid

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    Node *root = NULL;

    // Example Range Updates (Adding 10 to [5, 10) and 20 to [8, 50000))
    update(5, 10, 10, root);
    update(8, 50000, 20, root);

    // Example Queries
    cout << query(5, 8, root) << "\n";      // Expected: 30 (3 elements * 10)
    cout << query(8, 10, root) << "\n";     // Expected: 60 (2 elements * 30)
    cout << query(10, 50000, root) << "\n"; // Expected: 999800 (49990 elements * 20)

    return 0;
}