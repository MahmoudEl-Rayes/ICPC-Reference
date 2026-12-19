// Dynamic Segment Tree with Lazy Propagation (Generalized)
// Supports any range update and query over a massive domain (e.g., 1e18)
// by dynamically allocating nodes.
//
// --- HOW TO CONFIGURE OPERATIONS ---
// 1. Set the Identity Element (ID): Sum/XOR: 0, Min: 2e18, Max: -2e18
// 2. Modify `merge()` for your query operation (e.g., Sum, Min, Max).
// 3. Modify `apply()` for your update operation (e.g., Add, Set).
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
using namespace std;

#define ll long long

struct Node {
    Node *l{}, *r{};
    ll val{}, lazy{};
    bool is_lazy{}; // CRITICAL: Allows setting a range to 0 safely
    Node(ll val) : val(val), lazy(0), is_lazy(false) {}
};

const ll N = 1e9 + 9; // The massive maximum domain size
const ll ID = 0;      // Identity Element (0 for Sum, 2e18 for Min)

// Safely retrieve the value, returning the Identity element for unallocated nodes
ll getVal(const Node *ni) { return ni ? ni->val : ID; }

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
inline void apply(Node *ni, ll lx, ll rx, ll v) {
    if (!ni) return;

    // --- FOR RANGE ADDITION ---
    ni->val += (rx - lx) * v;
    ni->lazy += v;

    // --- FOR RANGE SET (A[i] = v) ---
    // ni->val = (rx - lx) * v;
    // ni->lazy = v;

    // --- IF QUERY IS MIN/MAX INSTEAD OF SUM ---
    // Remove the `* (rx - lx)` multiplier from above!

    ni->is_lazy = true;
}

#define mid ((lx + rx) >> 1ll)

// Pushes the lazy tag down to the dynamically allocated children
void push(Node *ni, ll lx, ll rx) {
    if (!ni || !ni->is_lazy) return;

    if (rx - lx > 1) {
        if (!ni->l) ni->l = new Node(ID);
        if (!ni->r) ni->r = new Node(ID);

        apply(ni->l, lx, mid, ni->lazy);
        apply(ni->r, mid, rx, ni->lazy);
    }

    ni->is_lazy = false;
    ni->lazy = 0;
}

// Range Update: Applies 'val' to all elements in the half-open interval [l, r)
void update(ll l, ll r, ll val, Node *&ni, ll lx = 0, ll rx = N) {
    if (rx <= l || r <= lx) return;

    if (!ni) ni = new Node(ID);

    if (l <= lx && rx <= r) {
        apply(ni, lx, rx, val);
        return;
    }

    push(ni, lx, rx);

    update(l, r, val, ni->l, lx, mid);
    update(l, r, val, ni->r, mid, rx);

    ni->val = merge(getVal(ni->l), getVal(ni->r));
}

// Range Query: Returns the merged result in the half-open interval [l, r)
ll query(ll l, ll r, Node *ni, ll lx = 0, ll rx = N) {
    if (!ni || rx <= l || r <= lx) return ID;

    if (l <= lx && rx <= r) return ni->val;

    push(ni, lx, rx);

    return merge(query(l, r, ni->l, lx, mid),
                 query(l, r, ni->r, mid, rx));
}

#undef mid

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    Node *root = NULL;

    // Example Range Updates
    update(5, 10, 10, root);
    update(8, 50000, 20, root);

    // Example Queries
    cout << query(5, 8, root) << "\n";      // Expected: 30
    cout << query(8, 10, root) << "\n";     // Expected: 60
    cout << query(10, 50000, root) << "\n"; // Expected: 999800

    return 0;
}