// Persistent Segment Tree with Lazy Propagation (Generalized & Pointer-Based)
// Fully generalized for any Range Update and Range Query over a massive domain.
// Uses dynamic allocation (pointers) to create nodes only when visited.
//
// --- HOW TO CONFIGURE OPERATIONS ---
// 1. Set the Identity Element (ID): Sum/XOR: 0, Min: 2e18, Max: -2e18
// 2. Modify `merge()` for your query operation (e.g., Sum, Min, Max).
// 3. Modify `apply()` for your update operation (e.g., Add, Set).
//
// --- PERSISTENCE MECHANICS & QUERY CLONE TECHNIQUE ---
// To prevent corrupting the immutable history of the tree, every time we `apply()`
// or branch in `update()`, we dynamically clone the node using `new Node()`.
//
// Similarly, to prevent a read-only query from mutating history, the `query()`
// function creates a temporary clone of the node before calling `push()`. This
// guarantees we never mutate a historical version, while safely allocating a
// strict maximum of O(log N) temporary nodes per query.
//
// Time Complexities: Update O(log(MAX_VAL)), Query O(log(MAX_VAL)).
// Space Complexity: O(Q log(MAX_VAL)) overall.

#include <bits/stdc++.h>
using namespace std;

// If you don't study, you will stay in Egypt.
// So Think && work hard to leave this shit !!

#define ll long long

const ll N = 1e9 + 9; // The massive maximum domain size
const ll ID = 0;      // Identity Element (0 for Sum, 2e18 for Min)

struct Node {
    Node *l{}, *r{};
    ll val = ID, lazy = 0;
    bool is_lazy = false; // CRITICAL: Allows setting a range to 0 safely

    Node() {}
    Node(ll val) : val(val) {}
};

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
// 2. UPDATE MATH: Clones the node and applies a lazy tag
// ==========================================================
inline Node* apply(Node *ni, ll lx, ll rx, ll v) {
    Node *ret = new Node(ID);
    if (ni) *ret = *ni;

    // --- FOR RANGE ADDITION ---
    ret->val += (rx - lx) * v;
    ret->lazy += v;

    // --- FOR RANGE SET (A[i] = v) ---
    // ret->val = (rx - lx) * v;
    // ret->lazy = v;

    // --- IF QUERY IS MIN/MAX INSTEAD OF SUM ---
    // Remove the `* (rx - lx)` multiplier from above!

    ret->is_lazy = true;
    return ret;
}

#define mid ((lx + rx) >> 1ll)

// Pushes lazy tags down. Because it calls apply(), children are safely cloned!
void push(Node *ni, ll lx, ll rx) {
    if (!ni || !ni->is_lazy) return;

    if (rx - lx > 1) {
        ni->l = apply(ni->l, lx, mid, ni->lazy);
        ni->r = apply(ni->r, mid, rx, ni->lazy);
    }

    ni->is_lazy = false;
    ni->lazy = 0;
}

// Generalized Range Update: Applies 'val' to range [l, r)
Node* update(ll l, ll r, ll val, Node *ni, ll lx = 0, ll rx = N) {
    if (rx <= l || r <= lx) return ni;
    if (l <= lx && rx <= r) {
        return apply(ni, lx, rx, val);
    }

    Node *ret = new Node(ID);
    if (ni) *ret = *ni;

    push(ret, lx, rx);

    ret->l = update(l, r, val, ret->l, lx, mid);
    ret->r = update(l, r, val, ret->r, mid, rx);

    ret->val = merge(getVal(ret->l), getVal(ret->r));
    return ret;
}

// Generalized Range Query: Returns merged result in range [l, r)
ll query(ll l, ll r, Node *ni, ll lx = 0, ll rx = N) {
    if (!ni || rx <= l || r <= lx) return ID;
    if (l <= lx && rx <= r) return ni->val;

    // Clone before pushing to protect historical versions!
    // This safely limits temporary nodes to O(log N) per query.
    Node *ret = new Node(ID);
    *ret = *ni;

    push(ret, lx, rx);

    return merge(query(l, r, ret->l, lx, mid),
                 query(l, r, ret->r, mid, rx));
}

#undef mid

// ============================================================================
// USAGE EXAMPLE
// ============================================================================

void solve() {
    int q;
    if (!(cin >> q)) return;

    // vers[i] stores the root pointer of each version. vers[0] = NULL (empty tree)
    vector<Node*> vers;
    vers.push_back(NULL);

    while (q--) {
        int type;
        cin >> type;

        if (type == 1) {
            // Type 1: Range Add (l, r, val)
            ll l, r, val;
            cin >> l >> r >> val;
            // Create a new version based on the latest version
            vers.push_back(update(l, r + 1, val, vers.back()));
        }
        else if (type == 2) {
            // Type 2: Range Query (l, r) on the latest version
            ll l, r;
            cin >> l >> r;
            // Does not add a new version to the `vers` array, just queries it
            cout << query(l, r + 1, vers.back()) << '\n';
        }
        else if (type == 3) {
            // Type 3: Time Travel / Rollback to version k
            int k;
            cin >> k;
            // We just append the historical root pointer to our timeline
            vers.push_back(vers[k]);
        }
    }
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}