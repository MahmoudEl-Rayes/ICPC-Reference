// Persistent Segment Tree with Lazy Propagation (Generalized & Index-Based)
// Fully generalized for any Range Update and Range Query over a massive domain.
// Uses a global `vector` to prevent TLE/MLE from massive heap allocations.
// Index 0 is strictly reserved as the NULL / Identity node.
//
// --- HOW TO CONFIGURE OPERATIONS ---
// 1. Set the Identity Element (ID): Sum/XOR: 0, Min: 2e18, Max: -2e18
// 2. Modify `merge()` for your query operation (e.g., Sum, Min, Max).
// 3. Modify `apply()` for your update operation (e.g., Add, Set).
//
// --- PERSISTENCE MECHANICS & QUERY CLONE TECHNIQUE ---
// To prevent corrupting the immutable history of the tree, every time we `apply()`
// or branch in `update()`, we dynamically clone the node.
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
    int l = 0, r = 0;
    ll val = ID, lazy = 0;
    bool is_lazy = false; // CRITICAL: Allows setting a range to 0 safely
    Node() {}
    Node(ll val) : val(val) {}
};

// Global tree array. Index 0 is the dummy NULL node.
vector<Node> tree(1);

// Safely retrieve the value, returning the Identity element for unallocated nodes
ll getVal(int ni) { return ni ? tree[ni].val : ID; }

// Clones an existing node to preserve history
int clone_node(int ni) {
    if (!ni) {
        tree.push_back(Node(ID));
    } else {
        tree.push_back(tree[ni]);
    }
    return tree.size() - 1;
}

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
inline int apply(int ni, ll lx, ll rx, ll v) {
    int idx = clone_node(ni);

    // --- FOR RANGE ADDITION ---
    tree[idx].val += (rx - lx) * v;
    tree[idx].lazy += v;

    // --- FOR RANGE SET (A[i] = v) ---
    // tree[idx].val = (rx - lx) * v;
    // tree[idx].lazy = v;

    // --- IF QUERY IS MIN/MAX INSTEAD OF SUM ---
    // Remove the `* (rx - lx)` multiplier from above!

    tree[idx].is_lazy = true;
    return idx;
}

#define mid ((lx + rx) >> 1ll)

// Pushes lazy tags down. Because it calls apply(), children are safely cloned!
void push(int ni, ll lx, ll rx) {
    if (!ni || !tree[ni].is_lazy) return;

    if (rx - lx > 1) {
        tree[ni].l = apply(tree[ni].l, lx, mid, tree[ni].lazy);
        tree[ni].r = apply(tree[ni].r, mid, rx, tree[ni].lazy);
    }

    tree[ni].is_lazy = false;
    tree[ni].lazy = 0;
}

// Generalized Range Update: Applies 'val' to range [l, r)
int update(ll l, ll r, ll val, int ni, ll lx = 0, ll rx = N) {
    if (rx <= l || r <= lx) return ni;
    if (l <= lx && rx <= r) {
        return apply(ni, lx, rx, val);
    }

    int idx = clone_node(ni);
    push(idx, lx, rx);

    tree[idx].l = update(l, r, val, tree[idx].l, lx, mid);
    tree[idx].r = update(l, r, val, tree[idx].r, mid, rx);

    tree[idx].val = merge(getVal(tree[idx].l), getVal(tree[idx].r));
    return idx;
}

// Generalized Range Query: Returns merged result in range [l, r)
ll query(ll l, ll r, int ni, ll lx = 0, ll rx = N) {
    if (!ni || rx <= l || r <= lx) return ID;
    if (l <= lx && rx <= r) return tree[ni].val;

    // Clone before pushing to protect historical versions!
    // This safely limits temporary nodes to O(log N) per query.
    int idx = clone_node(ni);
    push(idx, lx, rx);

    return merge(query(l, r, tree[idx].l, lx, mid),
                 query(l, r, tree[idx].r, mid, rx));
}

#undef mid

// ============================================================================
// USAGE EXAMPLE
// ============================================================================

void solve() {
    int q;
    if (!(cin >> q)) return;

    // IMPORTANT: Reset global tree for multiple test cases!
    tree.assign(1, Node(ID));

    // Optional: reserve memory to avoid vector reallocations (approx Q * logN * 2 nodes)
    tree.reserve(q * 40 * 2);

    // vers[i] stores the root INDEX of each version. vers[0] = 0 (empty tree)
    vector<int> vers;
    vers.push_back(0);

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
            // We just append the historical root to our timeline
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