// Persistent Segment Tree with Lazy Propagation (Generalized)
// Fully generalized for Range Addition and Range Sum queries.
// Supports Range Updates and Range Queries while maintaining the complete
// history of the tree, allowing O(1) rollbacks and querying past versions.
//
// --- GENERALIZED CONFIGURATION ---
// Current Setup: RANGE ADDITION, RANGE SUM
// Operates on 0-BASED array indices and uses HALF-OPEN intervals [lx, rx).
//
// --- PERSISTENCE MECHANICS & QUERY CLONE TECHNIQUE ---
// Normal lazy propagation modifies children when pushing tags down. To prevent
// corrupting the immutable history of the tree, every time we `apply()` or branch
// in `update()`, we dynamically clone the node.
//
// Similarly, to prevent a read-only query from mutating history, the `query()`
// function creates a temporary clone of the node before calling `push()`. This
// guarantees we never mutate a historical version, and it safely allocates a
// strict maximum of O(log N) temporary nodes per query.
//
// Time Complexities:
// - Range Update: O(log N)
// - Range Query: O(log N)
// - Rollback: O(1) (Just accessing `vers[k]`)
//
// Space Complexity:
// - O(log N) per Update AND per Query, resulting in O(Q log N) overall.
//
// Usage:
// vector<Node*> vers{NULL};
// vers.push_back(update(1, 4, 10, vers.back())); // Add 10 to range [1, 4)
// int sum = query(1, 4, vers.back());            // Query sum of range [1, 4)

#include <bits/stdc++.h>
using namespace std;

// If you don't study, you will stay in Egypt.
// So Think && work hard to leave this shit !!

#define int long long
#define ll long long

struct Node {
    Node *l{}, *r{};
    int sum{}, lazy{};
    Node(int val = 0) : sum(val) {};
};

#define mid ((lx+rx)>>1ll)
const int N(1'000'006);// Set this to your required domain size (e.g., 1e9+9)

// Generalized Apply: Adds 'val' to the range and updates the lazy tag
Node *apply(Node *ni, int lx, int rx, int val) {
    Node *ret = new Node();
    if (ni) *ret = *ni;

    ret->sum += (rx - lx) * val;
    ret->lazy += val;
    return ret;
}

// Pushes lazy tags down. Because it calls apply(), children are safely cloned!
void push(Node *ni, int lx, int rx) {
    if (!ni->lazy) return;

    ni->l = apply(ni->l, lx, mid, ni->lazy);
    ni->r = apply(ni->r, mid, rx, ni->lazy);
    ni->lazy = 0;
}

int getS(Node *ni) { return ni ? ni->sum : 0; }

// Generalized Range Update: Adds 'val' to range [l, r)
Node *update(int l, int r, int val, Node *ni, int lx = 0, int rx = N) {
    if (rx <= l || r <= lx) return ni;
    if (l <= lx && rx <= r)
        return apply(ni, lx, rx, val);

    Node *ret = new Node();
    if (ni) *ret = *ni;

    push(ret, lx, rx);

    ret->l = update(l, r, val, ret->l, lx, mid);
    ret->r = update(l, r, val, ret->r, mid, rx);

    ret->sum = getS(ret->l) + getS(ret->r);
    return ret;
}

// Generalized Range Query: Returns sum of range [l, r)
int query(int l, int r, Node *ni, int lx = 0, int rx = N) {
    if (rx <= l || r <= lx || !ni) return 0;
    if (l <= lx && rx <= r) return ni->sum;

    // Clone before pushing to protect historical versions!
    // As you proved, this only creates O(log N) nodes per query.
    Node *ret = new Node();
    *ret = *ni;

    push(ret, lx, rx);

    return query(l, r, ret->l, lx, mid) + query(l, r, ret->r, mid, rx);
}

void solve() {
    int q;
    if (!(cin >> q)) return;

    vector<Node *> vers{NULL};

    while (q--) {
        int t;
        cin >> t;

        if (t == 1) {
            // Type 1: Range Add (l, r, val)
            int l, r, val;
            cin >> l >> r >> val;
            vers.push_back(update(l, r + 1, val, vers.back()));
        }
        else if (t == 2) {
            // Type 2: Range Query (l, r) on the latest version
            int l, r;
            cin >> l >> r;
            // vers.push_back(vers.back()); // Optional: duplicate version if required by problem
            cout << query(l, r + 1, vers.back()) << '\n';
        }
        else if (t == 3) {
            // Type 3: Time Travel / Rollback to version k
            int k;
            cin >> k;
            vers.push_back(vers[k]);
        }
    }
}

signed main() {
    ios_base::sync_with_stdio(false), cout.tie(NULL), cin.tie(NULL);

    solve();
    return (0 - 0);
}