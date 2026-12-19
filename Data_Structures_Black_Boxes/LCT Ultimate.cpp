// Link-Cut Tree (LCT) - Full Path & Subtree Queries Version
// Maintains a dynamic forest supporting link, cut, connectivity, LCA, path add/sum,
// and rooted subtree size/sum queries via virtual child aggregates (vsz, vsum).
// Use when a problem needs dynamic SUBTREE queries (for path-only, use LCT Light.cpp).
//
// Indexing & Bounds:
// - Strictly 1-based nodes [1, n]; node 0 is the NULL sentinel (t[0].sz = t[0].ssz = 0).
// - Node values, path sums, and subtree sums use long long.
//
// Complexity:
// - All operations (link, cut, upd, query, subtree_size, subtree_query, lca): O(log N) amortized.
// - Space: O(N).
//
// Usage:
//   LCT lct(n);
//   for (int i = 1; i <= n; i++) lct.t[i] = node(a[i]);
//   lct.link(u, v);                       // Assumes u, v are disconnected
//   lct.upd(u, v, x);                     // Path add +x on u..v
//   long long ps = lct.query(u, v);       // Path sum on u..v
//   int ssz = lct.subtree_size(u, root);  // Size of u's subtree when rooted at root
//   long long ss = lct.subtree_query(u, root); // Sum of u's subtree when rooted at root
//   lct.cut(u, v);                        // Assumes edge (u, v) EXISTS
//
// Traps & Tips:
// - NEVER link already-connected nodes or cut a non-existent edge (corrupts splay structure).
// - Subtree aggregates require an INVERTIBLE operation (+, ^, size) because access() subtracts
//   the new preferred child from vsz/vsum. Does NOT support subtree min/max (needs multiset/top-tree).
// - subtree_size(u, root) and subtree_query(u, root) require u and root to be in the same tree.
// - query/upd/link/subtree_* call make_root(), changing the tree root; call make_root(R) before lca().
// - Path lazy updates ONLY affect path nodes (sz), never virtual subtrees (hence subsum += v * sz).

#pragma GCC optimize("O3,unroll-loops")

#include <bits/stdc++.h>
using namespace std;

struct node {
    // 1. Pointers & Structure (Top for Cache Locality)
    int p = 0, c[2] = {0, 0}, pp = 0;

    // sz  = Path Size (Splay Tree size)
    // ssz = Total Subtree Size (Path + Virtual)
    // vsz = Virtual Children Size
    int sz = 1, ssz = 1, vsz = 0;

    // 2. Data & Aggregates
    // sum    = Path Sum
    // subsum = Total Subtree Sum
    // vsum   = Virtual Children Sum
    long long val = 0, sum = 0, lazy = 0, subsum = 0, vsum = 0;

    // 3. Bitfields (Packs tightly)
    bool flip: 1;

    node() { flip = 0; }

    node(long long x) {
        val = sum = subsum = x;
        sz = ssz = 1;
        vsz = 0;
        lazy = vsum = 0;
        flip = 0;
    }
};

struct LCT {
    vector<node> t;

    LCT() {}
    LCT(int n) : t(n + 1) { t[0].sz = t[0].ssz = 0; }

    int dir(int x, int y) { return t[x].c[1] == y; }

    // Defines how a lazy tag updates the node's aggregates immediately
    void apply(int x, long long v) {
        if (!x) return;
        t[x].val += v;
        t[x].sum += v * t[x].sz;
        t[x].subsum += v * t[x].sz; // Only path nodes (sz), not virtual subtrees, receive path lazy tag
        t[x].lazy += v;
    }

    // Merges path data AND virtual children data
    void pull(int x) {
        if (!x) return;
        int l = t[x].c[0], r = t[x].c[1];

        // Path aggregates
        t[x].sum = t[l].sum + t[r].sum + t[x].val;
        t[x].sz = t[l].sz + t[r].sz + 1;

        // Full Subtree aggregates (Left + Right + Virtual + Self)
        t[x].ssz = t[l].ssz + t[r].ssz + t[x].vsz + 1;
        t[x].subsum = t[l].subsum + t[r].subsum + t[x].vsum + t[x].val;
    }

    void push(int x) {
        if (!x) return;
        int l = t[x].c[0], r = t[x].c[1];
        if (t[x].flip) {
            swap(t[x].c[0], t[x].c[1]);
            if (l) t[l].flip ^= 1;
            if (r) t[r].flip ^= 1;
            t[x].flip = 0;
        }
        if (t[x].lazy) {
            if (l) apply(l, t[x].lazy);
            if (r) apply(r, t[x].lazy);
            t[x].lazy = 0;
        }
    }

    // ------------------------------------------------------------------------
    // SPLAY TREE CORE MECHANICS
    // ------------------------------------------------------------------------
    void rotate(int x, int d) {
        int y = t[x].p, z = t[y].p, w = t[x].c[d];
        int dz = z ? dir(z, y) : -1;

        swap(t[x].pp, t[y].pp);

        t[y].c[!d] = w;
        if (w) t[w].p = y;
        t[x].c[d] = y;
        t[y].p = x;
        t[x].p = z;
        if (z) t[z].c[dz] = x;

        pull(y);
        pull(x);
    }

    void push_all(int x) {
        if (t[x].p) push_all(t[x].p);
        push(x);
    }

    void splay(int x) {
        push_all(x);
        for (; t[x].p;) {
            int y = t[x].p, z = t[y].p;
            int dx = dir(y, x), dy = dir(z, y);
            if (!z) rotate(x, !dx);
            else if (dx == dy) rotate(y, !dx), rotate(x, !dx);
            else rotate(x, dy), rotate(x, dx);
        }
    }

    void make_root(int u) {
        access(u);
        t[u].flip ^= 1;
        push(u);
    }

    // Access brings a node to the root of the auxiliary tree
    // Carefully swaps preferred children with virtual children aggregates
    int access(int _u) {
        int v = 0, u = _u;
        for (; u; u = t[v = u].pp) {
            splay(u);

            // Subtract new preferred child 'v' from virtual aggregates
            t[u].vsz -= t[v].ssz;
            t[u].vsum -= t[v].subsum;

            // Add old preferred child 'r' to virtual aggregates
            int r = t[u].c[1];
            t[u].vsz += t[r].ssz;
            t[u].vsum += t[r].subsum;

            t[r].p = 0;
            t[r].pp = u;
            t[u].c[1] = v;
            if (v) t[v].p = u;

            t[v].pp = 0;
            pull(u);
            v = u;
        }
        splay(_u);
        return v;
    }

    void link(int u, int v) {
        make_root(v);
        access(u);
        t[v].pp = u;
        // 'v' becomes a virtual child of 'u'
        t[u].vsz += t[v].ssz;
        t[u].vsum += t[v].subsum;
        pull(u);
    }

    void cut(int u) {
        access(u);
        if (t[u].c[0] == 0) return;
        t[t[u].c[0]].p = 0;
        t[u].c[0] = 0;
        pull(u);
    }

    void cut(int u, int v) {
        if (get_parent(u) == v) cut(u);
        else cut(v);
    }

    int get_parent(int u) {
        access(u);
        push(u);
        int cur = t[u].c[0];
        if (!cur) return 0;
        push(cur);
        while (t[cur].c[1]) {
            cur = t[cur].c[1];
            push(cur);
        }
        splay(cur);
        return cur;
    }

    int find_root(int u) {
        access(u);
        push(u);
        while (t[u].c[0]) {
            u = t[u].c[0];
            push(u);
        }
        splay(u);
        return u;
    }

    bool connected(int u, int v) {
        if (u == v) return true;
        return find_root(u) == find_root(v);
    }

    int depth(int u) {
        access(u);
        return t[u].sz;
    }

    int lca(int u, int v) {
        if (u == v) return u;
        if (depth(u) > depth(v)) swap(u, v);
        access(v);
        return access(u);
    }

    // ----------------- Subtree Queries -----------------

    // Returns total number of nodes in the structural subtree of 'u'
    int subtree_size(int u, int root) {
        make_root(root);
        access(u);
        return t[u].vsz + 1; // +1 includes 'u' itself
    }

    // Returns aggregate sum of the structural subtree of 'u'
    long long subtree_query(int u, int root) {
        make_root(root);
        access(u);
        return t[u].vsum + t[u].val; // Virtual children sum + self
    }

    // ----------------- Path Queries & Updates -----------------

    long long query(int u, int v) {
        make_root(u);
        access(v);
        return t[v].sum;
    }

    void upd(int u, long long x) {
        access(u);
        t[u].val += x;
        pull(u);
    }

    void upd(int u, int v, long long x) {
        make_root(u);
        access(v);
        apply(v, x);
    }
};

// ============================================================================
// MAIN FUNCTION (Usage Demonstration)
// ============================================================================
int main() {
    // Fast I/O
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int n = 5; // 5 nodes: 1, 2, 3, 4, 5
    LCT lct(n);

    // Initialize node values (1-based index)
    for (int i = 1; i <= n; i++) {
        lct.t[i] = node(10); // Set all nodes to have an initial value of 10
    }

    // Create tree: 1-2, 1-3, 2-4, 2-5 (root 1; children of 2 are 4 and 5)
    lct.link(1, 2);
    lct.link(1, 3);
    lct.link(2, 4);
    lct.link(2, 5);

    // 1. Path Query Example (Sum from 4 to 3)
    // Path: 4 -> 2 -> 1 -> 3 (4 nodes, 10 each = 40)
    cout << "Path sum 4 to 3: " << lct.query(4, 3) << "\n";

    // 2. Subtree Query Example (Subtree of 2, rooted at 1)
    // Subtree of 2 contains: 2, 4, 5 (3 nodes, 10 each = 30)
    cout << "Subtree sum of 2: " << lct.subtree_query(2, 1) << "\n";
    cout << "Subtree size of 2: " << lct.subtree_size(2, 1) << "\n";

    // 3. Path Update Example (Add 5 to path from 1 to 5)
    // Nodes affected: 1, 2, 5. Their values become 15.
    lct.upd(1, 5, 5);

    // Re-query the subtree of 2 (Nodes 2, 4, 5)
    // Node 2 = 15, Node 4 = 10, Node 5 = 15. Total = 40
    cout << "Subtree sum of 2 after update: " << lct.subtree_query(2, 1) << "\n";

    // 4. Connectivity and Cut Example
    cout << "Are 4 and 5 connected? " << (lct.connected(4, 5) ? "Yes" : "No") << "\n";

    // Cut edge between 2 and 5
    lct.cut(2, 5);

    cout << "Are 4 and 5 connected after cut? " << (lct.connected(4, 5) ? "Yes" : "No") << "\n";
    cout << "New subtree size of 2 (rooted at 1): " << lct.subtree_size(2, 1) << "\n"; // Should be 2 (Nodes 2 and 4)

    return 0;
}