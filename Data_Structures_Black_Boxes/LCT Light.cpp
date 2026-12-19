// Link-Cut Tree (LCT) - Lightweight Path Queries & Updates
// Maintains a dynamic forest supporting link, cut, connectivity, LCA, depth, point add,
// path add, and path sum queries in O(log N) amortized time.
// Use when only path / connectivity ops are needed (faster & simpler than LCT Ultimate).
//
// Indexing & Bounds:
// - Strictly 1-based nodes [1, n]; node 0 is the NULL sentinel (t[0].sz = 0, t[0].sum = 0).
// - Node values and path sums use long long.
//
// Complexity:
// - All operations (link, cut, access, make_root, connected, lca, query, upd): O(log N) amortized.
// - Space: O(N).
//
// Usage:
//   LCT lct(n);
//   for (int i = 1; i <= n; i++) lct.t[i] = node(a[i]);
//   lct.link(u, v);               // Assumes u, v are in DIFFERENT trees
//   lct.upd(u, v, x);             // Add x to every node on path u..v
//   long long s = lct.query(u, v);// Sum of node values on path u..v
//   lct.cut(u, v);                // Assumes edge (u, v) EXISTS
//
// Traps & Tips:
// - NEVER call link(u, v) if connected(u, v) is true (creates a cycle -> infinite loop/corruption).
// - NEVER call cut(u, v) unless edge (u, v) actually exists (corrupts splay pointers).
// - query(u, v), upd(u, v, x), and link(u, v) call make_root(), which re-roots the tree!
//   If you need LCA or depth w.r.t. a fixed root R, call make_root(R) before lca(u, v) / depth(u).
// - lca(u, v) assumes u and v are connected (check connected(u, v) first if unsure).
// - Edge weights: create a virtual node e (id n + edge_idx) with weight w, link(u, e) & link(e, v).
// - Customization: edit struct node, apply(), pull(), push() (keep flip logic in push() and t[0] identity).

#pragma GCC optimize("O3,unroll-loops")

#include <bits/stdc++.h>
using namespace std;

// MODIFY HERE: Add problem-specific fields and ensure node 0 stays the identity.
struct node {
    // Pointers (Do not touch)
    int p = 0, c[2] = {0, 0}, pp = 0;
    int sz = 1;

    // Path Data & Aggregates
    long long val = 0, sum = 0, lazy = 0;
    bool flip: 1;

    node() { flip = 0; }

    node(long long x) {
        val = sum = x;
        sz = 1;
        lazy = 0;
        flip = 0;
    }
};

struct LCT {
    vector<node> t;

    LCT() {}
    LCT(int n) : t(n + 1) { t[0].sz = 0; }

    // DO NOT TOUCH: Structural pointer logic
    int dir(int x, int y) { return t[x].c[1] == y; }

    // MODIFY HERE: Define how a lazy tag updates the node's aggregates
    void apply(int x, long long v) {
        if (!x) return;
        t[x].val += v;
        t[x].sum += v * t[x].sz;
        t[x].lazy += v;
    }

    // MODIFY HERE: Define how to merge left and right children
    void pull(int x) {
        if (!x) return;
        int l = t[x].c[0], r = t[x].c[1];
        t[x].sum = t[l].sum + t[r].sum + t[x].val;
        t[x].sz = t[l].sz + t[r].sz + 1;
    }

    // MODIFY HERE: Define how to pass lazy tags to children (keep flip logic intact)
    void push(int x) {
        if (!x) return;
        int l = t[x].c[0], r = t[x].c[1];

        // Path reversal logic (Required for make_root)
        if (t[x].flip) {
            swap(t[x].c[0], t[x].c[1]);
            if (l) t[l].flip ^= 1;
            if (r) t[r].flip ^= 1;
            t[x].flip = 0;
        }

        // Lazy propagation logic
        if (t[x].lazy) {
            if (l) apply(l, t[x].lazy);
            if (r) apply(r, t[x].lazy);
            t[x].lazy = 0;
        }
    }

    // Splay Tree & LCT core mechanics (do not touch below this line)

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

    int access(int _u) {
        int v = 0, u = _u;
        for (; u; u = t[v = u].pp) {
            splay(u);
            int r = t[u].c[1];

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
        t[v].pp = u; // No virtual sizes to update, ultra fast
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

    // ----------------- PATH QUERIES & UPDATES -----------------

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