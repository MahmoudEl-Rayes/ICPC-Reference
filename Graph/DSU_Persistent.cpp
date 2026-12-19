// Persistent DSU (Index-Based Persistent Segment Tree)
// Backs par[] and sz[] in an index-based PST using union by size (NO path
// compression, so tree height stays O(log N) and every version is immutable).
// 1-based vertices [1..n]. Parameter `ver` is a PST root handle (e.g. root[k]).
//
// Time:  build O(N), find_root/unite/same/comp_size O(log^2 N)
// Space: O(N + Q log N)

#include <bits/stdc++.h>
using namespace std;

const int MAXN = 200005;
const int MAXQ = 200005;
const int MAXM = 8000005; // ~128 MB (16 bytes/node)

int lc[MAXM], rc[MAXM], par_val[MAXM], sz_val[MAXM];
int nodes, root[MAXQ], n_dsu;

int build(int l, int r) {
    int u = ++nodes;
    if (l == r) {
        lc[u] = rc[u] = 0;
        par_val[u] = l;
        sz_val[u] = 1;
        return u;
    }
    int mid = (l + r) >> 1;
    lc[u] = build(l, mid);
    rc[u] = build(mid + 1, r);
    return u;
}

int upd(int prev, int l, int r, int pos, int new_par, int new_sz) {
    int u = ++nodes;
    lc[u] = lc[prev];
    rc[u] = rc[prev];
    if (l == r) {
        par_val[u] = new_par;
        sz_val[u] = new_sz;
        return u;
    }
    int mid = (l + r) >> 1;
    if (pos <= mid) lc[u] = upd(lc[prev], l, mid, pos, new_par, new_sz);
    else rc[u] = upd(rc[prev], mid + 1, r, pos, new_par, new_sz);
    return u;
}

int qry(int u, int l, int r, int pos) {
    if (l == r) return u;
    int mid = (l + r) >> 1;
    if (pos <= mid) return qry(lc[u], l, mid, pos);
    return qry(rc[u], mid + 1, r, pos);
}

void init_dsu(int n) {
    n_dsu = n;
    nodes = 0;
    root[0] = build(1, n);
}

int find_root(int ver, int u) {
    while (true) {
        int idx = qry(ver, 1, n_dsu, u);
        if (par_val[idx] == u) return u;
        u = par_val[idx];
    }
}

int unite(int ver, int u, int v) {
    u = find_root(ver, u);
    v = find_root(ver, v);
    if (u == v) return ver;
    int su = sz_val[qry(ver, 1, n_dsu, u)];
    int sv = sz_val[qry(ver, 1, n_dsu, v)];
    if (su > sv) {
        swap(u, v);
        swap(su, sv);
    }
    int nxt = upd(ver, 1, n_dsu, u, v, su);
    nxt = upd(nxt, 1, n_dsu, v, v, su + sv);
    return nxt;
}

bool same(int ver, int u, int v) {
    return find_root(ver, u) == find_root(ver, v);
}

int comp_size(int ver, int u) {
    int r = find_root(ver, u);
    return sz_val[qry(ver, 1, n_dsu, r)];
}
