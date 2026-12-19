#include <bits/stdc++.h>
using namespace std;

const int N = 2e5 + 5; // UPDATE: max vertices + 5
vector<int> adj[N], rg[N], bucket[N], domTree[N];
int sdom[N], par[N], idom[N], dsu[N], label[N], pdom[N];
int id[N], rev_[N], T;
int tin[N], tout[N], sz[N], non_dom_in[N], timer;
void init(int n) {
    T = timer = 0;
    for (int i = 1; i <= n; ++i) {
        adj[i].clear();
        rg[i].clear();
        bucket[i].clear();
        domTree[i].clear();
        id[i] = rev_[i] = sdom[i] = par[i] = idom[i] = pdom[i] = 0;
        dsu[i] = label[i] = i;
        tin[i] = tout[i] = sz[i] = non_dom_in[i] = 0;
    }
}
int find_(int u, int x = 0) {
    if (u == dsu[u]) return x ? -1 : u;
    int v = find_(dsu[u], x + 1);
    if (v < 0) return u;
    if (sdom[label[dsu[u]]] < sdom[label[u]]) label[u] = label[dsu[u]];
    dsu[u] = v;
    return x ? v : label[u];
}
void dfs_dom(int u) {
    id[u] = ++T;
    rev_[T] = u;
    sdom[T] = dsu[T] = label[T] = T;
    for (int v : adj[u]) {
        if (!id[v]) {
            dfs_dom(v);
            par[id[v]] = id[u];
        }
        rg[id[v]].push_back(id[u]);
    }
}
void dfs_tree(int u) {
    tin[u] = ++timer;
    sz[u] = 1;
    for (int v : domTree[u]) {
        dfs_tree(v);
        sz[u] += sz[v];
    }
    tout[u] = timer;
}
bool isDom(int u, int v) {
    return tin[u] && tin[u] <= tin[v] && tout[v] <= tout[u];
}
bool isCriticalEdge(int u, int v) {
    return id[u] && !isDom(v, u) && non_dom_in[v] == 1;
}
void build(int root) {
    dfs_dom(root);
    for (int i = T; i >= 1; --i) {
        for (int w : rg[i]) sdom[i] = min(sdom[i], sdom[find_(w)]);
        if (i > 1) bucket[sdom[i]].push_back(i);
        for (int w : bucket[i]) {
            int v = find_(w);
            idom[w] = (sdom[v] == sdom[w] ? sdom[w] : v);
        }
        if (i > 1) dsu[i] = par[i];
    }
    for (int i = 2; i <= T; ++i) {
        if (idom[i] != sdom[i]) idom[i] = idom[idom[i]];
        pdom[rev_[i]] = rev_[idom[i]];
        domTree[rev_[idom[i]]].push_back(rev_[i]);
    }
    pdom[root] = 0;
    dfs_tree(root);
    for (int i = 1; i <= T; ++i) {
        int u = rev_[i];
        for (int v : adj[u]) {
            if (!isDom(v, u)) ++non_dom_in[v];
        }
    }
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int n, m, root;
    cin >> n >> m >> root; // 1-based input

    init(n);
    vector<pair<int, int>> edges(m);
    for (auto &[u, v] : edges) {
        cin >> u >> v;
        adj[u].push_back(v);
    }

    build(root);

    return 0;
}