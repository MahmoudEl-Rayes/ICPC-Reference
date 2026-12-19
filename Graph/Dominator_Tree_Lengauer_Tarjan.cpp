#include <bits/stdc++.h>
using namespace std;

// ============================================================================
// Dominator Tree (Lengauer-Tarjan Algorithm - Global Arrays Edition)
// ============================================================================
// When to use:
//   - Directed graphs (possibly cyclic, with parallel edges or self-loops)
//     where you need vertices or directed edges that EVERY path from `root`
//     to `v` must pass through.
//   - Definition: `u` dominates `v` iff every path from `root` to `v` passes
//     through `u`. `pdom[v]` is the immediate dominator of `v` in original
//     vertex space (`pdom[root] = 0`), while `idom[i]` is in DFS-index space.
//   - DAG shortcut note: on a DAG, Lengauer-Tarjan is optional; TopoSort +
//     `pdom[v] = LCA(reachable parents of v)` via Binary Lifting also runs in
//     O((V + E) log V).
//
// Complexities (V = vertices, E = edges):
//   - build(root):          O((V + E) log V) (Path Compression, no Union-by-Size)
//   - isDom(u, v):          O(1)
//   - isCriticalEdge(u, v): O(1)
//   - Space:                O(V + E)
//
// Arrays Reference:
//   [Public - Original Vertex Space 1..n]
//   - adj[u]        : Directed adjacency list of the input graph.
//   - domTree[u]    : Directed adjacency list of the Dominator Tree (parent -> child).
//   - pdom[u]       : Immediate dominator (parent in domTree) of `u`; 0 for `root` or unreachable.
//   - id[u]         : DFS discovery index of `u` (1..T); 0 iff `u` is unreachable from `root`.
//   - sz[u]         : Subtree size of `u` in domTree (# of nodes disconnected if `u` is removed).
//   - tin[u],tout[u]: Euler tour entry/exit times on domTree (used for O(1) `isDom`).
//   - non_dom_in[v] : Count of incoming edges `u -> v` from reachable `u` where `!isDom(v, u)`.
//   - T             : Total number of vertices reachable from `root`.
//
//   [Internal - DFS-Index Space 1..T]
//   - rev_[i]       : Inverse of `id`; original vertex for DFS index `i`.
//   - rg[i]         : Reverse graph adjacency list in DFS-index space.
//   - par[i]        : Parent of `i` in the DFS spanning tree.
//   - sdom[i]       : Semidominator of `i` (DFS index).
//   - idom[i]       : Immediate dominator of `i` (DFS index).
//   - bucket[i]     : Vertices `w` whose `sdom[w] == i` (deferred idom evaluation).
//   - dsu[i]        : Parent pointer in the path-compressed evaluation forest.
//   - label[i]      : Vertex with minimum `sdom` along the compressed DSU path of `i`.
//   - timer         : Euler tour clock for `dfs_tree`.
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]` (`n < N`).
//   - ALWAYS call `init(n)` before adding edges for each test case.
//   - Unreachable vertices `u` have `id[u] == 0`, `pdom[u] == 0`, `sz[u] == 0`,
//     `tin[u] == 0`; always check `id[u] != 0` before treating `pdom[u] == 0`
//     as `root`.
//   - `isCriticalEdge(u, v)` assumes directed edge `u -> v` exists in `adj`;
//     automatically handles parallel edges, self-loops, back-edges, and edges
//     out of unreachable vertices.
//
// Usage (Queries after `build(root)`):
//   - Reachable check:         `id[u] != 0` (total reachable = `T`)
//   - Disconnected on rem(u):  `sz[u]` (nodes losing reachability if `u` removed)
//   - Critical nodes root->t:  `for (int u = t; u; u = pdom[u])` (when `id[t] != 0`)
//   - Dominance / Strict:      `isDom(u, v)` / `u != v && isDom(u, v)`
//   - Edge Dominator (u -> v): disconnects `sz[v]` nodes iff
//                              `isCriticalEdge(u, v)`, else `0`
//   - Post-Dominator Tree:     reverse all directed edges and call `build(sink)`
//   - Multi-Source:            add super-source `n + 1` -> all sources, `build(n + 1)`
// ============================================================================

const int N = 2e5 + 5; // UPDATE: max vertices + 5
vector<int> adj[N], rg[N], bucket[N], domTree[N];
int sdom[N], par[N], idom[N], dsu[N], label[N], pdom[N];
int id[N], rev_[N], T;
int tin[N], tout[N], sz[N], non_dom_in[N], timer;

// Problem: Reset all global arrays and adjacency lists for `n` vertices.
// Idea: Clear `adj`, `rg`, `bucket`, `domTree` and zero timestamps/sizes for `[1..n]`.
// Traps: Must be called before adding edges on every test case.
// Complexity: Time O(V + E_prev), Space O(1) extra.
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

// Problem: Path-compressed DSU query returning the vertex `w` on the linked
//          tree path from `u` up to (excluding) its current DSU root that
//          minimizes `sdom[w]`.
// Idea: Recursively compress `dsu[u]` to the child of the DSU root while
//       propagating the best `label[u]` downward along compressed edges.
// Traps: Operates strictly in DFS-index space `[1..T]`; call as `find_(u)`.
// Complexity: Amortized O(log V) per call.
int find_(int u, int x = 0) {
    if (u == dsu[u]) return x ? -1 : u;
    int v = find_(dsu[u], x + 1);
    if (v < 0) return u;
    if (sdom[label[dsu[u]]] < sdom[label[u]]) label[u] = label[dsu[u]];
    dsu[u] = v;
    return x ? v : label[u];
}

// Problem: Build DFS spanning tree from `root` and reverse graph `rg` in
//          DFS-preorder index space `[1..T]`.
// Idea: Assign `id[u] = ++T`, `rev_[T] = u`, record tree parent `par[id[v]]`,
//       and push every reachable directed edge into `rg[id[v]]`.
// Traps: Unreachable vertices are never visited (`id[u] == 0`) and excluded from `rg`.
// Complexity: Time O(V + E), Space O(V + E).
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

// Problem: Compute Euler tour `[tin[u], tout[u]]` and subtree sizes `sz[u]`
//          on the finalized Dominator Tree `domTree`.
// Idea: Standard DFS on `domTree` rooted at `root` in original vertex space.
// Traps: Unreachable nodes keep `tin[u] = tout[u] = sz[u] = 0`.
// Complexity: Time O(V), Space O(V).
void dfs_tree(int u) {
    tin[u] = ++timer;
    sz[u] = 1;
    for (int v : domTree[u]) {
        dfs_tree(v);
        sz[u] += sz[v];
    }
    tout[u] = timer;
}

// Problem: Test whether `u` dominates `v` (every path `root -> v` visits `u`).
// Idea: `u` dominates `v` iff `u` is an ancestor of `v` in `domTree`.
// Traps: `tin[u]` check prevents false positives when both `u` and `v` are unreachable.
// Complexity: Time O(1), Space O(1).
bool isDom(int u, int v) {
    return tin[u] && tin[u] <= tin[v] && tout[v] <= tout[u];
}

// Problem: Test whether directed edge `u -> v` is an Edge Dominator (removing
//          it disconnects `v` and all `sz[v]` nodes in `v`'s dominator subtree).
// Idea: `u -> v` is critical iff `u` is reachable, `v` does not dominate `u`,
//       and `u -> v` is the ONLY such incoming edge to `v` (`non_dom_in[v] == 1`).
// Traps: Assumes directed edge `u -> v` exists in `adj`. Handles parallel edges,
//        back-edges, self-loops, edges into `root`, and unreachable `u`.
// Complexity: Time O(1), Space O(1).
bool isCriticalEdge(int u, int v) {
    return id[u] && !isDom(v, u) && non_dom_in[v] == 1;
}

// Problem: Construct the Dominator Tree rooted at `root`, populate `pdom`,
//          `domTree`, Euler tour `[tin, tout]`, `sz`, and `non_dom_in`.
// Idea: Run `dfs_dom(root)`, compute semidominators `sdom` and deferred
//       `idom` in reverse DFS order using path-compressed DSU, finalize `idom`
//       in forward DFS order, map to `pdom`/`domTree`, run `dfs_tree(root)`,
//       then count non-dominated incoming edges `non_dom_in[v]` from reachable nodes.
// Traps: Call `init(n)` and populate `adj[u]` before calling `build(root)`.
// Complexity: Time O((V + E) log V), Space O(V + E).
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
    if (!(cin >> n >> m >> root)) return 0; // 1-based input

    init(n);
    vector<pair<int, int>> edges(m);
    for (auto &[u, v] : edges) {
        cin >> u >> v;
        adj[u].push_back(v);
    }

    build(root);

    // 1) Reachability, immediate dominator, and disconnected count on vertex removal
    cout << "Reachable vertices: " << T << '\n';
    for (int u = 1; u <= n; ++u) {
        if (!id[u]) cout << u << ": unreachable\n";
        else cout << u << ": pdom=" << pdom[u] << ", sz=" << sz[u] << '\n';
    }

    // 2) Dominance & Strict Dominance queries (O(1))
    int u_q = root, v_q = n;
    bool dom = isDom(u_q, v_q);
    bool strict_dom = (u_q != v_q) && isDom(u_q, v_q);
    cout << "isDom(" << u_q << "," << v_q << ")=" << dom
         << ", strict=" << strict_dom << '\n';

    // 3) All critical vertices on every path from `root` to `t`
    int t = n;
    if (id[t]) {
        cout << "Dominators of " << t << ": ";
        for (int u = t; u; u = pdom[u]) cout << u << ' ';
        cout << '\n';
    }

    // 4) Edge Dominators: # of nodes disconnected if directed edge (u -> v) is removed
    for (auto [u, v] : edges) {
        int lost = isCriticalEdge(u, v) ? sz[v] : 0;
        cout << "Edge " << u << "->" << v << " disconnects: " << lost << '\n';
    }

    // 5) Traversing the Dominator Tree (directed: parent -> child)
    for (int u = 1; u <= n; ++u) {
        for (int v : domTree[u]) {
            // u is the immediate dominator of v
            (void)v;
        }
    }

    // 6) Post-Dominator Tree (vertices/edges on every path u -> sink):
    //    init(n);
    //    for (auto [u, v] : edges) adj[v].push_back(u);
    //    build(sink);

    // 7) Multi-Source Dominator Tree (given vector<int> sources):
    //    int super_src = n + 1;
    //    init(super_src);
    //    for (auto [u, v] : edges) adj[u].push_back(v);
    //    for (int s : sources) adj[super_src].push_back(s);
    //    build(super_src);

    return 0;
}