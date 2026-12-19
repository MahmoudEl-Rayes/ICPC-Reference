// ============================================================================
// Kruskal's Algorithm (Minimum Spanning Tree)
// ============================================================================
// When to use:
//   - Minimum Spanning Tree (MST) or Minimum Spanning Forest (MSF) of a sparse
//     undirected edge-weighted graph (E <= 5e5).
//   - For dense graphs (E ~ V^2, V <= 5000), O(V^2) Prim without heap is faster.
//   - For Second Best MST or path minimax queries, see Second_MST.cpp.
//
// Complexities (V = vertices, E = edges, alpha = inverse Ackermann <= 4):
//   - kruskal: O(E log E)
//   - Space:   O(V + E)
//
// Indexing & Traps:
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes; do NOT mix
//     node 0 and node n in the same n-vertex graph.
//   - Returns `INF` if the graph is disconnected (`edges_taken != n - 1`).
//     Never uses `-1` as sentinel so negative edge weights work safely.
//   - `kruskal` resets `dsu`, `G[0..n]`, and `usedInMst` automatically between
//     testcases.
//   - Parallel edges and self-loops are handled automatically (`unionSet` skips
//     self-loops and redundant heavier parallel edges).
// ============================================================================

const int MAXN = 2e5 + 5; // UPDATE: Max vertices (must be > n)
const int MAXM = 5e5 + 5; // UPDATE: Max edges (for usedInMst[id])
const ll INF = 4e18;      // UPDATE: Must exceed max |MST cost|

struct edge {
    int u, v;
    ll w;
    int id;

    edge(int u, int v, ll w, int id = -1) : u(u), v(v), w(w), id(id) {}

    bool operator<(const edge &other) const {
        return w < other.w;
    }
};

// Problem: Maintain disjoint sets for Kruskal's cycle checks.
// Idea: Path compression in findSet() + union by size in unionSet().
// Traps: Ensure `n < MAXN`.
// Complexity: Time O(alpha(N)) amortized per query, Space O(MAXN).
struct DSU {
    int par[MAXN], sz[MAXN];

    void init(int n) {
        for (int i = 0; i <= n; i++) {
            par[i] = i;
            sz[i] = 1;
        }
    }

    int findSet(int a) {
        return (par[a] == a ? a : par[a] = findSet(par[a]));
    }

    bool unionSet(int a, int b) {
        a = findSet(a), b = findSet(b);
        if (a == b) return false;

        if (sz[b] > sz[a]) swap(a, b);

        par[b] = a;
        sz[a] += sz[b];
        return true;
    }
} dsu;

// Optional MST outputs populated by kruskal()
vector<pair<int, ll>> G[MAXN]; // MST adjacency list: {neighbor, weight}
bool usedInMst[MAXM];          // Marks which edges (by id in [0..MAXM-1]) were chosen

// Problem: Compute the Minimum Spanning Tree cost (and build MST adjacency
//          list `G` + edge usage mask `usedInMst`) of an n-vertex graph.
// Idea: Sort edges by ascending weight and greedily add each edge whose
//       endpoints lie in different DSU components until n - 1 edges are taken.
// Traps: Returns `INF` when graph is disconnected. `n == 1` returns 0.
//        Remove the `edges_taken != n - 1` check for an MSF.
// Complexity: Time O(E log E), Space O(V + E).
ll kruskal(vector<edge> &edges, int n) {
    dsu.init(n);
    for (int i = 0; i <= n; i++) G[i].clear();
    for (auto &it : edges) {
        if (it.id >= 0) usedInMst[it.id] = false;
    }

    ll mst_cost = 0;
    int edges_taken = 0;

    sort(edges.begin(), edges.end());

    for (auto &it : edges) {
        if (dsu.unionSet(it.u, it.v)) {
            mst_cost += it.w;
            edges_taken++;

            // Build the MST graph (optional)
            G[it.u].push_back({it.v, it.w});
            G[it.v].push_back({it.u, it.w});

            if (it.id >= 0) usedInMst[it.id] = true;
        }
    }

    // If the graph is disconnected, an MST spanning all nodes is impossible
    if (edges_taken != n - 1) return INF;

    return mst_cost;
}

int main() {
    int n = 4;
    vector<edge> edges;
    edges.emplace_back(1, 2, 1, 0);
    edges.emplace_back(2, 3, 2, 1);
    edges.emplace_back(3, 4, 3, 2);
    edges.emplace_back(1, 4, 10, 3);
    edges.emplace_back(1, 3, 2, 4);

    ll mst = kruskal(edges, n);
    if (mst == INF) {
        cout << "Graph is disconnected\n";
    } else {
        cout << "MST Cost: " << mst << "\n";
    }
    return 0;
}
