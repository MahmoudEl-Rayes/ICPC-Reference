// ============================================================================
// Second Best Minimum Spanning Tree (Naive Delete-Each-MST-Edge Kruskal)
// ============================================================================
// When to use:
//   - Quick-to-type NON-STRICT Second Best MST (minimum spanning tree with a
//     different edge set; cost >= mst_cost) when V <= 1000 and E <= 3000.
//   - For larger graphs OR when the problem requires a STRICTLY greater second
//     MST (cost > mst_cost), use `Second_MST.cpp` (O(E log V) LCA + Binary
//     Lifting).
//
// Complexities (V = vertices, E = edges, alpha = inverse Ackermann <= 4):
//   - Base sort:             O(E log E)
//   - V - 1 Kruskal reruns:  O(V * E * alpha(V))
//   - Space:                 O(V + E)
//
// Indexing & Traps:
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes; do NOT mix
//     node 0 and node n in the same n-vertex graph.
//   - NON-STRICT ONLY: if multiple MSTs of equal cost exist, returns the same
//     cost. Simply adding `if (alt > mst_cost)` does NOT guarantee the true
//     strictly second best MST (e.g., 4-cycle of weight 1 with a chord of
//     weight 2: deleting any MST edge picks the 4th weight-1 edge instead of
//     the weight-2 chord). Use `Second_MST.cpp` for strict 2nd MST.
//   - Every edge MUST have a unique `id` so parallel edges are deleted one at
//     a time rather than all at once.
//   - Returns `INF` if disconnected or no alternative spanning tree exists
//     (e.g., graph is already a tree or `n == 1`).
// ============================================================================

const ll INF = 4e18; // UPDATE: Must exceed max |MST cost|

struct Edge {
    int u, v;
    ll w;
    int id;

    bool operator<(const Edge &other) const {
        return w < other.w;
    }
};

// Problem: Maintain disjoint sets for repeated Kruskal runs.
// Idea: Path compression + union by size over [0..n].
// Traps: Supports 0-based [0..n-1] and 1-based [1..n] nodes.
// Complexity: Time O(alpha(N)) amortized per query, Space O(N).
struct DSU {
    vector<int> par, sz;

    DSU(int n = 0) : par(n + 1), sz(n + 1, 1) {
        iota(par.begin(), par.end(), 0);
    }

    int find(int a) {
        return par[a] == a ? a : par[a] = find(par[a]);
    }

    bool unite(int a, int b) {
        a = find(a), b = find(b);
        if (a == b) return false;
        if (sz[b] > sz[a]) swap(a, b);
        par[b] = a;
        sz[a] += sz[b];
        return true;
    }
};

// Problem: Run Kruskal's on pre-sorted `edges`, optionally forbidding one
//          specific edge `ignore_id`, returning {MST_cost, used_edge_ids}.
// Idea: Single linear scan over globally pre-sorted edges skips sorting on
//       each of the V - 1 reruns, dropping complexity to O(V * E * alpha(V)).
// Traps: Caller MUST sort `edges` before calling. Returns `{INF, {}}` if
//        remaining edges cannot span all `n` vertices.
// Complexity: Time O(E * alpha(V)), Space O(V).
pair<ll, vector<int>> get_mst(int n, const vector<Edge> &edges, int ignore_id = -1) {
    DSU dsu(n);
    ll cost = 0;
    int edges_taken = 0;
    vector<int> used_edges;

    for (const auto &e : edges) {
        if (e.id == ignore_id) continue; // Force deletion of this edge

        if (dsu.unite(e.u, e.v)) {
            cost += e.w;
            edges_taken++;
            used_edges.push_back(e.id);
        }
    }

    if (edges_taken != n - 1) return {INF, {}};
    return {cost, used_edges};
}

// Problem: Compute {MST_cost, Non_Strict_Second_MST_cost} of an n-vertex graph.
// Idea: Sort edges once, build one base MST, then delete each of its n - 1
//       edges one by one and take the minimum alternative spanning tree cost.
// Traps: Returns `{INF, INF}` if no MST exists; `{mst_cost, INF}` if the MST
//        is the only spanning tree (`n == 1` or tree graph).
// Complexity: Time O(E log E + V * E * alpha(V)), Space O(V + E).
pair<ll, ll> second_mst_naive(int n, vector<Edge> edges) {
    // Sort edges ONLY ONCE globally
    sort(edges.begin(), edges.end());

    // 1. Get the base MST
    pair<ll, vector<int>> base = get_mst(n, edges);
    ll mst_cost = base.first;
    if (mst_cost == INF) return {INF, INF};

    // 2. Try removing each edge of the base MST one by one
    ll smst_cost = INF;
    for (int ignored_edge_id : base.second) {
        ll alternative_cost = get_mst(n, edges, ignored_edge_id).first;
        smst_cost = min(smst_cost, alternative_cost);
    }

    return {mst_cost, smst_cost};
}

int main() {
    int n = 4;
    vector<Edge> edges = {
        {1, 2, 1, 0},
        {2, 3, 2, 1},
        {3, 4, 3, 2},
        {1, 4, 4, 3},
        {1, 3, 2, 4}
    };

    pair<ll, ll> res = second_mst_naive(n, edges);
    if (res.first == INF) {
        cout << "No MST exists\n";
    } else {
        cout << "MST Cost: " << res.first << "\n";
        if (res.second == INF) {
            cout << "No Second MST exists\n";
        } else {
            cout << "Non-Strict Second MST Cost: " << res.second << "\n";
        }
    }
    return 0;
}
