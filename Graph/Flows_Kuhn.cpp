// ============================================================================
// Kuhn's Algorithm (Two-Phase DFS Maximum Bipartite Matching)
// ============================================================================
// When to use:
//   - Maximum Bipartite Matching, Minimum Vertex Cover, Maximum Independent
//     Set, Minimum Edge Cover, and DAG Minimum Vertex-Disjoint Path Cover.
//   - Two-phase DFS runs very fast in practice (often rivals Hopcroft-Karp
//     for N, M <= 5000); for guaranteed O(E * sqrt(V)) at V = 1e5, use
//     Hopcroft-Karp instead.
//
// Bipartite Theorems Cheat-Sheet (V = rows + cols, M = max_matching()):
//   - Max Bipartite Matching: M
//   - Min Vertex Cover (Konig's Theorem): M -> `min_vertex_cover()`
//   - Max Independent Set: V - M -> `max_independent_set()`
//   - Min Edge Cover (Gallai, requires NO isolated vertices): V - M
//   - Min Vertex-Disjoint Path Cover in N-node DAG: N - M
//     (split node u into row u_out and col u_in; add edge (u_out, v_in) for u->v)
//
// Complexities (V = rows + cols, E = edges):
//   - max_matching:        O(V * E) worst-case (much faster in practice)
//   - get_matches:         O(cols)
//   - min_vertex_cover:    O(V + E)
//   - max_independent_set: O(V + E)
//   - Space:               O(V + E)
//
// Indexing & Traps:
//   - Strictly 0-based: rows in [0..rows-1], cols in [0..cols-1].
//   - Out-of-bounds edges in `add_edge(u, v)` are safely ignored.
//   - Always call `max_matching()` BEFORE `get_matches()`, `min_vertex_cover()`,
//     or `max_independent_set()`.
//   - `max_matching()` resets matching arrays first, so calling it multiple
//     times (e.g., after adding more edges) is always safe and idempotent.
// ============================================================================

// Problem: Compute Maximum Bipartite Matching, Minimum Vertex Cover, and
//          Maximum Independent Set on a 0-based bipartite graph (rows x cols).
// Idea: For each row, run a two-phase augmenting-path DFS with timestamped
//       `vis[i] == test_id` (avoids clearing `vis` each iteration): Phase 1
//       greedily takes any free neighbor column; Phase 2 recursively displaces
//       an existing assignment. Konig's BFS from all unmatched rows yields
//       Min Vertex Cover = (Rows \ visRow) union visCol.
// Traps: Guard `rows <= 0` or `cols <= 0` and out-of-bounds `add_edge(u, v)`.
//        If 1-based input is given, convert via `add_edge(u - 1, v - 1)`.
// Complexity: Time O(V * E) worst-case; Space O(V + E).
struct Kuhn {
    int n, m;
    int test_id = 0;
    vector<vector<int>> adj;
    vector<int> rowAssign, colAssign, vis;

    Kuhn(int rows, int cols)
        : n(rows), m(cols), adj(rows), rowAssign(rows, -1),
          colAssign(cols, -1), vis(rows, 0) {}

    void add_edge(int u, int v) {
        adj[u].push_back(v);
    }

    bool canMatch(int i) {
        if (vis[i] == test_id)
            return false;

        vis[i] = test_id;

        // Phase 1: Greedily try to match with an unassigned column
        for (int j : adj[i]) {
            if (colAssign[j] == -1) {
                colAssign[j] = i;
                rowAssign[i] = j;
                return true;
            }
        }

        // Phase 2: Recursively try to displace an existing assignment
        for (int j : adj[i]) {
            if (colAssign[j] != -1 && canMatch(colAssign[j])) {
                colAssign[j] = i;
                rowAssign[i] = j;
                return true;
            }
        }

        return false;
    }

    int max_matching() {
        fill(rowAssign.begin(), rowAssign.end(), -1);
        fill(colAssign.begin(), colAssign.end(), -1);
        fill(vis.begin(), vis.end(), 0);
        test_id = 0;

        int maxFlow = 0;
        for (int i = 0; i < n; i++) {
            test_id++;
            if (canMatch(i))
                maxFlow++;
        }
        return maxFlow;
    }

    // Returns a list of {row_node, col_node} for all successful matches
    vector<pair<int, int>> get_matches() {
        vector<pair<int, int>> matches;
        for (int j = 0; j < m; j++) {
            if (colAssign[j] != -1) {
                matches.push_back({colAssign[j], j});
            }
        }
        return matches;
    }

    // Returns Minimum Vertex Cover {Vertices from Rows, Vertices from Cols}
    // Call ONLY after calling max_matching()
    pair<vector<int>, vector<int>> min_vertex_cover() {
        vector<bool> visRow(n, false), visCol(m, false);
        queue<int> q;

        // Start alternating BFS from all unmatched nodes in Rows
        for (int i = 0; i < n; ++i) {
            if (rowAssign[i] == -1) {
                visRow[i] = true;
                q.push(i);
            }
        }

        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int v : adj[u]) {
                if (!visCol[v]) {
                    visCol[v] = true;
                    // Traverse backwards along the matched edge
                    if (colAssign[v] != -1 && !visRow[colAssign[v]]) {
                        visRow[colAssign[v]] = true;
                        q.push(colAssign[v]);
                    }
                }
            }
        }

        vector<int> covRow, covCol;
        // Min Vertex Cover = (Rows \ visRow) union (visCol)
        for (int i = 0; i < n; ++i) if (!visRow[i]) covRow.push_back(i);
        for (int j = 0; j < m; ++j) if (visCol[j]) covCol.push_back(j);
        return {covRow, covCol};
    }

    // Returns Maximum Independent Set {Vertices from Rows, Vertices from Cols}
    // Call ONLY after calling max_matching()
    pair<vector<int>, vector<int>> max_independent_set() {
        auto [covRow, covCol] = min_vertex_cover();
        vector<bool> inCovRow(n, false), inCovCol(m, false);

        for (int i : covRow) inCovRow[i] = true;
        for (int j : covCol) inCovCol[j] = true;

        vector<int> indRow, indCol;
        // Max Independent Set = (Rows \ covRow) union (Cols \ covCol)
        for (int i = 0; i < n; ++i) if (!inCovRow[i]) indRow.push_back(i);
        for (int j = 0; j < m; ++j) if (!inCovCol[j]) indCol.push_back(j);
        return {indRow, indCol};
    }
};

int main() {
    int rows = 3, cols = 3;
    Kuhn k(rows, cols);

    // 0-based edges: 0->0, 0->1, 1->1, 2->0
    k.add_edge(0, 0);
    k.add_edge(0, 1);
    k.add_edge(1, 1);
    k.add_edge(2, 0);

    cout << "Max Matching: " << k.max_matching() << "\n";
    for (auto [u, v] : k.get_matches()) {
        cout << "Row " << u << " -> Col " << v << "\n";
    }

    auto [mvcR, mvcC] = k.min_vertex_cover();
    cout << "MVC size: " << (int)(mvcR.size() + mvcC.size()) << "\n";

    auto [misR, misC] = k.max_independent_set();
    cout << "MIS size: " << (int)(misR.size() + misC.size()) << "\n";
    return 0;
}
