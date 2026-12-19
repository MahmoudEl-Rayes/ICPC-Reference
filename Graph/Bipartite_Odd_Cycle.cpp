// ============================================================================
// Bipartiteness Check & Odd Cycle Reconstruction (BFS 2-Coloring)
// ============================================================================
// When to use:
//   - Test whether an undirected graph is bipartite (contains NO odd cycle).
//   - Extract an explicit simple odd-cycle vertex sequence as a witness when
//     the graph is non-bipartite.
//   - For dynamic online bipartiteness queries as edges arrive, use
//     DSU_Bipartite.cpp instead.
//
// Complexities (V = vertices, E = edges):
//   - CheckOddCycle: O(V + E)
//   - FindOddCycle:  O(V + E)
//   - Space:         O(V)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]` (`adj` must have size >= `n + 1`).
//   - Requires an UNDIRECTED graph (each edge `(u, v)` present in both
//     `adj[u]` and `adj[v]`).
//   - Self-loop `(u, u)` is a valid odd cycle of length 1: `CheckOddCycle`
//     returns `true` and `FindOddCycle` returns `{u}`.
//   - Parallel edges do not affect 2-coloring and never cause false positives.
//   - Safe for `n == 0`, disconnected graphs, and out-of-bounds neighbors.
// ============================================================================

// Problem: Determine whether a 1-based undirected graph on `1..n` contains
//          an odd cycle (equivalently, is NOT bipartite).
// Idea: Run BFS 2-coloring from every unvisited vertex. If any edge `(u, v)`
//       connects two vertices of the same color, an odd cycle exists.
// Traps: 1-based undirected adjacency list `adj` of size `n + 1`.
// Complexity: Time O(V + E), Space O(V).
bool CheckOddCycle(int n, const vector<vector<int>> &adj) {
    vector<int> color(n + 1, -1); // -1 = unvisited, 0/1 = colors

    for (int start = 1; start <= n; ++start) {
        if (color[start] == -1) {
            queue<int> q;
            q.push(start);
            color[start] = 0;

            while (!q.empty()) {
                int u = q.front();
                q.pop();

                for (int v : adj[u]) {
                    if (color[v] == -1) {
                        color[v] = 1 - color[u];
                        q.push(v);
                    } else if (color[v] == color[u]) {
                        return true; // Same-color edge -> odd cycle exists
                    }
                }
            }
        }
    }
    return false; // No odd cycle (graph is bipartite)
}

// Problem: Find and return the ordered vertices of a simple odd cycle in a
//          1-based undirected graph, or `{}` if the graph is bipartite.
// Idea: Run BFS 2-coloring while recording `parent[v] = u`. Upon encountering
//       a same-color edge `(u, v)`, trace both `u` and `v` back to their BFS
//       root to find their Lowest Common Ancestor (`lca`). Concatenating
//       `u -> ... -> lca` and `lca -> ... -> v` forms a guaranteed simple odd
//       cycle (since `u` and `v` have equal BFS depth when `color[u] == color[v]`).
// Traps: For a self-loop `(u, u)`, returns `{u}` (odd cycle of length 1).
//        Returns `{}` if the graph is bipartite.
// Complexity: Time O(V + E), Space O(V).
vector<int> FindOddCycle(int n, const vector<vector<int>> &adj) {
    vector<int> color(n + 1, -1);
    vector<int> parent(n + 1, -1);

    for (int start = 1; start <= n; ++start) {
        if (color[start] == -1) {
            queue<int> q;
            q.push(start);
            color[start] = 0;

            while (!q.empty()) {
                int u = q.front();
                q.pop();

                for (int v : adj[u]) {
                    if (color[v] == -1) {
                        color[v] = 1 - color[u];
                        parent[v] = u;
                        q.push(v);
                    } else if (color[v] == color[u]) {
                        // Odd cycle detected: trace u and v to BFS root
                        vector<int> path_u, path_v;

                        int curr = u;
                        while (curr != -1) {
                            path_u.push_back(curr);
                            curr = parent[curr];
                        }

                        curr = v;
                        while (curr != -1) {
                            path_v.push_back(curr);
                            curr = parent[curr];
                        }

                        reverse(path_u.begin(), path_u.end());
                        reverse(path_v.begin(), path_v.end());

                        // Find Lowest Common Ancestor (LCA) in BFS tree
                        int lca = -1;
                        int i = 0;
                        int len_u = (int)path_u.size();
                        int len_v = (int)path_v.size();
                        while (i < len_u && i < len_v && path_u[i] == path_v[i]) {
                            lca = path_u[i];
                            i++;
                        }

                        // Assemble simple odd cycle: u -> ... -> lca -> ... -> v
                        vector<int> cycle;
                        curr = u;
                        while (curr != lca) {
                            cycle.push_back(curr);
                            curr = parent[curr];
                        }
                        cycle.push_back(lca);

                        for (int j = i; j < len_v; ++j) {
                            cycle.push_back(path_v[j]);
                        }

                        return cycle;
                    }
                }
            }
        }
    }

    return {}; // Bipartite (no odd cycle)
}

int main() {
    // 5-cycle 1-2-3-4-5-1 (plus isolated node 6)
    int n = 6;
    vector<vector<int>> adj(n + 1);
    vector<pair<int, int>> edges = {{1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 1}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    cout << "Has odd cycle: " << (CheckOddCycle(n, adj) ? "YES" : "NO") << "\n";
    vector<int> cyc = FindOddCycle(n, adj);
    cout << "Odd cycle witness (len " << cyc.size() << "):";
    for (int x : cyc) cout << " " << x;
    cout << "\n";
    return 0;
}
