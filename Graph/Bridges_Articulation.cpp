// ============================================================================
// Tarjan's Articulation Points (Cut Vertices) & Bridges (Cut Edges)
// ============================================================================
// When to use:
//   - Find all critical vertices (articulation points) and critical edges
//     (bridges) whose removal increases the number of connected components in
//     an UNDIRECTED graph.
//   - 2-Edge-Connected Components (Bridge Tree): remove all `bridges` and
//     group remaining components.
//   - Strong Orientation (Robbins' Theorem): an undirected graph can be
//     oriented to be strongly connected iff it is connected and has 0 bridges.
//   - For ONLINE edge additions maintaining bridge count, use Online_Bridges.cpp.
//
// Complexities (V = vertices, E = edges):
//   - get_articulation_and_bridges: O(V + E)
//   - Space:                        O(V + E)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]`.
//   - PARALLEL EDGES TRAP: Stores `{to, edge_id}` in `adj` and tracks
//     `parent_edge_id` instead of parent vertex `p`, so parallel edges between
//     `(u, v)` are NEVER falsely flagged as bridges.
//   - Self-loops `(u, u)` are safely ignored (never a bridge or cut vertex).
//   - Safe for `n == 0`, disconnected graphs, and multiple test cases.
// ============================================================================

vector<vector<pair<int, int>>> adj; // {neighbor, edge_id}, 1-based [1..n]
vector<int> dfn, low;
vector<bool> is_art;
vector<pair<int, int>> bridges;
int timer_art, edge_cnt;

// Problem: Reset the undirected multigraph adjacency list for `n` vertices.
// Idea: Resize `adj` to `n + 1` and zero `edge_cnt` so every edge gets a
//       unique ID for parallel-edge-safe Tarjan DFS.
// Traps: Call before each test case.
// Complexity: Time O(V), Space O(V).
void init_graph(int n) {
    edge_cnt = 0;
    adj.assign(n + 1, {});
}

// Problem: Add an undirected edge `(u, v)` with a unique edge ID.
// Idea: Assign `id = edge_cnt++` and push `{v, id}` to `adj[u]` (and `{u, id}`
//       to `adj[v]` when `u != v`).
// Traps: Self-loops are stored once on `adj[u]` and never trigger bridges or
//        cut vertices.
// Complexity: Time O(1), Space O(1).
void add_edge(int u, int v) {
    int id = edge_cnt++;
    adj[u].push_back({v, id});
    if (u != v) adj[v].push_back({u, id});
}

// Problem: Tarjan DFS step detecting bridges and articulation points in an
//          undirected multigraph.
// Idea: Track discovery time `dfn[u]` and lowest reachable discovery time
//       `low[u]`. Skip ONLY the incoming tree edge (`id == parent_edge_id`).
//       - Bridge: `low[v] > dfn[u]` (no back-edge from `v`'s subtree to `u` or above).
//       - Articulation point: `low[v] >= dfn[u]` for non-root `u`, or
//         `children > 1` for DFS root (`parent_edge_id == -1`).
// Traps: Never skip by `v == parent_vertex` if parallel edges may exist; always
//        skip by `id == parent_edge_id`.
// Complexity: Time O(V + E), Space O(V).
void dfs_art(int u, int parent_edge_id) {
    dfn[u] = low[u] = ++timer_art;
    int children = 0;

    for (auto &e : adj[u]) {
        int v = e.first;
        int id = e.second;
        if (id == parent_edge_id) continue;

        if (!dfn[v]) {
            children++;
            dfs_art(v, id);

            // Update low of u from the subtree of v
            low[u] = min(low[u], low[v]);

            // Bridge condition
            if (low[v] > dfn[u]) {
                bridges.push_back({u, v});
            }
            // Articulation point condition for non-root nodes
            if (parent_edge_id != -1 && low[v] >= dfn[u]) {
                is_art[u] = true;
            }
        } else {
            // Back-edge (or parallel edge to parent): update low using dfn[v]
            low[u] = min(low[u], dfn[v]);
        }
    }

    // DFS root is an articulation point iff it has > 1 DFS tree child
    if (parent_edge_id == -1 && children > 1) {
        is_art[u] = true;
    }
}

// Problem: Compute all articulation points (`is_art`) and bridges (`bridges`)
//          across all connected components of `1..n`.
// Idea: Reset global state and invoke `dfs_art(i, -1)` from every unvisited node.
// Traps: Call `init_graph(n)` and `add_edge` before running.
// Complexity: Time O(V + E), Space O(V).
void get_articulation_and_bridges(int n) {
    timer_art = 0;
    bridges.clear();
    dfn.assign(n + 1, 0);
    low.assign(n + 1, 0);
    is_art.assign(n + 1, false);

    for (int i = 1; i <= n; i++) {
        if (!dfn[i]) {
            dfs_art(i, -1);
        }
    }
}

int main() {
    // 1 == 2 (parallel edge, NOT a bridge), 2 -- 3 (bridge), 3 -- 4 -- 5 -- 3 (cycle)
    int n = 5;
    init_graph(n);
    add_edge(1, 2);
    add_edge(1, 2); // Parallel edge cancels bridge (1, 2)
    add_edge(2, 3); // Bridge
    add_edge(3, 4);
    add_edge(4, 5);
    add_edge(5, 3);
    add_edge(3, 3); // Self-loop (ignored safely)

    get_articulation_and_bridges(n);

    cout << "Articulation points:";
    for (int i = 1; i <= n; i++) {
        if (is_art[i]) cout << " " << i;
    }
    cout << "\nBridges:";
    for (auto &b : bridges) {
        cout << " (" << b.first << "," << b.second << ")";
    }
    cout << "\n";
    return 0;
}
