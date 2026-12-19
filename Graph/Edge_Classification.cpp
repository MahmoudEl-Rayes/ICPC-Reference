// ============================================================================
// DFS Edge Classification (Directed Graphs)
// ============================================================================
// When to use:
//   - Classify every directed edge `u -> v` into Tree, Back, Forward, or Cross
//     edges using DFS entry (`start_time`) and exit (`finish_time`) timestamps.
//   - Directed cycle detection: a directed graph has a cycle iff at least one
//     Back Edge exists (including self-loops `u -> u`).
//   - Control-flow / DFS-tree structural analysis (ancestor/descendant checks).
//
// Complexities (V = vertices, E = edges):
//   - edge_classification: O(V + E)
//   - Space:               O(V + E)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]` (`adj` must have size >= `n + 1`).
//   - STRICTLY FOR DIRECTED GRAPHS: in undirected graphs, Forward and Cross
//     edges do not exist; use Bridges_Articulation.cpp or parent-edge DFS.
//   - Self-loop `u -> u` has `finish_time[u] == -1` while exploring `u`, so it
//     is classified as a Back Edge (cycle of length 1).
//   - Parallel edges `u -> v`: if the first copy is a Tree Edge, extra copies
//     see `finish_time[v] != -1` with `start_time[u] < start_time[v]` and are
//     classified as Forward Edges.
//   - Safe for `n == 0`, disconnected graphs, and multiple test cases.
// ============================================================================

vector<vector<int>> adj; // Populate 1-based directed graph [1..n] before calling
vector<int> start_time, finish_time;
vector<pair<int, int>> tree_edges, back_edges, forward_edges, cross_edges;
int timer_edge;

// Problem: Run DFS from `u` in a directed graph and classify every outgoing
//          edge `u -> v` into Tree, Back, Forward, or Cross.
// Idea: Stamp `start_time[u]` on entry and `finish_time[u]` on exit:
//       - `start_time[v] == -1`: Tree Edge (unvisited).
//       - `finish_time[v] == -1`: Back Edge (`v` is active ancestor -> cycle).
//       - `start_time[u] < start_time[v]`: Forward Edge (`v` is finished descendant).
//       - `start_time[u] > start_time[v]`: Cross Edge (`v` finished in another branch).
// Traps: Edge classes depend on the DFS traversal order, except that
//        `back_edges.empty()` is invariant (true iff the graph is a DAG).
// Complexity: Time O(V + E), Space O(V + E).
void dfs_edge(int u) {
    start_time[u] = timer_edge++;

    for (int v : adj[u]) {
        if (start_time[v] == -1) {
            // 1. Tree Edge: visiting v for the first time
            tree_edges.push_back({u, v});
            dfs_edge(v);
        } else if (finish_time[v] == -1) {
            // 2. Back Edge: v is an active ancestor (directed cycle exists)
            back_edges.push_back({u, v});
        } else if (start_time[u] < start_time[v]) {
            // 3. Forward Edge: v is an already-finished descendant of u
            forward_edges.push_back({u, v});
        } else {
            // 4. Cross Edge: v started and finished before u started
            cross_edges.push_back({u, v});
        }
    }

    finish_time[u] = timer_edge++;
}

// Problem: Classify all edges in a 1-based directed graph on vertices `1..n`.
// Idea: Reset timestamps and result lists, then launch `dfs_edge` from every
//       unvisited vertex so disconnected components are fully covered.
// Traps: Populate 1-based `adj` of size `n + 1` before calling.
// Complexity: Time O(V + E), Space O(V + E).
void edge_classification(int n) {
    timer_edge = 0;
    tree_edges.clear();
    back_edges.clear();
    forward_edges.clear();
    cross_edges.clear();

    start_time.assign(n + 1, -1);
    finish_time.assign(n + 1, -1);

    for (int i = 1; i <= n; i++) {
        if (start_time[i] == -1) {
            dfs_edge(i);
        }
    }
}

int main() {
    // Directed graph exhibiting all 4 edge types:
    // Tree: (1,2), (2,3), (1,4) | Back: (3,1) | Forward: (1,3) | Cross: (4,2)
    int n = 4;
    adj.assign(n + 1, {});
    adj[1] = {2, 3, 4};
    adj[2] = {3};
    adj[3] = {1};
    adj[4] = {2};

    edge_classification(n);

    cout << "Tree: " << tree_edges.size()
         << ", Back: " << back_edges.size()
         << ", Forward: " << forward_edges.size()
         << ", Cross: " << cross_edges.size() << "\n";
    cout << "Has directed cycle: " << (!back_edges.empty() ? "YES" : "NO") << "\n";
    return 0;
}
