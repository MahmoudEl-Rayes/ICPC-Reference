// ============================================================================
// Eulerian Path & Circuit (Directed Graph - Iterative Hierholzer)
// ============================================================================
// When to use:
//   - Find a trail visiting EVERY directed edge exactly once (Eulerian Path
//     or Circuit). Do NOT confuse with Hamiltonian path (every vertex once).
//   - Classic reductions:
//       1. Word Chaining: 26 letters [0..25] as vertices, each word as a
//          directed edge `first_char -> last_char`.
//       2. De Bruijn Sequence (shortest string with all K-length substrings):
//          (K-1)-length prefixes as vertices, transitions as directed edges.
//       3. Lexicographically Smallest Path: sort every `adj[i]` in ascending
//          order BEFORE calling `get_path()`.
//   - Undirected graph adaptation: this template is DIRECTED ONLY. For
//     undirected graphs, store `{neighbor, edge_id}` in `adj`, maintain a
//     `vector<int> used(edges_count, 0)` array so no edge is traversed twice,
//     and check that 0 or 2 vertices have odd degree.
//
// Complexities (V = vertices, E = edges):
//   - add_edge: O(1)
//   - get_path: O(V + E) (iterative stack; zero recursion stack overflow)
//   - Space:    O(V + E)
//
// Indexing & Traps:
//   - 0-BASED indexing `[0..n-1]`.
//   - Existence rules (directed):
//       * Circuit: every vertex has `in[i] == out[i]` (`path.front() == path.back()`).
//       * Open Path: exactly one start with `out - in == 1`, one end with
//         `in - out == 1`, and all other vertices have `in == out`.
//       * Connectivity: all edges must lie in ONE weakly connected component
//         (checked at the end via `(int)path.size() == edges_count + 1`).
//   - Isolated vertices (in == out == 0) are allowed and simply skipped.
//   - Multi-edges and self-loops (`u -> u`) are handled natively.
//   - Returns empty vector `{}` if `edges_count == 0`, degrees are invalid, or
//     edges split across disconnected components.
//   - If a problem specifically demands a CIRCUIT (not an open path), verify
//     `!path.empty() && path.front() == path.back()`.
// ============================================================================

// Problem: Find an Eulerian Path or Circuit visiting every directed edge of a
//          0-based multigraph exactly once, or return `{}` if none exists.
// Idea: Validate in/out degree balance to locate the unique start vertex (or
//       the smallest vertex with `out[i] > 0` for a circuit). Run iterative
//       Hierholzer's algorithm using per-vertex pointer `head[u]`, pushing
//       dead-end vertices onto `path`, then reverse `path` and verify all
//       `edges_count` edges were traversed (`(int)path.size() == edges_count + 1`).
// Traps: `head` is reset at the start of `get_path()`, so repeated calls are
//        safe. Returns `{}` when `edges_count == 0`.
// Complexity: Time O(V + E), Space O(V + E).
struct EulerDirected {
    int n;
    int edges_count;
    vector<vector<int>> adj;
    vector<int> in, out;
    vector<int> head; // Next unused edge index per vertex

    EulerDirected(int n = 0)
        : n(n), edges_count(0), adj(n), in(n, 0), out(n, 0), head(n, 0) {}

    void add_edge(int u, int v) {
        adj[u].push_back(v);
        out[u]++;
        in[v]++;
        edges_count++;
    }

    // Returns the sequence of vertices in the Eulerian Path/Circuit.
    // Returns an empty vector if no Eulerian Path exists (or edges_count == 0).
    vector<int> get_path() {
        if (edges_count == 0) return {};

        int start_node = -1;
        int start_c = 0, end_c = 0;

        // 1. Degree Check (Validates Mathematical Existence)
        for (int i = 0; i < n; i++) {
            if (out[i] - in[i] == 1) {
                start_node = i;
                start_c++;
            } else if (in[i] - out[i] == 1) {
                end_c++;
            } else if (in[i] != out[i]) {
                return {}; // Invalid degrees: impossible to form a path
            }
        }

        // There can be at most 1 distinct start and 1 distinct end (must match)
        if (start_c > 1 || end_c > 1 || start_c != end_c) return {};

        // If Eulerian Circuit (all in == out), start at smallest node with out > 0
        if (start_node == -1) {
            for (int i = 0; i < n; i++) {
                if (out[i] > 0) {
                    start_node = i;
                    break;
                }
            }
        }

        // Reset edge pointers so get_path() is safe to call multiple times
        fill(head.begin(), head.end(), 0);

        // 2. Iterative Hierholzer's Algorithm (Prevents Stack Overflow)
        vector<int> path;
        path.reserve(edges_count + 1);
        vector<int> st;
        st.push_back(start_node);

        while (!st.empty()) {
            int u = st.back();
            // If the current node still has outgoing edges, traverse them greedily
            if (head[u] < (int)adj[u].size()) {
                int v = adj[u][head[u]++];
                st.push_back(v);
            } else {
                // Dead end reached: backtrack and splice into the path
                path.push_back(u);
                st.pop_back();
            }
        }

        // 3. Connectivity Check (Fails if edges form disconnected islands)
        if ((int)path.size() != edges_count + 1) {
            return {};
        }

        // Hierholzer's builds the path in reverse order from the dead-ends
        reverse(path.begin(), path.end());
        return path;
    }
};

int main() {
    // Directed graph with self-loop (0 -> 0), multi-edge (1 -> 2 x2), isolated node 3
    EulerDirected euler(4);
    euler.add_edge(0, 0);
    euler.add_edge(0, 1);
    euler.add_edge(1, 2);
    euler.add_edge(2, 1);
    euler.add_edge(1, 2);

    // Optional: sort adjacency lists for lexicographically smallest path
    for (int i = 0; i < euler.n; i++) {
        sort(euler.adj[i].begin(), euler.adj[i].end());
    }

    vector<int> path = euler.get_path();
    if (path.empty()) {
        cout << "No Eulerian Path\n";
    } else {
        cout << "Eulerian Path:";
        for (int u : path) cout << " " << u;
        cout << "\n";
    }
    return 0;
}
