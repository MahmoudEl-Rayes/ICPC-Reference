// ============================================================================
// Standard DP on Trees (Bottom-Up / Subtree DP)
// ============================================================================
// When to use:
//   - Answer for each node `u` depends ONLY on vertices inside `u`'s subtree
//     (e.g., subtree sizes, max depth, subtree sums, independent set on tree).
//   - If answers depend on BOTH inside and outside the subtree (all-roots),
//     use Tree_DP_Reroot.cpp (invertible) or Tree_DP_Reroot_Pref_Suff.cpp.
//
// Complexities (N = vertices):
//   - clear(n):         O(N)
//   - dfs / solve:      O(N)
//   - Space:            O(N) for adjacency list, DP arrays, and call stack
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. Guarded against `n <= 0` and `n >= MAXN`.
//   - Parent Check: ALWAYS skip `if (v == p) continue;` to avoid cycles.
//   - Stack Depth: For N = 2e5 on a line tree, recursion depth reaches 2e5
//     (fine on CF/Linux judges with large stack; watch local Windows stack).
//   - Multi-Testcases: ALWAYS call `clear(n)` before reading a new tree.
//   - To adapt to another problem, edit Base Case and Merge Logic in `dfs`.
// ============================================================================

const int MAXN = 200005; // UPDATE: max number of vertices + 5
vector<int> adj[MAXN];

// UPDATE: Problem-specific subtree DP states
// Current logic: subtree size & max depth downward from each node
int sub_sz[MAXN];
int max_depth[MAXN];

// Problem: Reset global adjacency lists and subtree DP arrays between test cases.
// Idea: Clear `adj[1..n]` and zero `sub_sz[1..n]`, `max_depth[1..n]`.
// Traps: Must be called before each test case; guards `n <= 0` and `n >= MAXN`.
// Complexity: Time O(N), Space O(1).
void clear(int n) {
    for (int i = 1; i <= n; ++i) {
        adj[i].clear();
        sub_sz[i] = 0;
        max_depth[i] = 0;
    }
}

// Problem: Compute subtree size `sub_sz[u]` and maximum downward edge depth
//          `max_depth[u]` for every node `u` in the rooted tree.
// Idea: Post-order DFS: initialize base case for `u` (leaf values), recurse on
//       each child `v != p`, then merge `v`'s finished DP state into `u`.
// Traps: Always check `v == p` to avoid returning to parent.
// Complexity: Time O(N), Space O(N) recursion stack.
void dfs(int u, int p = 0) {
    // 1. Initialize base case for current node (leaf state)
    sub_sz[u] = 1;
    max_depth[u] = 0;

    for (int v : adj[u]) {
        if (v == p) continue; // Skip parent

        // 2. Compute child's subtree first (bottom-up)
        dfs(v, u);

        // 3. UPDATE: Merge child 'v' into parent 'u'
        sub_sz[u] += sub_sz[v];
        max_depth[u] = max(max_depth[u], max_depth[v] + 1);
    }
}

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5, 4-6
    int n = 6;
    clear(n);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}, {4, 6}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    dfs(1, 0);

    cout << "Subtree sizes:";
    for (int i = 1; i <= n; ++i) cout << " " << sub_sz[i];
    cout << "\nMax depths:   ";
    for (int i = 1; i <= n; ++i) cout << " " << max_depth[i];
    cout << "\n";
    return 0;
}
