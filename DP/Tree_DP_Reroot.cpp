// ============================================================================
// Rerooting DP (In-Out DP for Invertible Operations)
// ============================================================================
// When to use:
//   - Compute the DP answer for EVERY vertex acting as the root in O(N) total
//     time when a child's contribution can be inverted/subtracted from parent
//     (e.g., sum of distances to all other nodes: CSES Tree Distances II).
//   - If the merge operation is NON-INVERTIBLE (max, min, gcd, bitwise OR/AND,
//     or product mod M where zeros exist), use Tree_DP_Reroot_Pref_Suff.cpp!
//
// Complexities (N = vertices):
//   - clear(n):          O(N)
//   - dfs_in / dfs_out:  O(N)
//   - Space:             O(N)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..N]`. Guarded against `N <= 0` and `N >= MAXN`.
//   - EXCLUSION STEP: In `dfs_out`, when moving from `u` to child `v`, ALWAYS
//     remove `v`'s exact contribution from `in[u]` BEFORE pushing down to `v`.
//   - CONNECTED TREE: Formula `N - sub_sz[v]` assumes the input is a single
//     connected tree of `N` vertices.
//   - OVERFLOW: Sum of distances on a line tree of N = 2e5 reaches ~2e10, so
//     `in`, `out`, `ans` MUST be `ll`.
//   - MULTI-TESTCASES: Always call `clear(n)` before loading a new tree.
// ============================================================================

const int MAXN = 200005; // UPDATE: max number of vertices + 5
vector<int> adj[MAXN];

// UPDATE: Problem-specific In-Out states
// Current logic: sum of distances from each node to all other nodes
ll in[MAXN];     // Sum of distances to nodes INSIDE u's subtree
ll out[MAXN];    // Sum of distances to nodes OUTSIDE u's subtree
ll sub_sz[MAXN]; // Number of nodes in u's subtree
ll ans[MAXN];    // Final answer when u is the root
int N;

// Problem: Reset global tree adjacency list, vertex count `N`, and DP arrays
//          between test cases.
// Idea: Set `N = n` and clear `adj[1..n]`, `in`, `out`, `sub_sz`, `ans`.
// Traps: Must be called before each test case; guards `n <= 0` and `n >= MAXN`.
// Complexity: Time O(N), Space O(1).
void clear(int n) {
    N = n;
    for (int i = 1; i <= n; ++i) {
        adj[i].clear();
        in[i] = 0;
        out[i] = 0;
        sub_sz[i] = 0;
        ans[i] = 0;
    }
}

// Problem: Pass 1 (Bottom-Up) -- compute subtree sizes `sub_sz[u]` and inside
//          distance sums `in[u]` relative to an arbitrary fixed root.
// Idea: Each edge `(u, v)` adds `1` to the distance of all `sub_sz[v]` nodes
//       inside `v`'s subtree, so `in[u] += in[v] + sub_sz[v]`.
// Traps: Always skip parent `v == p`.
// Complexity: Time O(N), Space O(N) recursion stack.
void dfs_in(int u, int p = 0) {
    sub_sz[u] = 1;
    in[u] = 0;

    for (int v : adj[u]) {
        if (v == p) continue;
        dfs_in(v, u);

        // UPDATE: Subtree merge logic
        sub_sz[u] += sub_sz[v];
        in[u] += in[v] + sub_sz[v];
    }
}

// Problem: Pass 2 (Top-Down) -- propagate outside contributions `out[v]` to
//          each child `v` and record final all-roots answers `ans[u]`.
// Idea: Exclude `v`'s subtree from `in[u]`, combine with `out[u]`, and shift
//       all `N - sub_sz[v]` outside nodes by +1 across edge `(u, v)`.
// Traps: Must set `out[root] = 0` before calling `dfs_out(root, 0)`. Only valid
//        for invertible merges; for max/min/gcd use prefix-suffix rerooting.
// Complexity: Time O(N), Space O(N) recursion stack.
void dfs_out(int u, int p = 0) {
    // Combine inside and outside contributions for `u`
    ans[u] = in[u] + out[u];

    for (int v : adj[u]) {
        if (v == p) continue;

        // 1. UPDATE: Exclude 'v's contribution from 'u's in-state
        ll in_u_without_v = in[u] - (in[v] + sub_sz[v]);
        ll sz_u_without_v = N - sub_sz[v];

        // 2. Push outside contribution down across edge (u, v)
        out[v] = out[u] + in_u_without_v + sz_u_without_v;

        // 3. Propagate down to child
        dfs_out(v, u);
    }
}

// Problem: Run both passes of rerooting DP on the current `N`-node tree.
// Idea: Fix `root` (default 1), compute `dfs_in`, set `out[root] = 0`, then
//       compute `dfs_out` to fill `ans[1..N]`.
// Traps: For `N == 1`, produces `ans[1] = 0`.
// Complexity: Time O(N), Space O(N).
void solve_rerooting(int root = 1) {
    dfs_in(root, 0);
    out[root] = 0;
    dfs_out(root, 0);
}

int main() {
    // CSES Tree Distances II sample: 5 nodes, edges 1-2, 1-3, 3-4, 3-5
    int n = 5;
    clear(n);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {3, 4}, {3, 5}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    solve_rerooting(1);

    cout << "Sum of distances for each root:";
    for (int i = 1; i <= n; ++i) cout << " " << ans[i];
    cout << "\n";
    return 0;
}
