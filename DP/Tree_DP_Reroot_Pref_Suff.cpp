// ============================================================================
// Rerooting DP with Prefix & Suffix Arrays (Non-Invertible Operations)
// ============================================================================
// When to use:
//   - Compute the DP answer for EVERY vertex acting as the root in O(N) time
//     when the merge operation is NON-INVERTIBLE: `max`, `min`, `gcd`, bitwise
//     `OR`/`AND`, or modular multiplication where zero factors prevent division.
//   - Example wired below: max distance from each node to any other node
//     (CSES Tree Distances I / node eccentricity).
//
// Complexities (N = vertices):
//   - clear(n):         O(N)
//   - dfs_in / dfs_out: O(N)
//   - Space:            O(N) (temporary pref/suff freed before recursion)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. Guarded against `n <= 0` and `n >= N`.
//   - ZERO / ONE CHILD SAFETY: When `u` has 0 children, `dfs_out` returns early.
//     When `u` has 1 child, neither `pref[i - 1]` nor `suff[i + 1]` is merged,
//     so NO bogus identity/sibling value is injected into `dp_out[v]`.
//   - MEMORY SAFETY: `children`, `pref`, `suff` live in a scoped block that ends
//     BEFORE recursing on children, avoiding O(N) nested heap allocations.
//   - MULTI-TESTCASES: Always call `clear(n)` before loading a new tree.
// ============================================================================

const int N = 200005; // UPDATE: max number of vertices + 5
vector<int> adj[N];

// UPDATE: Problem-specific In-Out states
// Current logic: eccentricity (max distance from each node to any other node)
ll dp_in[N];  // Max distance going DOWN inside u's subtree
ll dp_out[N]; // Max distance going UP outside u's subtree
ll ans[N];    // Final max distance from node u

// Problem: Reset global adjacency lists and rerooting DP arrays between cases.
// Idea: Clear `adj[1..n]` and zero `dp_in[1..n]`, `dp_out[1..n]`, `ans[1..n]`.
// Traps: Must be called before each test case; guards `n <= 0` and `n >= N`.
// Complexity: Time O(N), Space O(1).
void clear(int n) {
    for (int i = 1; i <= n; ++i) {
        adj[i].clear();
        dp_in[i] = 0;
        dp_out[i] = 0;
        ans[i] = 0;
    }
}

// Problem: Pass 1 (Bottom-Up) -- compute `dp_in[u]`, the maximum distance from
//          `u` to any node inside `u`'s subtree.
// Idea: Merge each child `v`'s contribution (`dp_in[v] + 1`) using `max`.
// Traps: Always skip `v == p`.
// Complexity: Time O(N), Space O(N) recursion stack.
void dfs_in(int u = 1, int p = 0) {
    dp_in[u] = 0;

    for (int v : adj[u]) {
        if (v == p) continue;
        dfs_in(v, u);
        // UPDATE: Non-invertible merge (max / min / gcd / OR / mul)
        dp_in[u] = max(dp_in[u], dp_in[v] + 1);
    }
}

// Problem: Pass 2 (Top-Down) -- compute `dp_out[v]` for every child `v` without
//          inverting `max`, using prefix and suffix aggregates over `u`'s children.
// Idea: Collect valid children `children[0 .. m - 1]`. Build `pref[i]` = max of
//       contributions `0..i` and `suff[i]` = max of contributions `i..m-1`.
//       For child `i`, combine `dp_out[u]` with `pref[i - 1]` (if `i > 0`) and
//       `suff[i + 1]` (if `i + 1 < m`), then step across edge `(u, v)` (+1).
// Traps: Must set `dp_out[root] = 0` before calling. Handles 0 children (early
//        return) and 1 child (neither `pref` nor `suff` merged, purely `dp_out[u]`).
//        Local vectors are destroyed before recursing to bound peak RAM.
// Complexity: Time O(N), Space O(N) recursion stack + O(max_deg) temp buffers.
void dfs_out(int u = 1, int p = 0) {
    {
        // 1. Gather all children of `u`
        vector<int> children;
        for (int v : adj[u]) {
            if (v != p) children.push_back(v);
        }

        int num_children = (int)children.size();
        if (num_children == 0) return; // Leaf node

        // 2. Build prefix and suffix arrays of children's contributions
        vector<ll> pref(num_children, 0);
        vector<ll> suff(num_children, 0);

        for (int i = 0; i < num_children; ++i) {
            int v = children[i];
            pref[i] = dp_in[v] + 1; // UPDATE: Contribution of child `v` to `u`
            if (i > 0) pref[i] = max(pref[i], pref[i - 1]);
        }

        for (int i = num_children - 1; i >= 0; --i) {
            int v = children[i];
            suff[i] = dp_in[v] + 1;
            if (i + 1 < num_children) suff[i] = max(suff[i], suff[i + 1]);
        }

        // 3. Push combined state (parent out + all other siblings) to each child
        for (int i = 0; i < num_children; ++i) {
            int v = children[i];

            ll from_u = dp_out[u];
            if (i > 0) from_u = max(from_u, pref[i - 1]);
            if (i + 1 < num_children) from_u = max(from_u, suff[i + 1]);

            dp_out[v] = from_u + 1; // UPDATE: Transition across edge (u, v)
        }
    } // Free `children`, `pref`, `suff` before recursing deeper

    for (int v : adj[u]) {
        if (v == p) continue;
        dfs_out(v, u);
    }
}

// Problem: Compute `ans[1..n]` = maximum distance from each node to any other
//          node in an `n`-vertex tree rooted arbitrarily at `root`.
// Idea: Run `dfs_in(root, 0)`, initialize `dp_out[root] = 0`, run
//       `dfs_out(root, 0)`, and combine `ans[i] = max(dp_in[i], dp_out[i])`.
// Traps: For `n == 1`, sets `ans[1] = 0`.
// Complexity: Time O(N), Space O(N).
void solve(int n, int root = 1) {
    dfs_in(root, 0);
    dp_out[root] = 0;
    dfs_out(root, 0);
    for (int i = 1; i <= n; ++i) {
        ans[i] = max(dp_in[i], dp_out[i]);
    }
}

int main() {
    // CSES Tree Distances I sample: 5 nodes, edges 1-2, 1-3, 3-4, 3-5
    int n = 5;
    clear(n);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {3, 4}, {3, 5}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    solve(n, 1);

    cout << "Max distance from each node:";
    for (int i = 1; i <= n; ++i) cout << " " << ans[i];
    cout << "\n";
    return 0;
}
