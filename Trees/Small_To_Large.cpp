// ============================================================================
// Small-to-Large Merging (Bottom-Up Subtree Merging)
// ============================================================================
// When to use:
//   - Answer subtree queries (distinct colors, frequencies) or count pairs /
//     paths across an LCA bottom-up without maintaining global frequency arrays.
//   - Simpler to code than Sack (DSU on Tree) at the cost of an extra log
//     factor when using `std::map`.
//
// Complexities (N = vertices):
//   - dfs_distinct / dfs_pairs: O(N log^2 N) with std::map
//                               (O(N log N) with custom-hash unordered_map)
//   - clear(n):                 O(N)
//   - Space:                    O(N) total across all maps
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. Guarded against `n <= 0` and `n >= N`.
//   - SIZE CHECK: NEVER swap unconditionally (`swap(mp[node], mp[ch])`). ALWAYS
//     check `if (mp[node].size() < mp[ch].size())` to guarantee O(N log^2 N).
//   - HASH COLLISION TLE: NEVER use default `std::unordered_map` in CP (hackable
//     to O(N^2)). Use `std::map` or `unordered_map` with a randomized custom hash.
//   - LCA PAIR COUNTING: ALWAYS count valid pairs across `node` BEFORE merging
//     `mp[ch]` into `mp[node]`.
//   - MULTI-TESTCASES: `mp[root]` stays non-empty after DFS and `total_pairs`
//     is global; ALWAYS call `clear(n)` between test cases.
// ============================================================================

const int N = 200005; // UPDATE: max number of vertices + 5
vector<int> adj[N];
int c[N], ans[N];
map<int, int> mp[N];
ll total_pairs = 0;

// Problem: Reset global adjacency lists, maps, answers, and pair counter
//          between test cases.
// Idea: Clear `adj[1..n]` and `mp[1..n]` in O(N) total time and zero out
//       `ans[1..n]` and `total_pairs`.
// Traps: Must be called before each test case; guards `n <= 0` and `n >= N`.
// Complexity: Time O(N), Space O(1).
void clear(int n) {
    total_pairs = 0;
    for (int i = 1; i <= n; i++) {
        adj[i].clear();
        mp[i].clear();
        ans[i] = 0;
    }
}

// ============================================================================
// TEMPLATE 1: Subtree Distinct Elements & Frequencies
// ============================================================================
// Problem: For every vertex `u` in a rooted tree with colors `c[1..n]`, compute
//          the number of distinct colors `ans[u]` in `u`'s subtree.
// Idea: Maintain `mp[node][col]` = frequency of `col` in `node`'s subtree.
//       Always swap the smaller child map into the larger parent map, merge the
//       smaller map's entries, and clear the child map immediately to save RAM.
// Traps: Ensure `mp[1..n]` is empty before calling on a new tree. `mp[root]`
//        remains populated after DFS finishes.
// Complexity: Time O(N log^2 N), Space O(N).
void dfs_distinct(int node = 1, int par = 0) {
    mp[node][c[node]]++; // Base case: add node's own color

    for (int ch : adj[node]) {
        if (ch == par) continue;
        dfs_distinct(ch, node);

        // ALWAYS swap the smaller container into the larger container
        if (mp[node].size() < mp[ch].size()) {
            swap(mp[node], mp[ch]);
        }

        // Merge light child into the heavy parent
        for (auto &[col, freq] : mp[ch]) {
            mp[node][col] += freq;
        }
        mp[ch].clear(); // Free memory to avoid MLE on tight constraints
    }

    ans[node] = (int)mp[node].size();
}

// ============================================================================
// TEMPLATE 2: Counting Pairs/Paths Across LCA
// ============================================================================
// Problem: Count unordered simple paths (u, v) with `u != v` and `c[u] == c[v]`
//          such that NO internal vertex strictly between `u` and `v` has color
//          `c[u]` (e.g., CF 1923E "Count Paths").
// Idea: `mp[u][col]` stores the count of vertices `w` in `u`'s subtree with
//       color `col` that have no blocking vertex of color `col` on the path
//       up to `u`. Before merging each child `ch`, cross-multiply frequencies
//       for all `col != c[node]` (paths whose LCA is `node`). After merging all
//       children, pair `node` with every exposed descendant of color `c[node]`
//       and set `mp[node][c[node]] = 1` so `node` blocks deeper matches upward.
// Traps: Always count cross-child pairs BEFORE merging `mp[ch]` into `mp[node]`.
//        Reset `total_pairs = 0` and clear `mp[1..n]` before calling.
//        To count ALL same-color pairs regardless of internal colors, remove
//        the `col != c[node]` check and use `mp[node][c[node]]++` at the end.
// Complexity: Time O(N log^2 N), Space O(N).
void dfs_pairs(int node = 1, int par = 0) {
    for (int ch : adj[node]) {
        if (ch == par) continue;
        dfs_pairs(ch, node);

        if (mp[node].size() < mp[ch].size()) {
            swap(mp[node], mp[ch]);
        }

        // 1. COUNT pairs passing through `node` as LCA BEFORE merging
        for (auto &[col, freq] : mp[ch]) {
            if (col != c[node] && mp[node].count(col)) {
                total_pairs += 1LL * freq * mp[node][col];
            }
        }

        // 2. MERGE the child into the parent AFTER counting
        for (auto &[col, freq] : mp[ch]) {
            mp[node][col] += freq;
        }
        mp[ch].clear();
    }

    // Include the node itself as an endpoint, then block deeper same-color nodes
    if (mp[node].count(c[node])) total_pairs += mp[node][c[node]];
    mp[node][c[node]] = 1;
}

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5
    // Colors: c[1]=1, c[2]=2, c[3]=1, c[4]=1, c[5]=2
    int n = 5;
    clear(n);
    int colors[6] = {0, 1, 2, 1, 1, 2};
    for (int i = 1; i <= n; i++) c[i] = colors[i];

    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    // Template 1: Subtree distinct color counts
    dfs_distinct(1, 0);
    cout << "Subtree distinct counts:";
    for (int i = 1; i <= n; i++) cout << " " << ans[i];
    cout << "\n";

    // Template 2: Valid same-color paths with no same-color internal node
    // Clear maps and pair counter before reusing on the same tree
    for (int i = 1; i <= n; i++) mp[i].clear();
    total_pairs = 0;
    dfs_pairs(1, 0);
    // Valid paths: (1,3), (1,4), (2,5) => 3 (note: (3,4) passes through 1 of color 1)
    cout << "Valid paths across LCA: " << total_pairs << "\n";
    return 0;
}
