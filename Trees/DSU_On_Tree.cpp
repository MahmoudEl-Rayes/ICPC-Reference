// ============================================================================
// DSU on Tree / Sack (Heavy-Light Offline Subtree Queries)
// ============================================================================
// When to use:
//   - Answer offline subtree queries using a SINGLE GLOBAL data structure
//     (array, SegTree, Fenwick, Binary Trie, bitmask) instead of merging per-node
//     maps (saves memory and removes an extra log factor over Small-to-Large).
//
// Sack Recipe Cheat Sheet (what to put inside `add()` and `dfs()`):
//   [Recipe A: Depth-Based Frequencies (wired as default below)]
//     Problem: How many nodes (or specific colors) exist at exact depth D
//              in the subtree of node u?
//     add():   freq[depth[node]] += d;
//     dfs():   for (auto &[target_dep, idx] : qq[node]) ans[idx] = freq[target_dep];
//
//   [Recipe B: SegTree / Fenwick Tree (Order Statistics)]
//     Problem: How many nodes in u's subtree have value > val[u]? (USACO Promote)
//     Pre-req: Coordinate-compress values into 1-based IDs `id[1..n]`.
//     add():   sg.set(id[node], d); // d is +1 or -1
//     dfs():   ans[node] = sg.get(id[node] + 1, N);
//
//   [Recipe C: Binary Trie (Max XOR in Subtree)]
//     Problem: Max XOR between X and any node's value inside u's subtree.
//     add():   if (d == 1) trie.insert(c[node]); else trie.erase(c[node]);
//     dfs():   for (auto &[target_val, idx] : qq[node])
//                  ans[idx] = trie.getMaxXor(target_val);
//
//   [Recipe D: Bitmasking (Palindromic Subtree / Depth Paths)]
//     Problem: Can chars at depth D in u's subtree be rearranged into a palindrome?
//     Logic:   At most ONE char may have odd frequency (popcount <= 1); XOR flips parity.
//     add():   int bit = s[node - 1] - 'a'; mask[depth[node]] ^= (1LL << bit);
//     dfs():   for (auto &[target_dep, idx] : qq[node])
//                  ans[idx] = (__builtin_popcountll(mask[target_dep]) <= 1);
//
// Complexities (N = vertices, Q = offline queries):
//   - pre + dfs (array/bitmask):       O(N log N + Q)
//   - pre + dfs (SegTree/BIT/Trie):    O(N log^2 N + Q log N)
//   - clear_sack / rollback:           O(N)
//   - Space:                           O(N)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. Guard `n <= 0 || n >= N` before calling.
//   - THE SKIP BUG: ALWAYS write `if (ch != par && ch != skip)` in `add()`.
//     Forgetting `ch != skip` double-counts the heavy child and ruins answers.
//   - MULTI-TESTCASE BUG: Global state is NOT cleared if `dfs(1, 1, true)` is
//     used. ALWAYS call `add(1, 1, 0, -1)` BEFORE `clear_sack(n)` (or call
//     `dfs(1, 1, false)` so the root rolls back automatically in O(N)).
//   - 0-BASED VS 1-BASED DEPTH: Watch `dep = 0` vs `dep = 1` in `pre()`.
//   - Custom root `r != 1`: pass `pre(r, r, 0)` and `dfs(r, r, true/false)`.
// ============================================================================

const int N = 200005; // UPDATE: max number of vertices + 5
vector<int> adj[N];
int sz[N], big[N], depth[N];
int c[N], ans[N];
vector<pair<int, int>> qq[N]; // {query_param, query_idx}
int freq[N]; // UPDATE: Global DS for Recipe A (count of nodes at each depth)

// Problem: Reset adjacency lists, offline query buckets, and tree metadata
//          between test cases.
// Idea: Clear `adj[1..n]` and `qq[1..n]` and zero `sz`, `big`, `depth` in O(N).
// Traps: If `dfs(1, 1, true)` ran previously, call `add(1, 1, 0, -1)` BEFORE
//        `clear_sack(n)` so global `freq[]` is rolled back while `adj` is intact.
//        Guards `n <= 0 || n >= N`.
// Complexity: Time O(N), Space O(1).
void clear_sack(int n) {
    for (int i = 1; i <= n; i++) {
        adj[i].clear();
        qq[i].clear();
        sz[i] = 0;
        big[i] = 0;
        depth[i] = 0;
    }
}

// ============================================================================
// 1. PRECOMPUTATION: Find Heavy Children
// ============================================================================
// Problem: Compute subtree sizes `sz[]`, depths `depth[]`, and the heavy child
//          `big[node]` (largest subtree) for every vertex in the rooted tree.
// Idea: Single DFS from root; pick child `ch` maximizing `sz[ch]` as `big[node]`.
// Traps: Leaves have `big[node] == 0`.
// Complexity: Time O(N), Space O(N) call stack.
void pre(int node = 1, int par = 1, int dep = 0) {
    sz[node] = 1;
    depth[node] = dep;
    big[node] = 0;

    for (int ch : adj[node]) {
        if (ch == par) continue;
        pre(ch, node, dep + 1);
        sz[node] += sz[ch];

        if (big[node] == 0 || sz[ch] > sz[big[node]]) {
            big[node] = ch; // Identify the heavy child
        }
    }
}

// ============================================================================
// 2. ADD/REMOVE FUNCTION: Modifies the Global Structure
// ============================================================================
// Problem: Insert (`d = +1`) or remove (`d = -1`) `node`'s subtree (excluding
//          the `skip` heavy child) into/from the global data structure.
// Idea: Update global state for `node`, then recurse on all children `ch` with
//       `ch != par && ch != skip`.
// Traps: NEVER omit `ch != skip` (double-counts heavy child). Pass `skip = 0`
//        when rolling back an entire subtree (`d = -1`).
// Complexity: Time O(subtree size without skip), Space O(tree height).
void add(int node, int par, int skip, int d) {
    // UPDATE: Modify global structure here (default: Recipe A - depth count)
    freq[depth[node]] += d;

    for (int ch : adj[node]) {
        if (ch != par && ch != skip) { // CRITICAL: NEVER traverse skip
            add(ch, node, skip, d);
        }
    }
}

// ============================================================================
// 3. MAIN SACK DFS
// ============================================================================
// Problem: Answer all offline subtree queries in `qq[1..n]` in O(N log N)
//          total updates using one shared global data structure.
// Idea: Process light children with `keep = false` (discarding their data),
//       process `big[node]` with `keep = true` (keeping its data), add `node`
//       and all light subtrees via `add(node, par, big[node], 1)`, answer
//       `qq[node]`, and rollback via `add(node, par, 0, -1)` if `!keep`.
// Traps: If called at root with `keep = true`, call `add(1, 1, 0, -1)` before
//        `clear_sack(n)` on multi-testcase problems (or call `dfs(1, 1, false)`).
// Complexity: Time O(N log N + Q), Space O(N).
void dfs(int node = 1, int par = 1, bool keep = false) {
    // Step 1: Traverse Light Children and DISCARD their data (keep = false)
    for (int ch : adj[node]) {
        if (ch != par && ch != big[node]) {
            dfs(ch, node, false);
        }
    }

    // Step 2: Traverse Heavy Child and KEEP its data (keep = true)
    if (big[node]) {
        dfs(big[node], node, true);
    }

    // Step 3: Add current node + light children subtrees
    // We pass `big[node]` as the skip parameter so we don't double-count it!
    add(node, par, big[node], 1);

    // UPDATE: Answer offline queries for `node` here (default: Recipe A)
    for (auto &[target_dep, idx] : qq[node]) {
        ans[idx] = (target_dep >= 0 && target_dep < N) ? freq[target_dep] : 0;
    }

    // Step 4: Rollback data if this node itself is a light child
    if (!keep) {
        add(node, par, 0, -1);
    }
}

int main() {
    // Tree (depths): 1(0) - 2(1), 1(0) - 3(1), 2(1) - 4(2), 2(1) - 5(2), 3(1) - 6(2)
    int n = 6;
    clear_sack(n);

    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}, {3, 6}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    // Recipe A queries: {target_depth, query_idx} on subtree of node u
    qq[1].push_back({2, 0}); // nodes at depth 2 in subtree(1): {4, 5, 6} -> 3
    qq[2].push_back({2, 1}); // nodes at depth 2 in subtree(2): {4, 5}    -> 2
    qq[3].push_back({2, 2}); // nodes at depth 2 in subtree(3): {6}       -> 1
    qq[2].push_back({0, 3}); // nodes at depth 0 in subtree(2): none      -> 0

    pre(1, 1, 0);
    dfs(1, 1, true);

    for (int i = 0; i < 4; i++) {
        cout << "Query " << i << ": " << ans[i] << "\n";
    }

    // Multi-testcase rollback: MUST rollback root BEFORE clear_sack(n)!
    add(1, 1, 0, -1);
    clear_sack(n);
    return 0;
}
