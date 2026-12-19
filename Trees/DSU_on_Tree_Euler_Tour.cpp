// ============================================================================
// DSU on Tree / Sack -- Euler Tour Version (Flat Loops, LCA Pairs, Non-Deletable)
// ============================================================================
// Why Euler Tour Sack (`tin / tout / ver`) strictly upgrades the recursive `skip` version:
//   1. Zero recursion during add / query / remove:
//      Flat contiguous loops `for (int t = tin[v]; t < tout[v]; ++t)` over
//      half-open `[tin[v], tout[v])` -- faster, cache-friendly, no call overhead.
//   2. Eliminates the `skip` parameter and the double-counting skip bug completely.
//   3. Supports Pair / Path LCA Queries (`LCA(x, y) = u`) cleanly via a 2-pass
//      loop per light child:
//        - Before light children: `qry_node(u, u); add_node(u);` handles all
//          pairs `(u, x)` where `x` lies in `big[u]`.
//        - For each light child `v`:
//            Pass 1: Query EVERY node in `[tin[v], tout[v])` against the current
//                    DS (which holds `big[u] + u + previous light children`).
//            Pass 2: Add EVERY node in `[tin[v], tout[v])` into the DS.
//        - Splitting Pass 1 and Pass 2 guarantees we NEVER count intra-subtree
//          pairs from the same light child `v` (those are already counted at
//          their true LCA inside `v`). Every unordered pair `{x, y}` is queried
//          exactly ONCE at `u = LCA(x, y)`.
//   4. Supports Non-Deletable Aggregates (e.g., `max_freq` & `best_sum` in CF 600E):
//      Separate `rem_node(v)` (only decrements/zeroes frequencies) and call
//      `reset_non_deletable()` (resets `max_freq = 0; best_sum = 0;`) inside
//      `if (!keep)`. Never needs inverse operations during deletion!
//
// Multi-Testcase Auto-Cleanup Tip:
//   - Call `dfs_sack(1, 0, false)` at the root (`keep = false`).
//   - When the root finishes, `if (!keep)` automatically executes `rem_node`
//     for all `n` nodes `[0, n)` and calls `reset_non_deletable()`, leaving ALL
//     global DS arrays/aggregates completely clean in O(N).
//   - Between test cases, you ONLY need:
//       timer = 0; total_pairs = 0;
//       for (int i = 1; i <= n; ++i) adj[i].clear();
//
// Recipe Cheat Sheet (what to place in the 4 hooks):
//   [Recipe A: Non-Deletable Subtree Aggregates -- CF 600E Dominating Colors]
//     Problem: For each subtree `u`, find the sum of colors with maximum frequency.
//     add_node(v):
//       int c = col[v], f = ++cnt_col[c];
//       if (f > max_freq) { max_freq = f; best_sum = c; }
//       else if (f == max_freq) best_sum += c;
//     rem_node(v):            --cnt_col[col[v]];
//     reset_non_deletable():  max_freq = 0; best_sum = 0;
//     Step 5 (at u):          ans_sub[u] = best_sum;
//     Note: Omit Pass 1 `qry_node` loop and `qry_node(u, u)` for subtree-only tasks.
//
//   [Recipe B: Pair / Path Queries with Fixed LCA = u]
//     (B1) Pairs at exact distance K (wired as default below):
//       `dist(x, y) = dep[x] + dep[y] - 2 * dep[lca] == K`
//       => `need = 2 * dep[lca] + K - dep[v]`.
//       qry_node(v, lca):
//         int need = 2 * dep[lca] + target_k - dep[v];
//         if (need >= 0 && need < MAXN) total_pairs += dep_cnt[need];
//       add_node(v): ++dep_cnt[dep[v]];
//       rem_node(v): --dep_cnt[dep[v]];
//     (B2) XOR paths `a[x] ^ a[y] == target` (or root-prefix XOR `px[]`):
//       Edge-weighted path: `px[x] ^ px[y] == target` -> query `cnt[px[v] ^ target]`.
//       Node-weighted path: `px[x] ^ px[y] ^ val[lca] == target` ->
//         query `cnt[px[v] ^ val[lca] ^ target]`.
//     (B3) Longest palindromic path in subtree (CF 741D):
//       Edge chars `'a'..'v'` -> 22-bit parity mask `msk[v]`; global
//       `best_dep[mask]` initialized to `-INF` (reset `best_dep[msk[v]] = -INF`
//       in `rem_node(v)`).
//       qry_node(v, lca):
//         Check `m = msk[v]` and `m = msk[v] ^ (1 << b)` for `b = 0..21`:
//         `ans[lca] = max(ans[lca], dep[v] + best_dep[m] - 2 * dep[lca]);`
//       add_node(v): `best_dep[msk[v]] = max(best_dep[msk[v]], dep[v]);`
//       Step 5 (at u): also `ans[u] = max(ans[u], ans[v])` for all children `v`.
//
//   [Recipe C: Depth Frequencies / Bitmask Palindromes / Fenwick / Trie]
//     - Depth frequencies: `++dep_cnt[dep[v]]` / `--dep_cnt[dep[v]]`;
//       at `u`, answer offline queries `{target_dep, idx}` via `dep_cnt[target_dep]`.
//     - Bitmask palindromes at depth D (CF 570D):
//       `add_node` & `rem_node`: `dmask[dep[v]] ^= (1 << (s[v] - 'a'));`
//       at `u`: `ans[idx] = (__builtin_popcount(dmask[D]) <= 1);`.
//     - Fenwick / SegTree (order statistics in subtree):
//       `add_node(v): bit.add(id[v], +1);`  `rem_node(v): bit.add(id[v], -1);`
//     - Binary Trie (max XOR in subtree or across LCA):
//       `add_node(v): trie_insert(val[v]);`  `rem_node(v): trie_erase(val[v]);`
//       `qry_node(v, lca): best = max(best, trie_max_xor(val[v] ^ val[lca]));`
//
// Complexities (1-based tree `[1..n]`):
//   - Array / bitmask DS: O(N log N) additions + removals + pair queries, O(N) space.
//   - Fenwick / SegTree / Trie DS: O(N log^2 N) time, O(N) space.
// ============================================================================

const int MAXN = 200005; // UPDATE: max vertices + 5
vector<int> adj[MAXN];
int sz[MAXN], big[MAXN], dep[MAXN], tin[MAXN], tout[MAXN], ver[MAXN], timer;

// UPDATE: Problem-specific global DS (wired below for BOTH paradigms at once:
//   1. Recipe A (CF 600E): non-deletable dominating color sum per subtree
//   2. Recipe B (LCA Pairs): unordered pairs at exact tree distance `target_k`)
int col[MAXN], cnt_col[MAXN], max_freq; // UPDATE: compress col[] if > MAXN
ll best_sum, ans_sub[MAXN];

int target_k, dep_cnt[MAXN];
ll total_pairs;

// Hook: insert single vertex `v` into global DS
void add_node(int v) {
    // Recipe A (CF 600E)
    int c = col[v];
    int f = ++cnt_col[c];
    if (f > max_freq) {
        max_freq = f;
        best_sum = c;
    } else if (f == max_freq) {
        best_sum += c;
    }
    // Recipe B (exact distance K)
    ++dep_cnt[dep[v]];
}

// Hook: undo `v`'s deletable frequency contribution (non-deletables reset separately)
void rem_node(int v) {
    --cnt_col[col[v]];
    --dep_cnt[dep[v]];
}

// Hook: query single vertex `v` against current DS for pairs with `LCA = lca`
void qry_node(int v, int lca) {
    int need = 2 * dep[lca] + target_k - dep[v];
    if (need >= 0 && need < MAXN) total_pairs += dep_cnt[need];
}

// Hook: reset non-deletable aggregates when discarding a subtree (`!keep`)
void reset_non_deletable() {
    max_freq = 0;
    best_sum = 0;
}

// Problem: Compute subtree sizes `sz[]`, heavy child `big[]`, depths `dep[]`,
//          and half-open Euler tour intervals `[tin[u], tout[u])` mapped by `ver[]`.
// Idea: Single DFS from root; `big[u]` picks child `v` maximizing `sz[v]`,
//       relying on `sz[0] == 0` so leaves stay `big[u] = 0`.
// Traps: Reset `timer = 0` before calling `pre_sack(root)` on each test case.
// Complexity: Time O(N), Space O(N) call stack.
void pre_sack(int u, int p = 0, int d = 0) {
    sz[u] = 1;
    big[u] = 0;
    dep[u] = d;
    tin[u] = timer;
    ver[timer++] = u;
    for (int v : adj[u]) {
        if (v == p) continue;
        pre_sack(v, u, d + 1);
        sz[u] += sz[v];
        if (sz[v] > sz[big[u]]) big[u] = v; // relies on sz[0] == 0
    }
    tout[u] = timer;
}

// Problem: Execute Euler-Tour DSU on Tree (Sack) for offline subtree queries,
//          non-deletable subtree aggregates, and LCA-fixed pair/path queries.
// Idea: Process light children with `keep = false`, heavy child with `keep = true`,
//       query/add `u`, then run a 2-pass flat Euler-tour loop (Pass 1: query,
//       Pass 2: add) per light child before answering `u` and rolling back if `!keep`.
// Traps: Call `dfs_sack(1, 0, false)` at root so multi-testcase global state
//        auto-clears in O(N). Omit Pass 1 `qry_node` loop if subtree-only.
// Complexity: Time O(N log N) hook calls, Space O(N).
void dfs_sack(int u, int p = 0, bool keep = false) {
    // 1. Recurse light children (`keep = false`)
    for (int v : adj[u])
        if (v != p && v != big[u]) dfs_sack(v, u, false);

    // 2. Recurse heavy child (`keep = true`)
    if (big[u]) dfs_sack(big[u], u, true);

    // 3. Query & add `u` against heavy child
    qry_node(u, u);
    add_node(u);

    // 4. Light children: 2-pass flat Euler tour (prevents intra-child pairs)
    for (int v : adj[u]) {
        if (v == p || v == big[u]) continue;
        // Pass 1: query light child against (heavy + u + previous light children)
        // (Omit this loop for subtree-only problems)
        for (int t = tin[v]; t < tout[v]; ++t) qry_node(ver[t], u);
        // Pass 2: add light child into DS
        for (int t = tin[v]; t < tout[v]; ++t) add_node(ver[t]);
    }

    // 5. Answer offline subtree queries on `u`
    ans_sub[u] = best_sum;

    // 6. Rollback if `!keep`
    if (!keep) {
        for (int t = tin[u]; t < tout[u]; ++t) rem_node(ver[t]);
        reset_non_deletable();
    }
}
