// ============================================================================
// Lowest Common Ancestor (LCA) & Binary Lifting -- Complete ICPC Reference
// ============================================================================
// Two 1-based (`1..n`, default root = 1) binary lifting implementations:
//   1. `LCA_Depth` : Depth-equalization + lockstep lift.
//   2. `LCA_Euler` : Euler-tour `tin/tout` + O(1) `is_anc` + single-side lift.
//
// ----------------------------------------------------------------------------
// 1. OVERVIEW & CHOOSING BETWEEN THE TWO VERSIONS
// ----------------------------------------------------------------------------
// Both versions: O(N log N) build time/space, O(log N) per query (`kth_anc`,
// `get_lca`, `dist`, `get_cost`, `query_edge`, `query_node`).
//   - Choose `LCA_Depth` when you want minimal code/memory (no `tin`/`tout`).
//   - Choose `LCA_Euler` when you also want O(1) `is_anc(u, v)` (for Virtual
//     Trees, path-containment checks, subtree checks) or slightly faster
//     `get_lca` (lifts only `u`, one array access per bit instead of two).
//   - Note: `LCA_O1.cpp` exists separately if you need O(1) LCA (Sparse Table).
//
// Why `tout(n + 1, 1e9)` + `tin[0] = 0` works in `LCA_Euler` (Sentinel Trick):
//   - Every real vertex `v` in `1..n` receives `1 <= tin[v] <= tout[v] <= 2*n`.
//   - Vertex `0` (virtual parent of root) is never visited by DFS, so it keeps
//     `tin[0] = 0` and `tout[0] = 1e9` (`> 2*n`).
//   - Thus `is_anc(0, v)` is `0 <= tin[v] && 1e9 >= tout[v]`, which is ALWAYS
//     `true`! In `get_lca(u, v)`, any jump `up[u][lg]` that overshoots the root
//     lands at `0`, making `!is_anc(0, v)` false so `u` NEVER jumps past root.
//
// The 3 DFS Modes (pick ONE after construction):
//   1. `DFS(root = 1, par = 0)`
//        Unweighted tree in `adj`. Builds `up`, `depth` (and `tin`/`tout`).
//        Called automatically by `LCA_*(n, adj)`. Use for LCA / `kth_anc` / `dist`.
//   2. `weighted_DFS(root = 1, par = 0, w = NEUTRAL)`
//        Edge-weighted tree in `weighted_adj` (`{child, weight}`). Stores edge
//        weight `(par, node)` in `cost[node][0]` (`cost[root][0] = NEUTRAL`).
//        Construct with `LCA_*(n)`, populate `weighted_adj`, call `weighted_DFS()`.
//        Query paths with `query_edge(u, v)`.
//   3. `node_weighted_DFS(root = 1, par = 0)`
//        Node-weighted tree in `adj` with node values in `val[1..n]`. Stores
//        `val[node]` in `cost[node][0]`. Construct with `LCA_*(n)`, populate
//        `adj` and `val`, call `node_weighted_DFS()`. Query with `query_node(u, v)`.
//
// Upgrading `int` -> `ll` & Choosing `NEUTRAL`:
//   - Upgrade `NEUTRAL`, `cost`, `val`, `weighted_adj` (`pair<int, ll>`), `w`,
//     `merge`, `get_cost`, `query_edge`, `query_node` from `int` to `ll`
//     whenever path sums/products can overflow 32-bit `int` (weights ~ 1e9).
//   - Common `NEUTRAL` (identity of `merge`) values:
//       * Sum / XOR / Bitwise OR / GCD : 0
//       * Min                          : 1e9 (int) or 4e18 (ll)
//       * Max                          : -1e9 (int) or -4e18 (ll)
//       * Bitwise AND                  : -1 (~0) (int) or -1LL (~0LL) (ll)
//       * Product mod M                : 1  (use `1LL * a * b % MOD`)
//   - Traps:
//       * `__lg(n)` is UB for `n == 0`; always pass `n >= 1`.
//       * Never call two DFS modes on the same instance without resetting
//         `depth` (and `timer = 0` in `LCA_Euler`).
//
// ----------------------------------------------------------------------------
// 2. NON-COMMUTATIVE PATH AGGREGATES (CRITICAL!)
// ----------------------------------------------------------------------------
// Examples: Matrix Multiplication, Max Subarray Sum (Kadane), Affine Functions
// `f(x) = a*x + b`, Bracket Balance `{need_open, extra_close}`, Inverse-Free
// Polynomial Hashing `{hash, len}`, Directed Edge Weights.
//
// WARNING: `query_edge` and `query_node` in the base structs ONLY work for
// COMMUTATIVE operations (`+`, `min`, `max`, `gcd`, `^`, `&`, `|`) because:
//   1. Both `get_cost(u, du)` and `get_cost(v, dv)` climb UPWARD (bottom->top),
//      so the `v`-side is merged in reverse (`v -> lca`) instead of `lca -> v`.
//   2. `query_node` merges `val[lca]` at the END instead of in the MIDDLE.
//
// Exact Drop-In Recipe (Two Tables: `up_cost` and `down_cost`):
//   Define `merge(L, R)` for directed path `L` followed by `R` (`L -> R`).
//   (For Affine `f_2(f_1(x))` along `u -> v`, `merge(L, R) = R(L(x))` =
//    `{R.a * L.a, R.a * L.b + R.b}`, with `NEUTRAL = {1, 0}`.)
//
//   Build (inside DFS, `lg = 1..LOG-1`, `mid = up[u][lg - 1]`):
//     // Base (`lg = 0`):
//     //   node-weighted: up_cost[u][0] = down_cost[u][0] = Data(val[u]);
//     //   edge-weighted: up_cost[u][0] = w_up; down_cost[u][0] = w_down;
//     up_cost[u][lg]   = merge(up_cost[u][lg - 1], up_cost[mid][lg - 1]);     // bottom -> top
//     down_cost[u][lg] = merge(down_cost[mid][lg - 1], down_cost[u][lg - 1]); // top -> bottom
//
//   Climbing helpers (`lg = 0..LOG-1`):
//     Data get_up(int u, int k) {
//         Data ret = NEUTRAL;
//         for (int lg = 0; lg < LOG; lg++)
//             if (k >> lg & 1) ret = merge(ret, up_cost[u][lg]), u = up[u][lg];
//         return ret;
//     }
//     Data get_down(int v, int k) {
//         Data ret = NEUTRAL;
//         for (int lg = 0; lg < LOG; lg++)
//             // REVERSED merge order! Higher chunks come BEFORE `ret` on `lca -> v`.
//             if (k >> lg & 1) ret = merge(down_cost[v][lg], ret), v = up[v][lg];
//         return ret;
//     }
//
//   Directed path query `u -> lca -> v` (`du = depth[u]-depth[lca]`, `dv = depth[v]-depth[lca]`):
//     - Node-weighted: merge(merge(get_up(u, du), Data(val[lca])), get_down(v, dv))
//     - Edge-weighted: merge(get_up(u, du), get_down(v, dv))
//     (Handles `u == v` and `du == 0` or `dv == 0` automatically via `NEUTRAL`.)
//
//   1-Table `rev(Data)` Shortcut (half memory & build time):
//     If `Data` has an O(1) reversal `rev(d)` with `rev(merge(A, B)) == merge(rev(B), rev(A))`,
//     keep ONLY `up_cost` and replace `get_down(v, dv)` with `rev(get_up(v, dv))`!
//       - Max Subarray Sum `{sum, pref, suff, best}`: `rev` swaps `pref` and `suff`.
//       - Bidirectional String Hash `{fwd, bwd, len}`: `rev` swaps `fwd` and `bwd`.
//     (Note: Matrix Mult, Affine, and Bracket Balance cannot use `rev` -- use 2 tables.)
//
// ----------------------------------------------------------------------------
// 3. FAST O(1) POLYNOMIAL HASHING ON TREE PATHS (STRING / PALINDROME / LCP)
// ----------------------------------------------------------------------------
// No O(N log N) hash table needed! Precompute in ONE O(N) DFS (1-based, `dep[root] = 0`,
// `h_down[0] = h_up[0] = 0`, `powB[i] = B^i mod M`, `invB[i] = B^(-i) mod M`;
// map chars `'a'..'z'` -> `1..26`, NEVER `0`; use double hash `(M1, M2)` vs hacks):
//
//   DFS transition (for node-labeled chars `s[u]`, parent `p`):
//     h_down[u] = (h_down[p] * B + s[u]) % M;               // root -> u
//     h_up[u]   = (h_up[p] + s[u] * powB[dep[u]]) % M;      // u -> root
//
//   O(1) directed path hash `u -> lca -> v` (given `lca = get_lca(u, v)`):
//     // (1) u -> lca (inclusive of lca; works even when lca == root since h_up[0] == 0):
//     ll h1 = (h_up[u] - h_up[up[lca][0]] + M) % M * invB[dep[lca]] % M;
//     // (2) lca -> v (exclusive of lca):
//     ll h2 = (h_down[v] - h_down[lca] * powB[dep[v] - dep[lca]] % M + M) % M;
//     // (3) Concatenate `u -> v`:
//     ll hash_uv = (h1 * powB[dep[v] - dep[lca]] + h2) % M;
//
//   Edge-labeled variant (char on edge `(p, u)` stored in `s[u]`, `s[root] = 0`):
//     Exclude `lca` from `h1` too:
//     ll h1 = (h_up[u] - h_up[lca] + M) % M * invB[dep[lca] + 1] % M;
//     (Keep `h2` and `hash_uv` identical!)
//
//   Applications:
//     - Path Palindrome check in O(1) after LCA: `hash(u -> v) == hash(v -> u)`.
//     - Path LCP & Lexicographical Compare of `(u1 -> v1)` vs `(u2 -> v2)`:
//       Binary search LCP length `L` in `[0, min(len1, len2)]` (where
//       `len = dist(u, v) + 1` for nodes, `dist(u, v)` for edges). For candidate
//       `mid >= 1`, let `x1 = kth_on_path(u1, v1, mid - 1)` and
//       `x2 = kth_on_path(u2, v2, mid - 1)`; compare `hash(u1 -> x1) == hash(u2 -> x2)`
//       (tip: `lca(u1, x1)` is `x1` if `mid - 1 <= du1`, else `lca(u1, v1)` -- no
//       extra `get_lca` needed!). After finding `L`, if `L == min(len1, len2)`
//       compare lengths, else compare `s[kth_on_path(u1, v1, L)]` vs
//       `s[kth_on_path(u2, v2, L)]`. Total: O(log^2 N) per comparison.
//     - Inverse-free hashing (or arbitrary monoid / mod 2^64): use Section 2's
//       `up_cost`/`down_cost` (or `rev` shortcut) with `{h, len}` and
//       `merge(L, R) = {(L.h * powB[R.len] + R.h) % M, L.len + R.len}`.
//
// ----------------------------------------------------------------------------
// 4. CLASSIC "WEIRD" LCA RECIPES & PATH GEOMETRY CHEAT SHEET
// ----------------------------------------------------------------------------
// (A) k-th node on directed path `u -> v` (0-based `k`: `k=0` is `u`, `k=du+dv` is `v`):
//       int l = get_lca(u, v), du = depth[u] - depth[l], dv = depth[v] - depth[l];
//       // if (k < 0 || k > du + dv) return -1;
//       return (k <= du) ? kth_anc(u, k) : kth_anc(v, du + dv - k);
//
// (B) Commutative Heavy Aggregates (plug directly into existing `cost` + `merge`):
//       - XOR Basis on path: `Data = array<int, 30>` (or `ll[60]`), `merge` inserts
//         B into A. Build O(N * B^2 log N), query O(B^2 log N).
//         Idempotent speedup: since `merge(X, X) == X`, a leg of length `d > 0`
//         needs ONLY 2 overlapping blocks of size `2^k` (`k = __lg(d)`):
//         `merge(cost[u][k], cost[kth_anc(u, d - (1 << k))][k])` -> O(B^2) query!
//       - Top-K / Min-K elements on path (K <= 10..20, e.g. CF 587C): `Data` holds
//         sorted K values; `merge` does 2-pointer merge in O(K) -> O(K log N) query.
//         (If deduplicated / distinct elements, also idempotent -> 2-block O(K)!)
//       - Bitwise AND / OR / GCD: direct drop-in (`NEUTRAL` = -1 / 0 / 0); all
//         idempotent, so 2-block overlapping query works too.
//
// (C) Check if vertex `x` lies on path `(u, v)`:
//       - Distance formula (either struct): `dist(u, x) + dist(x, v) == dist(u, v)`
//       - Ancestor formula (`LCA_Euler`, 1 LCA call):
//           int l = get_lca(u, v);
//           bool on_path = is_anc(l, x) && (is_anc(x, u) || is_anc(x, v));
//
// (D) Intersection of two paths `(a, b)` and `(c, d)`:
//       Compute the 4 LCAs: `p = {lca(a,c), lca(a,d), lca(b,c), lca(b,d)}`.
//       Sort `p` by `depth[]` descending and take the two deepest nodes `x, y`.
//       - Paths intersect iff `x` lies on BOTH `(a, b)` and `(c, d)` (check via (C)).
//       - If they intersect, the intersection is the exact path `(x, y)` with
//         `dist(x, y)` edges and `dist(x, y) + 1` vertices.
//       - Shared edge count shortcut (no `on_path` needed):
//           max(0, (dist(a,b) + dist(c,d) - min(dist(a,c)+dist(b,d), dist(a,d)+dist(b,c))) / 2)
//
// (E) Rerooted LCA (`lca_with_root(r, u, v)`) & Tree Median of 3 Nodes:
//       int a = get_lca(u, v), b = get_lca(u, r), c = get_lca(v, r);
//       return a ^ b ^ c;  // Always equals the DEEPEST among {a, b, c}!
//       Why: two of {a, b, c} are always identical and cancel under XOR, leaving
//       the deepest one. This node is also the unique median of {r, u, v}
//       minimizing `dist(m, r) + dist(m, u) + dist(m, v)`.
// ============================================================================

// ----------------------------------------------------------------------------
// Version 1: Depth-Based Binary Lifting (`LCA_Depth`)
// Problem: Online LCA, k-th ancestor, tree distance, and commutative path
//          edge/node aggregates on a static 1-based tree.
// Idea: Equalize depths via `kth_anc`, then lift `u` and `v` simultaneously
//       from highest bit `LOG - 1` down to `0` until right below LCA.
// Traps:
//   - Pass `n >= 1` (`__lg(0)` is UB).
//   - Base `query_edge`/`query_node` assume COMMUTATIVE `merge` (see Section 2).
//   - Upgrade `int` -> `ll` if path sums can exceed 2e9; update `NEUTRAL`.
// Complexity: O(N log N) build & space; O(log N) per query.
// ----------------------------------------------------------------------------
struct LCA_Depth {
    static constexpr int NEUTRAL = 0; // UPDATE: 0 sum/xor/gcd, 1e9 min, -1e9 max (or ll)
    int n, LOG;
    vector<vector<int>> up, cost, adj;
    vector<int> depth, val;
    vector<vector<pair<int, int>>> weighted_adj;

    LCA_Depth(int n) : n(n), LOG(__lg(n) + 2), up(n + 1, vector<int>(LOG)),
                 cost(n + 1, vector<int>(LOG, NEUTRAL)), adj(n + 1),
                 depth(n + 1), val(n + 1), weighted_adj(n + 1) {}

    // Convenience ctor for unweighted trees (automatically runs `DFS()` from 1)
    LCA_Depth(int n, vector<vector<int>> &adj) : LCA_Depth(n) {
        this->adj = adj;
        DFS();
    }

    int merge(int a, int b) { return a + b; } // UPDATE: commutative op (+, min, max, gcd, ^)

    // Mode 1: Unweighted tree (`adj`) -- builds `up` and `depth` only
    void DFS(int node = 1, int par = 0) {
        up[node][0] = par;
        for (int lg = 1; lg < LOG; lg++) up[node][lg] = up[up[node][lg - 1]][lg - 1];
        for (auto &ch : adj[node]) if (ch != par) depth[ch] = depth[node] + 1, DFS(ch, node);
    }

    // Mode 2: Edge-weighted tree (`weighted_adj`) -- `cost[node][0]` = edge `(par, node)`
    void weighted_DFS(int node = 1, int par = 0, int w = NEUTRAL) {
        up[node][0] = par; cost[node][0] = w;
        for (int lg = 1; lg < LOG; lg++)
            up[node][lg] = up[up[node][lg - 1]][lg - 1],
            cost[node][lg] = merge(cost[node][lg - 1], cost[up[node][lg - 1]][lg - 1]);
        for (auto &[ch, cw] : weighted_adj[node]) if (ch != par) depth[ch] = depth[node] + 1, weighted_DFS(ch, node, cw);
    }

    // Mode 3: Node-weighted tree (`adj` + `val[1..n]`) -- `cost[node][0] = val[node]`
    void node_weighted_DFS(int node = 1, int par = 0) {
        up[node][0] = par; cost[node][0] = val[node];
        for (int lg = 1; lg < LOG; lg++)
            up[node][lg] = up[up[node][lg - 1]][lg - 1],
            cost[node][lg] = merge(cost[node][lg - 1], cost[up[node][lg - 1]][lg - 1]);
        for (auto &ch : adj[node]) if (ch != par) depth[ch] = depth[node] + 1, node_weighted_DFS(ch, node);
    }

    // Returns k-th ancestor of `node` (0-th is `node`), or -1 if `k > depth[node]`
    int kth_anc(int node, int k) {
        if (depth[node] < k) return -1;
        for (int lg = 0; lg < LOG; lg++) if (k >> lg & 1) node = up[node][lg];
        return node;
    }

    // Equalize depths, then lift both nodes in lockstep until parents match
    int get_lca(int u, int v) {
        if (depth[v] < depth[u]) swap(u, v);
        v = kth_anc(v, depth[v] - depth[u]);
        if (u == v) return u;
        for (int lg = LOG - 1; ~lg; lg--)
            if (up[u][lg] != up[v][lg]) u = up[u][lg], v = up[v][lg];
        return up[u][0];
    }

    // Number of edges on path `(u, v)`
    int dist(int u, int v) { return depth[u] + depth[v] - 2 * depth[get_lca(u, v)]; }

    // Aggregates `k` upward steps starting at `node` (excludes the k-th ancestor's `val`)
    int get_cost(int node, int k) {
        if (depth[node] < k) return NEUTRAL;
        int ret = NEUTRAL;
        for (int lg = 0; lg < LOG; lg++)
            if (k >> lg & 1) ret = merge(ret, cost[node][lg]), node = up[node][lg];
        return ret;
    }

    // Commutative edge aggregate on `(u, v)` (requires `weighted_DFS`)
    int query_edge(int u, int v) {
        int lca = get_lca(u, v);
        return merge(get_cost(u, depth[u] - depth[lca]), get_cost(v, depth[v] - depth[lca]));
    }

    // Commutative node aggregate on `(u, v)` incl. `lca` (requires `node_weighted_DFS`)
    int query_node(int u, int v) {
        int lca = get_lca(u, v);
        return merge(merge(get_cost(u, depth[u] - depth[lca]), get_cost(v, depth[v] - depth[lca])), val[lca]);
    }
};

// ----------------------------------------------------------------------------
// Version 2: Euler-Tour Binary Lifting (`LCA_Euler`)
// Problem: Same as `LCA_Depth`, PLUS O(1) `is_anc(u, v)` ancestor/subtree test.
// Idea: Record DFS entry/exit timestamps `tin`/`tout`. Sentinel `0` keeps
//       `tin[0] = 0, tout[0] = 1e9`, making `is_anc(0, v) == true` so lifting
//       only `u` with `!is_anc(up[u][lg], v)` never overshoots past the root.
// Traps:
//   - Pass `n >= 1` (`__lg(0)` is UB).
//   - Base `query_edge`/`query_node` assume COMMUTATIVE `merge` (see Section 2).
//   - Reset `timer = 0` and `depth` if re-running DFS on the same instance.
// Complexity: O(N log N) build & space; O(1) `is_anc`, O(log N) other queries.
// ----------------------------------------------------------------------------
struct LCA_Euler {
    static constexpr int NEUTRAL = 0; // UPDATE: 0 sum/xor/gcd, 1e9 min, -1e9 max (or ll)
    int n, LOG, timer = 0;
    vector<vector<int>> up, cost, adj;
    vector<int> depth, tin, tout, val;
    vector<vector<pair<int, int>>> weighted_adj;

    // `tout(n + 1, 1e9)` + `tin[0] = 0` ensures `is_anc(0, v) == true` for all `v`
    LCA_Euler(int n) : n(n), LOG(__lg(n) + 2), up(n + 1, vector<int>(LOG)),
                 cost(n + 1, vector<int>(LOG, NEUTRAL)), adj(n + 1),
                 depth(n + 1), tin(n + 1), tout(n + 1, 1e9), val(n + 1), weighted_adj(n + 1) {}

    // Convenience ctor for unweighted trees (automatically runs `DFS()` from 1)
    LCA_Euler(int n, vector<vector<int>> &adj) : LCA_Euler(n) {
        this->adj = adj;
        DFS();
    }

    int merge(int a, int b) { return a + b; } // UPDATE: commutative op (+, min, max, gcd, ^)

    // Mode 1: Unweighted tree (`adj`) -- builds `tin`, `tout`, `up`, `depth`
    void DFS(int node = 1, int par = 0) {
        tin[node] = ++timer; up[node][0] = par;
        for (int lg = 1; lg < LOG; lg++) up[node][lg] = up[up[node][lg - 1]][lg - 1];
        for (auto &ch : adj[node]) if (ch != par) depth[ch] = depth[node] + 1, DFS(ch, node);
        tout[node] = ++timer;
    }

    // Mode 2: Edge-weighted tree (`weighted_adj`) -- `cost[node][0]` = edge `(par, node)`
    void weighted_DFS(int node = 1, int par = 0, int w = NEUTRAL) {
        tin[node] = ++timer; up[node][0] = par; cost[node][0] = w;
        for (int lg = 1; lg < LOG; lg++)
            up[node][lg] = up[up[node][lg - 1]][lg - 1],
            cost[node][lg] = merge(cost[node][lg - 1], cost[up[node][lg - 1]][lg - 1]);
        for (auto &[ch, cw] : weighted_adj[node]) if (ch != par) depth[ch] = depth[node] + 1, weighted_DFS(ch, node, cw);
        tout[node] = ++timer;
    }

    // Mode 3: Node-weighted tree (`adj` + `val[1..n]`) -- `cost[node][0] = val[node]`
    void node_weighted_DFS(int node = 1, int par = 0) {
        tin[node] = ++timer; up[node][0] = par; cost[node][0] = val[node];
        for (int lg = 1; lg < LOG; lg++)
            up[node][lg] = up[up[node][lg - 1]][lg - 1],
            cost[node][lg] = merge(cost[node][lg - 1], cost[up[node][lg - 1]][lg - 1]);
        for (auto &ch : adj[node]) if (ch != par) depth[ch] = depth[node] + 1, node_weighted_DFS(ch, node);
        tout[node] = ++timer;
    }

    // O(1) check: is `u` an ancestor of `v` (returns true when `u == v` or `u == 0`)
    bool is_anc(int u, int v) { return tin[u] <= tin[v] && tout[u] >= tout[v]; }

    // Returns k-th ancestor of `node` (0-th is `node`), or -1 if `k > depth[node]`
    int kth_anc(int node, int k) {
        if (depth[node] < k) return -1;
        for (int lg = 0; lg < LOG; lg++) if (k >> lg & 1) node = up[node][lg];
        return node;
    }

    // Single-side lift: stop at highest non-ancestor of `v`, then return its parent
    int get_lca(int u, int v) {
        if (is_anc(u, v)) return u;
        if (is_anc(v, u)) return v;
        for (int lg = LOG - 1; ~lg; lg--) if (!is_anc(up[u][lg], v)) u = up[u][lg];
        return up[u][0];
    }

    // Number of edges on path `(u, v)`
    int dist(int u, int v) { return depth[u] + depth[v] - 2 * depth[get_lca(u, v)]; }

    // Aggregates `k` upward steps starting at `node` (excludes the k-th ancestor's `val`)
    int get_cost(int node, int k) {
        if (depth[node] < k) return NEUTRAL;
        int ret = NEUTRAL;
        for (int lg = 0; lg < LOG; lg++)
            if (k >> lg & 1) ret = merge(ret, cost[node][lg]), node = up[node][lg];
        return ret;
    }

    // Commutative edge aggregate on `(u, v)` (requires `weighted_DFS`)
    int query_edge(int u, int v) {
        int lca = get_lca(u, v);
        return merge(get_cost(u, depth[u] - depth[lca]), get_cost(v, depth[v] - depth[lca]));
    }

    // Commutative node aggregate on `(u, v)` incl. `lca` (requires `node_weighted_DFS`)
    int query_node(int u, int v) {
        int lca = get_lca(u, v);
        return merge(merge(get_cost(u, depth[u] - depth[lca]), get_cost(v, depth[v] - depth[lca])), val[lca]);
    }
};
