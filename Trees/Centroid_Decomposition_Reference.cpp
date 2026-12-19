// ==========================================================================
// CENTROID DECOMPOSITION -- PRINT-READY TACTICAL REFERENCE & SNIPPETS
// ==========================================================================
// SECTIONS:
//  [1] CORE        : Global template, flow, traps, char/cache, dist vs paths
//  [2] PAIRS       : Unordered vs Ordered vs Self-Path (c,c) & Directed
//  [3] LCA_O1      : Centroid Tree, O(1) LCA/RMQ, Static Path DP, Interactive
//  [4] OFFLINE_DC  : [4A] Fixed K | [4B] Range [L,R] BIT | [4C] BFS + Deque
//                    [4D] 2D CF 293E | [4E] Palindromes CF 914E
//                    [4F] FFT/NTT, Huffman, Small-to-Large & Convolutions
//  [5] ONLINE_DS   : [5A] QTREE5 LazyHeap | [5B] Balls & Union of 2 Balls
//                    [5C] Distance Painting / Latest Overwrite Stack
//  [6] KNAPSACK    : [6A] Connected Subgraph | [6B] Path Knapsack Off/Online
//  [7] VIRTUAL_TR  : Virtual Tree + Centroid (Same-Color Paths)
//  [8] EV_ALGEBRA  : Probability Handoff, 4 Patterns & 6 Decoupling Keys
//
// COMPLEXITIES (N = vertices, centroid height <= floor(log2 N)):
//  - Build (decompose, build_cent_lca, build_dp): O(N log N) time & space
//  - Online climb (par[] + dist[LOG][N]):         O(log N) / query
//  - lca_cent, dist_o1, in_component, query_path: O(1)
//
// MULTI-TEST & INDEXING:
//  - Reset: fill(del, del + n + 1, false); for (i=1..n) adj[i].clear();
//  - Uses -1 as DFS parent sentinel -> safe for BOTH 0-based and 1-based!
//    (0-based: decompose(0, -1, 0), reset [0..n-1], loop 0..n-1 in [3]).
//  - Forest: for (int i = 1; i <= n; i++) if (!del[i]) decompose(i, -1, 0);
// ==========================================================================


// ==========================================================================
// [1] CORE CENTROID DECOMPOSITION (GLOBAL STYLE)
// ==========================================================================
// STYLE & MECHANICS:
// 1. Keep GLOBAL (.bss): 80%+ run D&C directly inside decompose() touching
//    problem arrays. Structs add boilerplate, risk deep-copying adj, and TLE
//    on Virtual Trees if sized N. Multi-tree only needs par1[]/par2[].
// 2. Entry `u` is NOT the centroid; it only enters the current component.
//    `del[cent] = true` acts as a permanent wall isolating child components.
// 3. Why `-1` (NOT `0` or `p`) in get_sz(u,-1) / get_centroid(u,-1,tot):
//    - `-1` never collides with vertex 0 in 0-based graphs.
//    - `p` is the Centroid Tree parent (may not be adjacent in adj[]); old
//      ancestor centroids already have `del[x] = true`.
// 4. Why NO `v != p` in `for (int v : adj[cent]) if (!del[v]) decompose`:
//    Leaving the component always hits a deleted centroid (`del[v]==true`),
//    and trees have no cycles -> every `!del[v]` enters a distinct part.
// 5. COMPONENT BUDGET RULE (CRITICAL):
//    - O(S) per component -> O(N log N); O(S log S) -> O(N log^2 N).
//    - NEVER touch size N inside decompose() (no memset(..., N) or 1..n ->
//      O(N^2) TLE!). Reset ONLY `0..max_depth` or a `touched` list (2x
//      faster than a second `add(..., -1)` DFS).
// 6. `bool del[N]` vs `bitset<N>` & 4 `char` CACHE TRICKS:
//    - Prefer `bool del[N]` over `bitset<N>`: in multi-test (T=1e5, sum n
//      <= 2e5), `bitset.reset()` is O(T*N/64) TLE vs O(sum n) for `fill`.
//      Byte reads beat bit-shifts; ~175 KB saved is negligible.
//    - Trick 1 `unsigned char vis[N], timer=0`: O(1) reset, memset only on
//      `++timer == 0` (every 256 runs); 200 KB stays in L1/L2 cache.
//    - Trick 2 `char state[N]`: pack states in 1 byte (0=norm,1=target,2=del).
//    - Trick 3 `vector<char>` over `vector<bool>`: no bit-packing, allows
//      `memset(rem.data(), 0, n + 1)`.
//    - Trick 4 Arena `char buf[50MB]`: slice with ptr for per-centroid DS.
// 7. `dist[LOG][N]` vs `vector<pair<int,ll>> paths[N]`:
//    - Precomputing ancestor dist drops online queries O(log^2 N)->O(log N).
//    - `paths[u]` ({cent, d}): merges par+level+dist into one loop, top-down
//      by default (reverse once for bottom-up), no LOG sizing risk.
//    - `dist[LOG][N]+par+level`: zero vector reallocs during build & O(1)
//      random access `dist[level[c]][u]` (MANDATORY for `lca_cent` O(1)).
// 8. On-the-fly depth/rank (Ciel the Commander):
//    Pass `char ch='A'` -> `decompose(v, cent, ch+1)`, `ans[cent]=ch`. No
//    explicit tree or BFS! Height <= log2(1e5) ~ 17 <= 26 -> never Impossible.

const int N = 200005, LOG = 20; // UPDATE: LOG > __lg(2 * N)

vector<int> adj[N]; // UPDATE: vector<pair<int,int>> for weighted trees
int sz[N], par[N], level[N];
long long dist[LOG][N];
bool del[N];

int get_sz(int u, int p) {
    sz[u] = 1;
    for (int v : adj[u])
        if (v != p && !del[v]) sz[u] += get_sz(v, u);
    return sz[u];
}

int get_centroid(int u, int p, int tot) {
    for (int v : adj[u])
        if (v != p && !del[v] && sz[v] * 2 > tot)
            return get_centroid(v, u, tot);
    return u;
}

void calc_dist(int u, int p, int lvl, long long dep = 0) {
    dist[lvl][u] = dep;
    for (int v : adj[u])
        if (v != p && !del[v]) calc_dist(v, u, lvl, dep + 1); // + w
}

void decompose(int u = 1, int p = -1, int lvl = 0) {
    int tot = get_sz(u, -1);
    int cent = get_centroid(u, -1, tot);
    par[cent] = p;
    level[cent] = lvl;
    calc_dist(cent, -1, lvl);
    // [OFFLINE D&C HOOK: solve all paths through `cent` here]
    del[cent] = true;
    for (int v : adj[cent])
        if (!del[v]) decompose(v, cent, lvl + 1);
}

// Alternative Ancestor Storage (no par/level/LOG needed):
vector<pair<int, long long>> paths[N]; // {centroid, dist}
void calc_paths(int u, int p, int cent, long long dep = 0) {
    paths[u].push_back({cent, dep});
    for (int v : adj[u])
        if (v != p && !del[v]) calc_paths(v, u, cent, dep + 1);
}
// Query: for (auto [c, d] : paths[u]) { ... }


// ==========================================================================
// [2] PAIR COUNTING RULES: UNORDERED vs ORDERED vs SELF-PATH (cent, cent)
// ==========================================================================
// PATTERN 1: Query-before-Add (freq[0]=1, DFS children from depth=1)
//            [Fixed K, BIT [L,R], BFS Sliding Window]
//   - Default counts: Unordered (u,v) and (c,u), NO self-path (c,c).
//   - Ordered (symmetric cond): ans *= 2.
//   - Include (c,c) (e.g. L==0): ans += n (or +1 per valid centroid c).
//   - Ordered + Self-paths: 2 * unordered_non_empty + self_paths.
//
// PATTERN 2: Inclusion-Exclusion  me = calc(all) - sum calc(child)
//            [CF 293E Close Vertices, FFT (P_all^2 - sum P_i^2)]
//   - `me` counts: BOTH (u,v) & (v,u), AND (c,c) ONCE (if c satisfies cond).
//     (For u != c, (u,u) appears in both calc(all) and calc(child) -> cancels!)
//   - Unordered w/o (c,c): `me / 2` (integer div drops the single (c,c)).
//   - Ordered w/o (c,c)  : `me - (c_valid ? 1 : 0)`.
//   - Ordered WITH (c,c) : keep `me` as-is!
//   - Unordered WITH (c,c): `me / 2 + (c_valid ? 1 : 0)`.
//
// PATTERN 3: Add-All / Per-Child (Remove -> Query -> Re-Add) [CF 914E]
//   - `path` counts each cross-subtree pair TWICE (ordered); `dir` counts
//     (c <-> u) ONCE; NO (u,u).
//   - Per-node ans[u] += (path - prev_p) + (dir - prev_d).
//   - Centroid ans[c] += path / 2 + dir.
//   - Self-path (u,u): add +1 per node at the end if valid.
//
// PATTERN 4: Huffman Merging / Balanced D&C (No Subtraction)
//   - Counts unordered pairs across distinct subtrees.
//   - Root `c`: push `{1}` into heap (or O(S) loop). Self (c,c): ans[0]++.
//
// DIRECTED / ASYMMETRIC PATHS (u -> c -> v != v -> c -> u):
//   - Option A: Run Query-before-Add twice: children L->R, then R->L.
//   - Option B: Pattern 3 (Add-All -> Remove child -> Query -> Re-Add child).


// ==========================================================================
// [3] CENTROID TREE LCA, O(1) STATIC PATH QUERIES & INTERACTIVE SEARCH
// ==========================================================================
// FUNDAMENTAL PROPERTIES:
// - Subtree of `c` in `cent_adj` == EXACT vertex set of `c`'s component at
//   decomposition time (edges are virtual, NOT original).
// - Walk ORIGINAL edges inside `c`'s component AFTER decompose() without
//   del[]: walk `adj[u]` with `if (v != p && level[v] > level[c])` (outside
//   nodes were removed earlier so their level < level[c]).
// - `c = lca_cent(u, v)` is the FIRST centroid separating u & v, so `c` is
//   GUARANTEED to lie on the original simple path `u <-> v`.
// 4 CASES REQUIRING EXPLICIT `cent_adj` (top-down):
//   (a) Interactive Binary Search on Trees (CF 1174F)
//   (b) Static O(1) Path Queries via `lca_cent` + Euler Tour RMQ
//   (c) Euler Tour (tin/tout): O(1) `in_component` & flatten to SegTree
//   (d) Top-Down DP / Decoupled heavy DS build (CHT/BIT) / Partial rebuild

// O(log N) Centroid LCA without RMQ arrays (only par[] and level[])
int lca_cent_climb(int u, int v) {
    if (level[u] < level[v]) swap(u, v);
    while (level[u] > level[v]) u = par[u];
    while (u != v) u = par[u], v = par[v];
    return u;
}

vector<int> cent_adj[N];
int cent_root, euler[2 * N], tin[N], tout[N], timer, st_rmq[LOG][2 * N];

int better(int a, int b) { return level[a] < level[b] ? a : b; }

void dfs_cent(int u) {
    tin[u] = timer;
    euler[timer++] = u;
    for (int v : cent_adj[u]) {
        dfs_cent(v);
        euler[timer++] = u;
    }
    tout[u] = timer - 1;
}

void build_cent_lca(int n) { // Call AFTER decompose()
    for (int i = 1; i <= n; i++) cent_adj[i].clear(); // 0-based: 0..n-1
    cent_root = -1;
    for (int i = 1; i <= n; i++) {
        if (par[i] == -1) cent_root = i;
        else cent_adj[par[i]].push_back(i);
    }
    timer = 0;
    dfs_cent(cent_root);
    for (int i = 0; i < timer; i++) st_rmq[0][i] = euler[i];
    for (int k = 1; (1 << k) <= timer; k++)
        for (int i = 0; i + (1 << k) <= timer; i++)
            st_rmq[k][i] = better(st_rmq[k - 1][i],
                                  st_rmq[k - 1][i + (1 << (k - 1))]);
}

int lca_cent(int u, int v) { // O(1)
    int l = tin[u], r = tin[v];
    if (l > r) swap(l, r);
    int k = __lg(r - l + 1);
    return better(st_rmq[k][l], st_rmq[k][r - (1 << k) + 1]);
}

bool in_component(int c, int u) { // O(1)
    return tin[c] <= tin[u] && tin[u] <= tout[c];
}

long long dist_o1(int u, int v) { // O(1), works w/ negative weights
    int c = lca_cent(u, v);
    return dist[level[c]][u] + dist[level[c]][v];
}

// --- O(1) Static Path Aggregate Queries (Zero Inverse Required) ---
// IDEMPOTENT (min, max, gcd):
//   dp[lvl][c] = val[c], DFS from val[c], query merge_op(dp[l][u], dp[l][v]).
// NON-IDEMPOTENT (+, XOR, mod prod, matrices, XOR basis):
//   dp[lvl][c] = ID, DFS children from ID (excluding c),
//   query merge_op(merge_op(dp[l][u], val[c]), dp[l][v]).
//   (`dp[l][c] = ID` handles u == c or v == c automatically!)
// Edge weights: pass merge_op(cur, w), query merge_op(dp[l][u], dp[l][v]).
// Non-commutative (matrices): keep dp_up (u -> c) and dp_dn (c -> v).
long long val_v[N], dp_path[LOG][N];
const long long ID = 0; // UPDATE: 0 sum/XOR, 1 prod, LLONG_MAX min

long long merge_op(long long a, long long b) { return a + b; } // UPDATE

void calc_dp(int u, int p, int lvl, long long cur) {
    dp_path[lvl][u] = cur;
    for (int v : adj[u])
        if (v != p && level[v] > lvl)
            calc_dp(v, u, lvl, merge_op(cur, val_v[v]));
}

void build_dp(int n) {
    for (int c = 1; c <= n; c++) {
        int lvl = level[c];
        dp_path[lvl][c] = ID;
        for (int v : adj[c])
            if (level[v] > lvl) calc_dp(v, c, lvl, merge_op(ID, val_v[v]));
    }
}

long long query_path_o1(int u, int v) {
    int c = lca_cent(u, v), l = level[c];
    return merge_op(merge_op(dp_path[l][u], val_v[c]), dp_path[l][v]);
}

// --- Interactive Binary Search on Trees (<= floor(log2 N) + 1 queries) ---
// Store go[c] = {orig_neighbor_v, child_cent} (total size 2*(N-1)).
vector<pair<int, int>> go[N];
int decompose_interactive(int u) {
    int c = get_centroid(u, -1, get_sz(u, -1));
    del[c] = true;
    for (int v : adj[c])
        if (!del[v]) go[c].push_back({v, decompose_interactive(v)});
    return c;
}
int ask_judge(int c) {
    cout << "? " << c << endl; // endl flushes output
    int res; cin >> res;
    if (res == -1) exit(0);    // avoid TLE on invalid query
    return res;
}
void solve_interactive() {
    int cur = decompose_interactive(1);
    while (true) {
        int step = ask_judge(cur);
        if (step == 0) { cout << "! " << cur << endl; break; }
        for (auto [nbr, ch_c] : go[cur])
            if (nbr == step) { cur = ch_c; break; }
    }
}


// ==========================================================================
// [4] OFFLINE D&C PATH COUNTING & OPTIMIZATION SNIPPETS
// ==========================================================================
// MASTER DECISION TABLE (When to use what):
//  Problem Type                         | Go-To Technique      | Complexity
//  -------------------------------------+----------------------+------------
//  All lengths [1..N-1] / Prime lengths | Centroid + FFT / NTT | O(N log^2 N)
//  Fixed length K (sum/cnt/max/min)     | Centroid+DFS+freq[]  | O(N log N)
//  Range [L,R] + invertible (sum/cnt)   | S2L deque / Cent+BIT | O(N)/N lg^2
//  Range [L,R] + max/min (N<=1e5,2-3s)  | Cent/DSU + SegTree   | O(N log^2 N)
//  Range [L,R] + max/min (N>=2e5 / 1s)  | Cent+BFS+Mono Deque  | O(N log N)*
//  (*MANDATORY when all 3 hold, esp. inside ~35-iter Binary Search!)

// --- [4A] Count Unordered Paths of Exact Length K -- O(N log N) ---
long long ans_k = 0;
int target_K, freq_k[N];

void dfs_k(int u, int p, int dep, bool adding, int &max_d) {
    if (dep > target_K) return;
    max_d = max(max_d, dep);
    if (adding) freq_k[dep]++;
    else ans_k += freq_k[target_K - dep];
    for (int v : adj[u])
        if (v != p && !del[v]) dfs_k(v, u, dep + 1, adding, max_d);
}

void decompose_fixed_k(int u = 1) {
    int c = get_centroid(u, -1, get_sz(u, -1));
    int max_all = 0;
    freq_k[0] = 1;
    for (int v : adj[c]) {
        if (!del[v]) {
            int max_sub = 0;
            dfs_k(v, c, 1, false, max_sub);
            dfs_k(v, c, 1, true, max_sub);
            max_all = max(max_all, max_sub);
        }
    }
    for (int i = 0; i <= max_all; i++) freq_k[i] = 0; // O(max_all), NOT O(N)
    del[c] = true;
    for (int v : adj[c])
        if (!del[v]) decompose_fixed_k(v);
}

// --- [4B] Count Unordered Paths in [k1, k2] via Global BIT -- O(N log^2 N) -
// Localized reset: memset(BIT, 0, sizeof(ll) * (lim + 3)).
// O(N log N) alternatives for count:
//  (1) Prefix/Suffix sums on freq[] updated ONLY 0..max_depth_sub per child.
//  (2) Small-to-Large deque suffix sums -> O(N) total (see [4F]).
long long BIT[N], ans_rng = 0;
int lim_bit, k1_rng, k2_rng;

struct LocalBIT {
    void add(int i, long long v) {
        for (++i; i < lim_bit + 3; i += i & -i) BIT[i] += v;
    }
    long long pre(int i) {
        long long s = 0;
        for (++i; i > 0; i -= i & -i) s += BIT[i];
        return s;
    }
    long long query(int l, int r) { return l > r ? 0 : pre(r) - pre(l - 1); }
} fk;

void dfs_rng_add(int u, int p, int dep, int delta) {
    if (dep > k2_rng) return;
    fk.add(dep, delta);
    for (int v : adj[u])
        if (v != p && !del[v]) dfs_rng_add(v, u, dep + 1, delta);
}

void dfs_rng_query(int u, int p, int dep) {
    if (dep > k2_rng) return;
    int l = max(0, k1_rng - dep), r = min(lim_bit, k2_rng - dep);
    ans_rng += fk.query(l, r);
    for (int v : adj[u])
        if (v != p && !del[v]) dfs_rng_query(v, u, dep + 1);
}

void decompose_range_bit(int u = 1) {
    int tot = get_sz(u, -1);
    int c = get_centroid(u, -1, tot);
    del[c] = true;
    lim_bit = min(tot, k2_rng);
    fk.add(0, 1); // centroid itself at depth 0
    for (int v : adj[c]) {
        if (!del[v]) {
            dfs_rng_query(v, c, 1);
            dfs_rng_add(v, c, 1, 1);
        }
    }
    memset(BIT, 0, sizeof(long long) * (lim_bit + 3));
    for (int v : adj[c])
        if (!del[v]) decompose_range_bit(v);
}

// --- [4C] Range [L, R] Max Path via BFS + Monotonic Deque -- O(N log N) ---
// BFS runs on ORIGINAL tree inside current component (NO Centroid Tree!).
// - Sort child subtrees ASCENDING by max_depth (D_1 <= D_2 <= ... <= D_k):
//   ensures max_prev_d == D_{j-1}, so total travel <= sum O(D_j+D_{j-1})
//   <= 2*S = O(S) (blocks O(S^2) on Star/Broom graphs).
// - Reverse pointer (`ptr--`): as d goes 1..D, [max(0,L-d), min(mp,R-d)]
//   slides RIGHT-TO-LEFT.
// - Max Average Path (NOI Rebuild Plan): Binary Search ~35 iters, subtract
//   `mid` from edge weights, check if max path in [L, R] >= 0.
// - FLAT STATIC ARRAYS TIP (5-10x faster: ~0.08s vs 0.7-1.2s SegTree):
//   Replace vector<vector> + std::deque with static buf[N], SubtreeInfo
//   {offset, max_d}, q[N], dq[N] (head/tail), best[N], cur_sub[N]; clean
//   ONLY best[0..max_prev_d].
// - FOR RANGE [L, R] COUNT IN O(N log N): replace Monotonic Deque with
//   cur_l = start+1, cur_r = start, win_sum = 0; while(cur_l>wl) win_sum +=
//   freq[--cur_l]; while(cur_r>wr) win_sum -= freq[cur_r--]; ans += sub*win.
const long long INF_LL = 1e18;
int L_sw, R_sw;
long long ans_sw = -INF_LL;
vector<pair<int, long long>> wadj[N];

vector<long long> bfs_sub_best(int start, int c, long long first_w) {
    vector<long long> sub(1, -INF_LL);
    queue<tuple<int, int, int, long long>> q;
    q.push({start, c, 1, first_w});
    while (!q.empty()) {
        auto [u, p, d, dw] = q.front(); q.pop();
        if (d == (int)sub.size()) sub.push_back(dw);
        else sub[d] = max(sub[d], dw);
        for (auto [nxt, w] : wadj[u])
            if (nxt != p && !del[nxt]) q.push({nxt, u, d + 1, dw + w});
    }
    return sub;
}

void decompose_bfs_sw(int entry = 1) {
    int c = get_centroid(entry, -1, get_sz(entry, -1));
    del[c] = true;
    vector<vector<long long>> subtrees;
    for (auto [v, w] : wadj[c])
        if (!del[v]) subtrees.push_back(bfs_sub_best(v, c, w));
    sort(subtrees.begin(), subtrees.end(), [](const auto &a, const auto &b) {
        return a.size() < b.size();
    });
    vector<long long> best_prev(1, 0); // best_prev[0] = 0 for centroid
    for (const auto &sub : subtrees) {
        int D = (int)sub.size() - 1, mp = (int)best_prev.size() - 1;
        deque<int> dq;
        int ptr = min(mp, R_sw - 1);
        for (int d = 1; d <= D; ++d) {
            if (R_sw - d < 0) break;
            int wl = max(0, L_sw - d), wr = min(mp, R_sw - d);
            while (ptr >= wl) {
                while (!dq.empty() && best_prev[dq.back()] <= best_prev[ptr])
                    dq.pop_back();
                dq.push_back(ptr--);
            }
            while (!dq.empty() && dq.front() > wr) dq.pop_front();
            if (!dq.empty() && best_prev[dq.front()] != -INF_LL)
                ans_sw = max(ans_sw, sub[d] + best_prev[dq.front()]);
        }
        if (sub.size() > best_prev.size()) best_prev.resize(sub.size(),-INF_LL);
        for (int d = 1; d <= D; ++d) best_prev[d] = max(best_prev[d], sub[d]);
    }
    for (auto [v, w] : wadj[c])
        if (!del[v]) decompose_bfs_sw(v);
}

// --- [4D] 2D Path Constraints (edges <= L AND weight <= W, CF 293E) ---
// Inclusion-Exclusion: me = calc(all) - sum calc(child); ans += me / 2.
// Inside calc(): sort (dep, dep_w) by dep, coordinate-compress dep_w, build
// Persistent SegTree prefixes over sorted dep (OR offline BIT + 2 pointers
// on dep for lower RAM/constant factor). Complexity: O(N log^2 N).
struct PSTNode { int l = 0, r = 0; long long freq = 0; };
PSTNode pst[N * 21];
int pst_cnt, lim_L2d;
long long lim_W2d, ans_2d = 0;
vector<pair<int, long long>> comp2d;
vector<long long> cc2d;

int new_leaf(long long v) { pst[pst_cnt] = {0, 0, v}; return pst_cnt++; }
int new_par(int l, int r) {
    pst[pst_cnt] = {l, r, pst[l].freq + pst[r].freq};
    return pst_cnt++;
}
int pst_upd(int idx, long long v, int ni, int lx = 0, int rx = N) {
    if (rx - lx == 1) return new_leaf(pst[ni].freq + v);
    int m = (lx + rx) >> 1;
    if (idx < m) return new_par(pst_upd(idx, v, pst[ni].l, lx, m), pst[ni].r);
    return new_par(pst[ni].l, pst_upd(idx, v, pst[ni].r, m, rx));
}
long long pst_qry(int ni, int l, int r, int lx = 0, int rx = N) {
    if (!ni || rx <= l || r <= lx) return 0;
    if (l <= lx && rx <= r) return pst[ni].freq;
    int m = (lx + rx) >> 1;
    return pst_qry(pst[ni].l, l, r, lx, m) + pst_qry(pst[ni].r, l, r, m, rx);
}
void collect_2d(int u, int p, int dep = 0, long long cw = 0) {
    comp2d.emplace_back(dep, cw);
    for (auto [ch, w] : wadj[u])
        if (ch != p && !del[ch]) collect_2d(ch, u, dep + 1, cw + w);
}
long long calc_2d() {
    sort(comp2d.begin(), comp2d.end());
    cc2d.clear();
    for (auto &[d, w] : comp2d) cc2d.push_back(w);
    sort(cc2d.begin(), cc2d.end());
    cc2d.erase(unique(cc2d.begin(), cc2d.end()), cc2d.end());
    pst_cnt = 1;
    vector<int> vers = {0};
    for (auto &[d, w] : comp2d) {
        int idx = lower_bound(cc2d.begin(), cc2d.end(), w) - cc2d.begin();
        vers.push_back(pst_upd(idx, 1, vers.back()));
    }
    long long ret = 0;
    for (auto &[d, w] : comp2d) {
        int sl = lim_L2d - d;
        long long sw = lim_W2d - w;
        if (sl < 0 || sw < 0) continue;
        int iw = upper_bound(cc2d.begin(), cc2d.end(), sw) - cc2d.begin();
        int il = upper_bound(comp2d.begin(), comp2d.end(),
                             make_pair(sl, LLONG_MAX)) - comp2d.begin();
        ret += pst_qry(vers[il], 0, iw);
    }
    return ret;
}
void decompose_2d(int u = 1) {
    int c = get_centroid(u, -1, get_sz(u, -1));
    del[c] = true;
    comp2d.clear(); collect_2d(c, -1);
    long long me = calc_2d();
    for (auto [ch, w] : wadj[c]) if (!del[ch]) {
        comp2d.clear(); collect_2d(ch, c, 1, w);
        me -= calc_2d();
    }
    ans_2d += me / 2;
    for (auto [ch, w] : wadj[c]) if (!del[ch]) decompose_2d(ch);
}

// --- [4E] Palindromic Paths Per Node (CF 914E) -- O(N * 20 * log N) ---
long long pal_ans[N], mask_cnt[1 << 20], pal_path, pal_dir;
string pal_s; // 0-indexed string for 1-indexed nodes

void pal_add(int u, int p, int mask, int delta) {
    mask ^= 1 << (pal_s[u - 1] - 'a');
    mask_cnt[mask] += delta;
    for (int ch : adj[u])
        if (ch != p && !del[ch]) pal_add(ch, u, mask, delta);
}
void pal_query(int u, int p, int mask) {
    mask ^= 1 << (pal_s[u - 1] - 'a');
    long long prev_p = pal_path, prev_d = pal_dir;
    pal_path += mask_cnt[mask];
    pal_dir += (__builtin_popcount(mask) <= 1);
    for (int b = 0; b < 20; ++b) pal_path += mask_cnt[mask ^ (1 << b)];
    for (int ch : adj[u])
        if (ch != p && !del[ch]) pal_query(ch, u, mask);
    pal_ans[u] += (pal_path - prev_p) + (pal_dir - prev_d);
}
void decompose_pal(int u = 1) {
    int c = get_centroid(u, -1, get_sz(u, -1));
    del[c] = true;
    for (int ch : adj[c]) if (!del[ch]) pal_add(ch, c, 0, 1);
    pal_path = pal_dir = 0;
    for (int ch : adj[c]) if (!del[ch]) {
        pal_add(ch, c, 0, -1);
        pal_query(ch, c, 1 << (pal_s[c - 1] - 'a'));
        pal_add(ch, c, 0, 1);
    }
    pal_ans[c] += pal_path / 2 + pal_dir;
    for (int ch : adj[c]) if (!del[ch]) pal_add(ch, c, 0, -1);
    for (int ch : adj[c]) if (!del[ch]) decompose_pal(ch);
} // Print `pal_ans[i] + 1` at the end for single-vertex paths!

// --- [4F] FFT/NTT, HUFFMAN MERGING, SMALL-TO-LARGE & BONUS CONVOLUTIONS ---
// 1. WHEN FFT / NTT IS MANDATORY:
//    - ALL path lengths k in [1..N-1], Prime lengths (~N/ln N primes -> naive
//      freq is O(N^2/ln N) TLE), or arbitrary path-weight sums v_u (Line
//      graph nested freq loops take O(N^2)).
//    - Poly for subtree i: P_i(x) = sum cnt_i[d]*x^d (or weighted sum w_u*x^d).
// 2. METHOD 1 -- ALL-PAIRS MINUS SELF-PAIRS (Invertible ops, O(N log^2 N)):
//    - Pairs(x) = (P_all(x)^2 - sum P_i(x)^2) / 2 (include c as 1*x^0 in all).
//    - Avoids Star Graph O(N^2 log N) because sum deg(P_i) <= S.
//    - FFT size: strictly next power of 2 > 2 * max_depth of CURRENT component
//      (NEVER N!). Pre-DFS max_depth first.
//    - Precision: counts reach C(N,2) ~ 5e9 -> long long ans, long double FFT
//      or NTT + CRT (2-3 primes).
// 3. METHOD 2 -- HUFFMAN MIN-HEAP (O(N log^3 N) in Centroid; O(N log^2 N) at
//    single root) & DEGREE-BALANCED D&C `solve(l, r)`:
//    - Mandatory when:
//      (a) Op is non-subtractable (Boolean OR w/ exponential counts 2^M).
//      (b) Subtree order i < j matters -> Balanced D&C solve(l, r) splitting
//          at `mid` that balances sum of degrees (NOT Min-Heap).
//      (c) Multiplying ALL children `prod(1 + P_i(x))` (Connected Subgraphs /
//          Tree Knapsack / Subset Sum boxes) instead of summing pairs.
//    - Root c: push `{1}` into heap or handle in O(S) loop; self (c,c): ans[0]++.
//    - WHY sequential `res = res * P_i` fails on Star Graphs: `res` grows
//      1 -> 2 -> ... -> N, costing 1+2+...+N = O(N^2) (or O(N^2 log N) FFT).
//      Exceptions: degree/boxes M <= 20, OR degree capped at small K (drops
//      to O(N * K) WITHOUT FFT!).
//    - WHY capping coeff breaks subtraction (loses true sum); Sqrt-Bucketing
//      only gives O(N sqrt(N log N)).
//    - Escape hatch for "does path of length k exist?": Double-Mod NTT
//      (998244353 & 1004535809) preserves subtraction (~1e-18 false-zero).
//    - C++ SPEED TRAPS FOR HUFFMAN FFT:
//      (1) NEVER store `vector` inside `priority_queue` (`pq.top()` returns
//          `const&`, so `move(pq.top())` deep-copies!) -> store `{size, id}`.
//      (2) Use nested-loop cutoff for `min(a.size(), b.size()) <= 128`.
vector<long long> fft_multiply(const vector<long long> &a,
                               const vector<long long> &b); // plug FFT/NTT
vector<long long> poly_mul(const vector<long long> &a,
                           const vector<long long> &b) {
    if (min(a.size(), b.size()) <= 128) {
        vector<long long> res(a.size() + b.size() - 1, 0);
        for (int i = 0; i < (int)a.size(); ++i) if (a[i])
            for (int j = 0; j < (int)b.size(); ++j) res[i + j] += a[i] * b[j];
        return res;
    }
    return fft_multiply(a, b);
}
void huffman_merge(vector<vector<long long>> &sub, vector<long long> &ans) {
    priority_queue<pair<int, int>, vector<pair<int, int>>, greater<>> pq;
    for (int i = 0; i < (int)sub.size(); ++i) pq.push({(int)sub[i].size(), i});
    while (pq.size() > 1) {
        auto [sA, idA] = pq.top(); pq.pop();
        auto [sB, idB] = pq.top(); pq.pop();
        auto prod = poly_mul(sub[idA], sub[idB]);
        for (int k = 0; k < (int)prod.size(); ++k) ans[k] += prod[k];
        if (sub[idA].size() < sub[idB].size()) swap(idA, idB);
        for (int i = 0; i < (int)sub[idB].size(); ++i)
            sub[idA][i] |= sub[idB][i]; // OR for reachability, += for counts
        sub[idB].clear();
        pq.push({(int)sub[idA].size(), idA});
    }
}
// 4. SMALL-TO-LARGE COMPARISON (deque vs Global SegTree):
//    - S2L + deque Suffix Sums (O(N) for [L,R] sum/cnt): steal deepest child's
//      deque, `push_front(total)` shifts depths in O(1) keeping suffix sums
//      invariant, range sum = `dq[l] - dq[r + 1]` in O(1).
//    - Fails on max/min (suffix max cannot subtract; scanning heavy deque per
//      light child is O(N^2) on Broom Graph).
//    - DSU on Tree (Sack) + Global SegTree on `depth[x]` (O(N log^2 N)): works
//      for sum & max/min querying `depth[y] in [L-dx+depth[u], R-dx+depth[u]]`.
// 5. BONUS CONVOLUTIONS / TREE DP:
//    - Balanced Full Binary Tree Antichains (P_leaf=1+x, P_u=P_v*P_w+x):
//      0 or 2 children -> all subtree sizes ODD -> |Tv|+|Tw| even &
//      ||Tv|-|Tw|| <= 1 forces |Tv| == |Tw| (Perfect Binary Tree!) ->
//      iterate `P <- P^2 + x` in O(N log N). (Poly mult = Tree DP speedup.)
//    - Dirichlet Convolution (i * j = k): NO FFT! Harmonic loop O(N log N):
//        for (int i=1; i<=n; i++) for (int j=1; 1LL*i*j<=n; j++) C[i*j]+=A[i]*B[j];
//      0-index separately in O(N): C[0] = A[0]*sum(B[0..n]) + B[0]*sum(A[1..n]).
//    - Modular Multiplicative Convolution ((i * j) % P = k, prime P):
//      map `i = g^a, j = g^b` via Primitive Root `g` -> turns mult into
//      addition `a + b`, then FFT in O(P log P).


// ==========================================================================
// [5] ONLINE PER-CENTROID DATA STRUCTURES (CLASSIC ARCHETYPES)
// ==========================================================================

// --- [5A] Toggleable Min/Max (QTREE5) -- LazyHeap vs multiset ---
// - `int best[N]` (Xenia & Tree) fails when nodes can be turned OFF/deleted.
// - `multiset<int> ms[N]` is RB-Tree (32-40 B/node, cache misses -> TLE 1s).
// - `LazyHeap` (two min-heaps): 3-4x faster, ~8 B/item.
// - When `multiset` is mandatory: lower_bound/upper_bound, 2nd smallest,
//   simultaneous min & max, or strict distinctness.
// - RAM & GC: 2e5 * 18 ~ 3.6e6 ints (~14-30 MB). On tight 64-128 MB ML or
//   16B pairs, rebuild `pq` from live items whenever `del.size() > pq.size()/2`
//   -> O(active) RAM in amortized O(1).
struct LazyHeap {
    priority_queue<int, vector<int>, greater<int>> pq, dq;
    void push(int x) { pq.push(x); }
    void erase(int x) { dq.push(x); }
    int top() {
        while (!dq.empty() && pq.top() == dq.top()) pq.pop(), dq.pop();
        return pq.empty() ? (int)1e9 : pq.top();
    }
} ms[N];
int col_qt[N];
void toggle_qt(int u) {
    for (int c = u; c != -1; c = par[c]) {
        if (col_qt[u]) ms[c].erase((int)dist[level[c]][u]);
        else           ms[c].push((int)dist[level[c]][u]);
    }
    col_qt[u] ^= 1;
}
int query_qt(int u) {
    int ans = (int)1e9;
    for (int c = u; c != -1; c = par[c])
        ans = min(ans, (int)dist[level[c]][u] + ms[c].top());
    return ans >= (int)1e9 ? -1 : ans;
}

// --- [5B] Online Ball Queries (dist(u,v) <= K) & Union of Two Balls ---
// - Dynamic updates (BZOJ 3730): resize bit[c] & bit_par[c] to sz[c]+1 ->
//   total RAM O(N log N).
// - Static unweighted balls: prefix-summed st_ball[c] & st1_ball[c] give
//   O(log N) query (beats sorted vectors + upper_bound which is O(log^2 N)).
//   * st_ball[c][d]  = count of nodes in c's comp at dist <= d from c.
//   * st1_ball[c][d] = count of nodes in c's comp at dist <= d from par[c].
// - UNION OF TWO BALLS |Ball(u, w) U Ball(v, w)| Online:
//   1) Subdivide EVERY edge (u,v) with virtual midpoint node (n+1 .. 2*n-1)
//      and double `w *= 2`. Midpoint of any (u,v) is now an integer vertex
//      `mid = get_mid(u, v, d)` (kth_anc of deeper endpoint by `d / 2`).
//   2) Count ONLY original vertices (`u <= orig_n`) in st_ball & st1_ball.
//   3) Answer: count_ball(u, w) + count_ball(v, w) - count_ball(mid,(2*w-d)/2).
vector<int> st_ball[2 * N], st1_ball[2 * N];
void collect_ball(int u, int p, int c, int orig_n, int dep = 0) {
    if (u <= orig_n) {
        if (dep >= (int)st_ball[c].size()) st_ball[c].resize(dep + 1, 0);
        st_ball[c][dep]++;
        if (level[c] > 0) {
            int d1 = (int)dist[level[c] - 1][u];
            if (d1 >= (int)st1_ball[c].size()) st1_ball[c].resize(d1 + 1, 0);
            st1_ball[c][d1]++;
        }
    }
    for (int v : adj[u])
        if (v != p && !del[v]) collect_ball(v, u, c, orig_n, dep + 1);
}
// After decompose: prefix-sum every st_ball[i] and st1_ball[i] for 1..2*n-1.
int count_ball(int node, int w) {
    if (w < 0) return 0;
    int me = node, prev = -1, ret = 0;
    while (me != -1) {
        int ser = w - (int)dist[level[me]][node];
        if (ser >= 0) {
            if (!st_ball[me].empty())
                ret += st_ball[me][min(ser, (int)st_ball[me].size() - 1)];
            if (prev != -1 && !st1_ball[prev].empty())
                ret -= st1_ball[prev][min(ser, (int)st1_ball[prev].size() - 1)];
        }
        prev = me; me = par[me];
    }
    return ret;
}

// --- [5C] Online Distance Painting / Latest Overwrite (Monotonic Stack) ---
// Update(u, d, c): paint all v with dist(u,v) <= d to color c at timer.
// Query(u): latest color painted on u.
// BUGS TO AVOID:
//   1) Check `if (rem < 0) continue;` (NOT `d < 0`!).
//   2) NEVER double-step `u = par[u]` inside a `for (; u!=-1; u=par[u])`!
//   3) Init EVERY node 1..n (even if n==1!) with sentinel `{INF, 0}` where
//      `INF > max_dist` (2e9 / 2e18), and match `0LL` in `make_pair`.
vector<pair<long long, int>> paint_st[N]; // {rem_dist, time}, strictly dec rem
int paint_col[N], paint_timer = 1;

void init_paint(int n) {
    paint_timer = 1;
    for (int i = 1; i <= n; i++) paint_st[i] = {{(long long)2e18, 0}};
}
void paint_update(int u, long long d, int c) {
    paint_col[paint_timer] = c;
    for (int cur = u; cur != -1; cur = par[cur]) {
        long long rem = d - dist[level[cur]][u];
        if (rem < 0) continue;
        while (paint_st[cur].back().first <= rem) paint_st[cur].pop_back();
        paint_st[cur].emplace_back(rem, paint_timer);
    }
    paint_timer++;
}
int paint_query(int u) {
    int best_t = 0;
    for (int cur = u; cur != -1; cur = par[cur]) {
        long long need = dist[level[cur]][u];
        // Reversed stack is strictly INCREASING -> first rem >= need
        auto it = lower_bound(paint_st[cur].rbegin(), paint_st[cur].rend(),
                              make_pair(need, 0));
        best_t = max(best_t, it->second);
    }
    return paint_col[best_t];
}


// ==========================================================================
// [6] CENTROID + TREE KNAPSACK
// ==========================================================================

// --- [6A] Connected Subgraph Knapsack (Forced Root / Per Node) O(N K lg N)
// NOTE: For a single global best connected subgraph (no forced node queries),
// single-pass DFS-order DP from root 1 with `dp[i][0] = 0` solves it in
// O(N K) WITHOUT Centroid! (Reversed DFS order still needs O(S*K) RAM.)
const int MAXK_SG = 2005;
int wt_sg[2005];
long long val_sg[2005], dp_sg[2005][MAXK_SG], ans_sg = 0;
vector<int> ord_sg;

void dfs_ord_sg(int u, int p) {
    sz[u] = 1; ord_sg.push_back(u);
    for (int v : adj[u])
        if (v != p && !del[v]) { dfs_ord_sg(v, u); sz[u] += sz[v]; }
}
void solve_subgraph_kp(int u, int K) {
    int c = get_centroid(u, -1, get_sz(u, -1));
    ord_sg.clear(); dfs_ord_sg(c, -1); // ord_sg[0] == c
    int S = (int)ord_sg.size();
    for (int i = 0; i <= S; i++) fill(dp_sg[i], dp_sg[i] + K + 1, -INF_LL);
    if (wt_sg[c] <= K) dp_sg[1][wt_sg[c]] = val_sg[c]; // force taking c
    for (int i = 1; i < S; i++) {
        int cur = ord_sg[i];
        for (int j = 0; j <= K; j++) {
            if (dp_sg[i][j] == -INF_LL) continue;
            // Take cur -> allowed to enter subtree (i + 1)
            if (j + wt_sg[cur] <= K)
                dp_sg[i + 1][j + wt_sg[cur]] = max(
                    dp_sg[i + 1][j + wt_sg[cur]], dp_sg[i][j] + val_sg[cur]);
            // Skip cur -> must skip entire subtree (i + sz[cur])
            dp_sg[i + sz[cur]][j] = max(dp_sg[i + sz[cur]][j], dp_sg[i][j]);
        }
    }
    for (int j = 0; j <= K; j++) ans_sg = max(ans_sg, dp_sg[S][j]);
    del[c] = true;
    for (int v : adj[c]) if (!del[v]) solve_subgraph_kp(v, K);
}

// --- [6B] Path Knapsack on a Tree -- Queries (u, v, W_q) ---
// OFFLINE Pre-Assign via Centroid LCA (cleaner & faster than query routing):
//  1) Build Centroid Tree (`par[]`, `level[]`).
//  2) Assign each query (u,v,W,id) to `c = lca_cent_climb(u,v)` in `q_at[c]`.
//  3) For each c: skip if empty, `local_w = max(q.W)`, DFS `level[v]>level[c]`
//     computing dp[u][0..local_w] EXCLUDING c itself (`dp[c] = 0`).
//  4) Merge in O(W_q): Case 1 (skip c) vs Case 2 (take c if W_q >= wt[c]).
//     Boolean reachability: use `bitset<MAXW>` -> O(W / 64) merge.
//  Time: O(N W log N + Q W), Space: O(N W).
// ONLINE VARIANTS:
//  - Full table `dp[LOG][N][W]`: O(W) query, O(N W log N) RAM (fits N<=2e4
//    or W<=200; 5e4 * 16 * 1000 * 4B ~ 3.2 GB overflows).
//  - Hybrid Tree Clustering + Centroid: clusters <= B, store `dp[LOG][N/B][W]`
//    ONLY on O(N/B) boundary nodes -> ~16 MB RAM, O(B * W) online query
//    (walk <= B steps from u, v to nearest boundary nodes).
//  - Two-Stack Deque Connection: needed for Sliding Window Knapsack on Tree
//    Path (last K ancestors in DFS: push_back, pop_front, backtrack pop_back)
//    or HLD heavy-chain subsegments.
struct KPQuery { int u, v, W, id; };
vector<KPQuery> q_at[N];
int wt_kp[N], val_kp[N], kp_dp[50005][1005], kp_ans[N];

void calc_kp_dp(int u, int p, int lvl_c, int max_w) {
    for (int w = 0; w <= max_w; w++) {
        kp_dp[u][w] = kp_dp[p][w];
        if (w >= wt_kp[u])
            kp_dp[u][w] = max(kp_dp[u][w], kp_dp[p][w - wt_kp[u]] + val_kp[u]);
    }
    for (int v : adj[u])
        if (v != p && level[v] > lvl_c) calc_kp_dp(v, u, lvl_c, max_w);
}
void solve_centroid_kp(int c) {
    if (q_at[c].empty()) return;
    int lw = 0;
    for (auto &q : q_at[c]) lw = max(lw, q.W);
    fill(kp_dp[c], kp_dp[c] + lw + 1, 0);
    for (int v : adj[c])
        if (level[v] > level[c]) calc_kp_dp(v, c, level[c], lw);
    for (auto &[u, v, W, id] : q_at[c]) {
        int best = 0;
        for (int x = 0; x <= W; x++)
            best = max(best, kp_dp[u][x] + kp_dp[v][W - x]);
        if (W >= wt_kp[c]) {
            int rem = W - wt_kp[c];
            for (int x = 0; x <= rem; x++)
                best = max(best, val_kp[c] + kp_dp[u][x] + kp_dp[v][rem - x]);
        }
        kp_ans[id] = best;
    }
}


// ==========================================================================
// [7] VIRTUAL TREE + CENTROID DECOMPOSITION (SAME-COLOR PATHS) -- O(N lg N)
// ==========================================================================
// For each color c with K_c nodes (sum K_c = N):
//  - Virtual Tree size <= 2*K_c - 1; edge weight = original tree distance.
//  - Auxiliary LCA nodes are bridges ONLY (`is_target[u] == false`).
//  - Localized O(K_c) cleanup: NEVER reset size N! Total: sum O(K_c log K_c).
vector<pair<int, int>> vt_adj[N];
int vt_cnt[N], vt_D;
bool is_target[N];
long long vt_ans = 0;
int tin_orig[N], depth_orig[N];
int lca_orig(int u, int v); // standard Binary Lifting / RMQ on original tree

int vt_sz(int u, int p) {
    sz[u] = 1;
    for (auto [v, w] : vt_adj[u])
        if (v != p && !del[v]) sz[u] += vt_sz(v, u);
    return sz[u];
}
int vt_cent(int u, int p, int tot) {
    for (auto [v, w] : vt_adj[u])
        if (v != p && !del[v] && sz[v] * 2 > tot) return vt_cent(v, u, tot);
    return u;
}
void vt_collect(int u, int p, int d, vector<int> &dists) {
    if (d > vt_D) return;
    if (is_target[u]) dists.push_back(d); // ONLY real color nodes!
    for (auto [v, w] : vt_adj[u])
        if (v != p && !del[v]) vt_collect(v, u, d + w, dists);
}
void decompose_vt(int u) {
    int c = vt_cent(u, -1, vt_sz(u, -1));
    del[c] = true;
    vector<int> touched;
    if (is_target[c]) { vt_cnt[0] = 1; touched.push_back(0); }
    for (auto [v, w] : vt_adj[c]) {
        if (del[v]) continue;
        vector<int> dists;
        vt_collect(v, c, w, dists);
        for (int d : dists) vt_ans += vt_cnt[vt_D - d];
        for (int d : dists) {
            if (!vt_cnt[d]) touched.push_back(d);
            vt_cnt[d]++;
        }
    }
    for (int d : touched) vt_cnt[d] = 0; // O(K_c) cleanup
    for (auto [v, w] : vt_adj[c]) if (!del[v]) decompose_vt(v);
}
void solve_color_vt(vector<int> &nodes) {
    if (nodes.size() < 2) return;
    for (int u : nodes) is_target[u] = true;
    auto cmp = [](int a, int b) { return tin_orig[a] < tin_orig[b]; };
    sort(nodes.begin(), nodes.end(), cmp);
    int k = (int)nodes.size();
    for (int i = 0; i + 1 < k; i++)
        nodes.push_back(lca_orig(nodes[i], nodes[i + 1]));
    sort(nodes.begin(), nodes.end(), cmp);
    nodes.erase(unique(nodes.begin(), nodes.end()), nodes.end());
    // Stackless Virtual Tree construction:
    for (int i = 1; i < (int)nodes.size(); i++) {
        int p = lca_orig(nodes[i - 1], nodes[i]);
        int w = depth_orig[nodes[i]] - depth_orig[p];
        vt_adj[p].push_back({nodes[i], w});
        vt_adj[nodes[i]].push_back({p, w});
    }
    decompose_vt(nodes[0]);
    for (int u : nodes) { // Localized O(K_c) cleanup
        vt_adj[u].clear(); del[u] = false; is_target[u] = false;
    }
}


// ==========================================================================
// [8] EXPECTED VALUE / PROBABILITY & 6 ALGEBRAIC DECOUPLING KEYS
// ==========================================================================
// 1. TEAM CONTEST HANDOFF (BLACK-BOX) & 3 RULES OF EXPECTED VALUE:
//  - Rule 1 (Uniform Scenarios):
//    E[X] = (sum of answers over all scenarios) / (total scenarios)
//    -> Plain counting + Modular Inverse at the very end.
//  - Rule 2 (Linearity of Expectation):
//    E[A + B] = E[A] + E[B] -- holds EVEN WHEN A and B are DEPENDENT!
//    Breaks tree EV into sum over single nodes or pairs (u, v).
//  - Rule 3 (Indicator Trick):
//    Expected count of valid pairs = sum_{(u,v)} P(success(u, v)).
//  - Handoff: Math teammate reduces randomness to a deterministic formula
//    in (u, v) / d(u, v); Centroid coder evaluates it on the tree.
//
// 2. 4 CLASSIC TREE PROBABILITY / EV PATTERNS:
//  (a) Random Node Deletion (Expected Decomposition Cost):
//      v is still in u's component when u is picked iff u is deleted FIRST
//      on path(u,v) -> prob 1/(edges + 1). Count all pair distances cnt[k]
//      via Centroid + FFT/NTT (O(N log^2 N)), answer sum cnt[k]/(k + 1)
//      (or cnt[k]/k if formula uses edges).
//  (b) Random Edge Deletion (E[sum size^2]):
//      size^2 = # connected pairs (u,v); survival prob depends ONLY on
//      d(u,v) -> Centroid + FFT.
//  (c) Random Coloring / Activation (E[sum dist(u,v) * p_u * p_v]):
//      Linear dist(u,c) + dist(c,v) -> plain Centroid O(N log N), NO FFT.
//  (d) Random Walks (Expected Hitting Time):
//      Closed form E(u -> v) = sum_{e in path(u,v)} (2 * size(T_e) - 1) --
//      additive along paths -> plain Centroid O(N log N).
//  (e) Online Probabilistic Queries: Centroid Tree DS storing sum of
//      probabilities/EVs bucketed by distance.
//
// 3. 6 ALGEBRAIC DECOUPLING KEYS (GOLDEN RULE: separate `u` and `v` terms):
//  (1) Non-linear Distance `dist^k`, `C(dist, k)`, `p^dist`:
//      - k=2: (du+dv)^2 = du^2 + dv^2 + 2*du*dv -> track (cnt, sum_d, sum_d2)
//        in O(N log N).
//      - C(du+dv, k): Vandermonde sum_{i=0..k} C(du, i) * C(dv, k - i)
//        -> O(N * k * log N).
//      - p^(du+dv) = p^du * p^dv -> direct product in O(N log N).
//  (2) Floor / Ceil Division `floor((du + dv) / K)`:
//      - Write du = qu*K + ru, dv = qv*K + rv (0 <= ru, rv < K).
//      - floor((du+dv)/K) = qu + qv + [ru + rv >= K] -> linear part + BIT
//        of size K querying rv >= K - ru (O(N log^2 N)).
//  (3) Bitwise XOR x Distance `sum (A_u ^ A_v) * dist(u, v)`:
//      - Decompose over 30 bits b=0..29; track cnt[0/1] & sum_d[0/1], pair
//        opposite bits weighted by 2^b -> O(N log N log maxA).
//  (4) Path GCD x Distance `sum PathGCD(u, v) * dist(u, v)`:
//      - Euler Totient: gcd(x, y) = sum_{g | x and g | y} phi(g).
//      - Any x <= 1e6 has <= 240 divisors -> bucket each node into divisors
//        g of PathGCD(u, c), run plain Centroid per g, multiply by phi(g).
//  (5) Path Bottleneck (Max) x Distance `sum max_path(A) * dist(u, v)`:
//      - Compute M_u = max on u -> c; sort all component nodes asc by M_u.
//      - Every prior v has M_v <= M_u, so max(M_u, M_v) = M_u factors out!
//        Add M_u * (cnt_v * du + sum_dv) via Inclusion-Exclusion (all prior
//        minus same-subtree prior) in O(N log^2 N).
//  (6) Directed Modular Concatenation (`val(u -> v) == 0 mod M`):
//      - val(u->c) * 10^dv + val(c->v) == 0 (mod M) -> Meet-in-the-Middle:
//      - val(u->c) == -val(c->v) * (10^-1)^dv (mod M) (store RHS in map,
//        lookup LHS -> O(N log^2 N)).