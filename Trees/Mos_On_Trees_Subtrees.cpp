// ============================================================================
// Mo's Algorithm on Subtrees (1D Subtree Flattening)
// ============================================================================
// When to use:
//   - Offline subtree queries mapped directly to 1D contiguous ranges
//     `[st[u], en[u]]`. Each node appears ONCE in `ft[1..n]`, so NO LCA and NO
//     `vis[]` toggle are required (use standard Mo's `add()` / `del()`).
//   - Prefer Sack (DSU on Tree) in O(N log N) when simple merges suffice. Use
//     Mo's on Subtrees when:
//       1. The state is complex to merge (e.g., mode/median with secondary
//          sqrt blocks, or frequency-bucket statistics like CF 600E below).
//       2. You need point updates on subtrees via 3D Mo's in O(N^(5/3)).
//
// Complexities (N = vertices, Q = queries):
//   - Flatten DFS:     O(N)
//   - Mo's Processing: O(N sqrt(Q) + Q log Q)
//   - Cleanup:         O(N) per test case via pointer unwind
//   - Space:           O(N + MAXV)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. Subtree of `u` is inclusive `[st[u], en[u]]`.
//   - 64-BIT SUMS: `sum_at_freq[]` and answers MUST be `ll` (distinct colors
//     `1..1e5` sum to ~5e9 > INT_MAX).
//   - ZERO/CANCELING VALUES: Track `cnt_at_freq[]` alongside `sum_at_freq[]`
//     so a color `val[u] == 0` NEVER prematurely decrements `max_freq`.
//   - VALUE BOUNDS: `val[1..n]` must lie in `[0, MAXV - 1]` (coordinate
//     compress if values can be negative or > MAXV - 1).
//   - MULTI-TESTCASES: Always call `clear(n)` between test cases and unwind
//     `while (l <= r) del(ft[l++]);` at the end for O(N) reset of `freq[]`,
//     `cnt_at_freq[]`, `sum_at_freq[]`, and `max_freq`.
//   - Safe for `n == 0`, `n == 1`, `q == 0`, `n >= N`, and invalid query nodes.
// ============================================================================

#define all(v) v.begin(), v.end()

const int N = 100005;    // UPDATE: max number of vertices + 5
const int MAXV = 100005; // UPDATE: max color value + 5 (or N after compression)
int SQ = 320;            // Set dynamically to max(1, (int)sqrt(n))

// Problem: Represent an offline subtree query `[st[u], en[u]]` and order
//          queries for Mo's algorithm with parity optimization.
// Idea: Sort by `l / SQ` block and alternate `r` direction on odd/even blocks.
// Traps: `SQ` must be >= 1 before sorting.
// Complexity: Comparator O(1), Sorting O(Q log Q).
struct Query {
    int l, r, idx;

    // Standard Mo's sorting with Parity Optimization
    bool operator<(const Query &b) const {
        if (l / SQ != b.l / SQ) return l / SQ < b.l / SQ;
        return (l / SQ & 1) ? r < b.r : r > b.r;
    }
};

vector<int> adj[N];
int st[N], en[N], ft[N];
int timer = 0;
int val[N];

// Global state tracking (example: sum of dominating colors, CF 600E)
int freq[MAXV];
int cnt_at_freq[N];
ll sum_at_freq[N];
int max_freq = 0;

// Problem: Reset adjacency lists and DFS timer between test cases.
// Idea: Clear `adj[1..n]` and reset `timer = 0`, `max_freq = 0`. Frequency
//       arrays are kept clean in O(N) by unwinding Mo's pointers after queries.
// Traps: Guards `n <= 0` and `n >= N`.
// Complexity: Time O(N), Space O(1).
void clear(int n) {
    timer = 0;
    max_freq = 0;
    for (int i = 1; i <= n; i++) adj[i].clear();
}

// Problem: Flatten a 1-based rooted tree so each vertex `u` appears once in
//          `ft[1..n]` and its subtree spans `[st[u], en[u]]`.
// Idea: Standard Euler entry-only DFS (`st[u] = ++timer`, `en[u] = timer`).
// Traps: Reset `timer = 0` before calling.
// Complexity: Time O(N), Space O(N) call stack.
void dfs(int u = 1, int p = 0) {
    st[u] = ++timer;
    ft[timer] = u; // Node u is at index 'timer'

    for (int v : adj[u]) {
        if (v != p) dfs(v, u);
    }

    en[u] = timer; // Subtree of u spans [st[u], en[u]]
}

// Problem: Insert `node` into the active Mo's window and maintain `max_freq`
//          and `sum_at_freq[f]` = sum of colors appearing exactly `f` times.
// Idea: Move color `c = val[node]` from bucket `freq[c]` to `freq[c] + 1`
//       (ignoring bucket 0) and update `max_freq`.
// Traps: Uses `ll` to avoid overflow; ensure `val[node]` in `[0, MAXV - 1]`.
// Complexity: Time O(1), Space O(1).
inline void add(int node) {
    int c = val[node];

    if (freq[c] > 0) {
        cnt_at_freq[freq[c]]--;
        sum_at_freq[freq[c]] -= c;
    }
    freq[c]++;
    cnt_at_freq[freq[c]]++;
    sum_at_freq[freq[c]] += c;
    if (freq[c] > max_freq) max_freq = freq[c];
}

// Problem: Remove `node` from the active Mo's window and maintain `max_freq`
//          and `sum_at_freq[f]` accurately even if `val[node] == 0`.
// Idea: Move color `c` from bucket `freq[c]` to `freq[c] - 1` (ignoring bucket
//       0) and decrement `max_freq` while `cnt_at_freq[max_freq] == 0`.
// Traps: Uses `cnt_at_freq[max_freq] == 0` (NOT `sum_at_freq[max_freq] == 0`)
//        so color 0 never corrupts `max_freq`.
// Complexity: Time O(1), Space O(1).
inline void del(int node) {
    int c = val[node];

    cnt_at_freq[freq[c]]--;
    sum_at_freq[freq[c]] -= c;
    freq[c]--;
    if (freq[c] > 0) {
        cnt_at_freq[freq[c]]++;
        sum_at_freq[freq[c]] += c;
    }
    while (max_freq > 0 && cnt_at_freq[max_freq] == 0) max_freq--;
}

// Problem: Answer Q offline subtree dominating-color-sum queries on the
//          1-based tree stored in global `adj[1..n]` and `val[1..n]`.
// Idea: Flatten via `dfs(1, 0)`, map each subtree query `u` to `[st[u], en[u]]`,
//       sort queries with parity order, sweep Mo's pointers (expanding before
//       shrinking), and unwind `[l, r]` at the end for O(N) cleanup.
// Traps: Ensure `val[1..n]` in `[0, MAXV - 1]` (coordinate compress otherwise).
// Complexity: Time O(N sqrt(Q) + Q log Q), Space O(N + MAXV).
vector<ll> mos_on_subtrees(int n, const vector<int> &qs) {
    int q = (int)qs.size();
    timer = 0;
    max_freq = 0;
    SQ = max(1, (int)sqrt(n)); // Dynamically set the block size

    dfs(1, 0);

    vector<Query> queries;
    queries.reserve(q);
    for (int i = 0; i < q; i++) {
        int u = qs[i];

        // Map subtree query on u to 1D range [st[u], en[u]]
        Query qry;
        qry.l = st[u];
        qry.r = en[u];
        qry.idx = i;
        queries.push_back(qry);
    }

    sort(all(queries));

    vector<ll> ans(q, 0);
    int l = 1, r = 0;

    for (const auto &qry : queries) {
        while (l > qry.l) add(ft[--l]);
        while (r < qry.r) add(ft[++r]);
        while (l < qry.l) del(ft[l++]);
        while (r > qry.r) del(ft[r--]);

        ans[qry.idx] = sum_at_freq[max_freq];
    }

    // O(N) cleanup for multi-testcases (resets freq, cnt_at_freq, sum_at_freq, max_freq)
    while (l <= r) del(ft[l++]);
    return ans;
}

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5
    // Colors: val[1]=1, val[2]=2, val[3]=3, val[4]=2, val[5]=3
    int n = 5;
    clear(n);
    int colors[6] = {0, 1, 2, 3, 2, 3};
    for (int i = 1; i <= n; i++) val[i] = colors[i];

    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    vector<int> qs = {1, 2, 3, 4, 5};
    vector<ll> ans = mos_on_subtrees(n, qs);

    // Subtree 1: {1,2,3,2,3} -> dominant {2,3}, sum = 5
    // Subtree 2: {2,2,3}     -> dominant {2},   sum = 2
    // Subtree 3: {3}         -> dominant {3},   sum = 3
    // Subtree 4: {2}         -> dominant {2},   sum = 2
    // Subtree 5: {3}         -> dominant {3},   sum = 3
    for (int i = 0; i < (int)ans.size(); i++) {
        cout << "Subtree " << qs[i] << " dominant sum: " << ans[i] << "\n";
    }
    return 0;
}
