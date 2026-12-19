// Rollback Segment Trees (Iterative & Recursive -- Direct O(N) Replacement for DFS Persistent SegTree)
//
// WHEN TO USE OVER PERSISTENT SEGMENT TREE:
//   - Use Rollback SegTree whenever version undo happens in LIFO order:
//       * Offline DFS along a tree (apply on entry, query at node, rollback on exit)
//       * Offline Dynamic Connectivity / Divide & Conquer on Time
//   - Memory drops from O(Q log N) persistent nodes to O(N) tree + O(log N) history
//     stack entries per update, with ~3-5x faster runtime and better cache locality.
//   - Every struct exposes `int snap()` and `void rollback(int s)`.
//
// INDEX (5 Variations):
//   A. ITERATIVE ROLLBACK (0-based [l, r), 2 * n array -- Fastest, zero recursion):
//      1. IterRollbackPtRng : Point Update + Range Query (non-commutative resL/resR)
//      2. IterRollbackRngPt : Range Update + Point Query ({time, val} assign / chmax / +)
//   B. RECURSIVE ROLLBACK (0-based [0, n-1], 4 * n array -- Supports Lazy Propagation):
//      3. RecRollbackPtRng  : Point Update + Range Query
//      4. RecRollbackRngPt  : Range Update + Point Query (Tag Permanence, 0 push, 0 hist on qry)
//      5. RecRollbackLazy   : Range Update + Range Query with FULL Lazy Propagation
//
// =============================================================================
// QUICK REFERENCE & INDEXING CHEAT SHEET
// =============================================================================
//
// Struct             | Indexing  | Size  | Hist: upd / qry   | Best Use Case
// -------------------+-----------+-------+-------------------+-----------------------------------
// IterRollbackPtRng  | [l, r)    | 2 * n | O(log N) / 0      | Fastest pt upd + rng fold (any op)
// IterRollbackRngPt  | [l, r)    | 2 * n | O(log N) / 0      | Fastest rng assign/tag + pt qry
// RecRollbackPtRng   | [ql, qr]  | 4 * n | O(log N) / 0      | Pt upd + rng qry + segtree walk
// RecRollbackRngPt   | [ql, qr]  | 4 * n | O(log N) / 0      | Tag permanence (0 push, 0 qry hist)
// RecRollbackLazy    | [ql, qr]  | 4 * n | O(log N) / O(logN)| Full rng upd + rng qry (lazy prop)
//
// 1-BASED [L, R] -> 0-BASED CONVERSION GUIDE:
//   - Iterative [l, r) half-open (Structs 1 & 2):
//       Range [L, R] (1-based)  ->  pass (L - 1, R)
//       Point p      (1-based)  ->  pass (p - 1)
//   - Recursive [ql, qr] inclusive (Structs 3, 4, 5):
//       Range [L, R] (1-based)  ->  pass (L - 1, R - 1)
//       Point p      (1-based)  ->  pass (p - 1)
//
// EMPTY-RANGE SAFETY WARNING:
//   - Iterative loops safely no-op if l >= r (qry returns ID, upd does nothing).
//   - Recursive upd(ql, qr, ...) / qry(ql, qr) REQUIRE 0 <= ql <= qr < n!
//     ALWAYS guard `if (ql > qr) ...` before calling recursive range functions.
//
// MEMORY, SPEED & LIFO SNAPSHOT DISCIPLINE:
//   - Pre-reserve history before DFS / D&C to avoid vector reallocations:
//       st.hist.reserve((size_t)max_ops * (2 * __lg(max(n, 2)) + 4));
//     (For RecRollbackLazy, include query count in max_ops since push() logs hist.)
//   - Snapshots MUST be rolled back in strict LIFO order:
//       int s1 = st.snap();
//       // ... outer updates ...
//       int s2 = st.snap();
//       // ... inner updates ...
//       st.rollback(s2); // restore inner first
//       st.rollback(s1); // then restore outer
//
// =============================================================================
// ICPC INTEGRATION PATTERNS (COPY-PASTE SKELETONS)
// =============================================================================
//
// PATTERN A: Offline DFS on a Tree / Version Tree / Aho-Corasick Fail Tree
//   void dfs(int u) {
//       int s = st.snap();
//       for (auto &up : node_upds[u]) st.upd(up.l, up.r, up.val);
//       for (auto &q  : node_qrys[u]) ans[q.id] = st.qry(q.x);
//       for (int v : adj[u]) dfs(v);
//       st.rollback(s);
//   }
//   * EULER-TOUR + IterRollbackRngPt COMBO (Subtree Updates + Point Queries):
//     Compute half-open Euler tour [tin[u], tout[u]) on the target tree, then
//     on the DFS/version tree apply `st.upd(tin[u], tout[u], val)` on entry,
//     answer point queries with `st.qry(tin[x])`, and call `st.rollback(s)` on exit.
//
// PATTERN B: Divide & Conquer on Time (Offline Add/Delete via Time Segment Tree)
//   // Active interval [tL, tR] (0-based inclusive over T time points [0..T-1]):
//   vector<vector<Event>> tree(4 * T + 5);
//   void add_event(int node, int l, int r, int tL, int tR, const Event &ev) {
//       if (tL <= l && r <= tR) { tree[node].push_back(ev); return; }
//       int mid = (l + r) >> 1;
//       if (tL <= mid) add_event(node << 1, l, mid, tL, tR, ev);
//       if (tR > mid)  add_event(node << 1 | 1, mid + 1, r, tL, tR, ev);
//   }
//   void solve(int node, int l, int r) {
//       int s = st.snap();
//       for (const auto &ev : tree[node]) st.upd(ev.pos, ev.val); // or range upd
//       if (l == r) {
//           for (const auto &q : qrys_at[l]) ans[q.id] = st.qry(q.l, q.r);
//       } else {
//           int mid = (l + r) >> 1;
//           solve(node << 1, l, mid);
//           solve(node << 1 | 1, mid + 1, r);
//       }
//       st.rollback(s);
//   }
//   // Call: if (tL <= tR) add_event(1, 0, T - 1, tL, tR, ev); ... solve(1, 0, T - 1);

// =============================================================================
// A. ITERATIVE ROLLBACK SEGMENT TREES (0-based half-open [l, r), 2 * n)
// =============================================================================

// -----------------------------------------------------------------------------
// 1. IterRollbackPtRng: Iterative Point Update + Range Query with Rollback
// -----------------------------------------------------------------------------
// Problem: Point assign a[p] = v, range fold [l, r), and LIFO rollback(snap).
// Idea: Standard 2 * n iterative segment tree with non-commutative resL/resR.
//       Every modified node along the leaf-to-root path pushes (pos, old_val)
//       onto hist before mutating; rollback pops hist back to size s in LIFO order.
// Traps:
//   - Always write merge(tr[p << 1], tr[p << 1 | 1]) to preserve left-to-right order.
//   - qry() is const and pushes 0 entries onto hist.
//   - Replace ll + merge() with any associative struct (Mat2, Affine, MaxSub) as needed.
// Complexity: Update O(log N) time & hist, Query O(log N) time & 0 hist, Space O(N).
//
// Usage:
//   IterRollbackPtRng st;
//   st.init(n);                      // all ID, OR st.build(vec_ll);
//   st.hist.reserve((size_t)Q * (2 * __lg(max(n, 2)) + 4));
//   int s = st.snap();
//   st.upd(2, 10);                   // a[2] = 10 (0-based; 1-based p -> p - 1)
//   ll sum = st.qry(1, 5);           // fold [1, 5) (1-based [L, R] -> (L - 1, R))
//   st.rollback(s);                  // restores a[2] to its previous value
//
// Variation Recipes:
//   - Point Add (a[p] += d) instead of Point Assign:
//       * Call-site (no struct edit): st.upd(p, st.tr[p + st.n] + d);
//       * Or inside upd(): change `set_node(p, v);` to `set_node(p, tr[p] + v);`.
//   - Commutative Ops (exact ID + merge):
//       Op   | ID            | merge(a, b)
//       -----+---------------+------------
//       +    | 0             | a + b
//       min  | (ll)4e18      | min(a, b)
//       max  | -(ll)4e18     | max(a, b)
//       gcd  | 0             | std::gcd(a, b)
//       ^    | 0             | a ^ b
//   - Non-Commutative `struct Node` Drop-In (Matrix 2x2, Affine a*x+b, Max Subarray Sum):
//       * Replace `ll` with `Node` and `ID` with `Node::id()`.
//       * Example MaxSub: struct Node { ll sum, pref, suff, best; };
//           merge(L, R): {L.sum+R.sum, max(L.pref, L.sum+R.pref),
//                         max(R.suff, R.sum+L.suff), max({L.best, R.best, L.suff+R.pref})}
//       * Example Affine (apply L then R: f_R(f_L(x)) = R.a*(L.a*x+L.b)+R.b):
//           struct Node { ll a, b; }; id = {1, 0};
//           merge(L, R): {R.a * L.a % MOD, (R.a * L.b + R.b) % MOD}
//       * NO loop changes needed: `resL = merge(resL, tr[l++])`,
//         `resR = merge(tr[--r], resR)`, and `merge(tr[p << 1], tr[p << 1 | 1])`
//         ALREADY preserve exact left-to-right order out of the box!

struct IterRollbackPtRng {
    static constexpr ll ID = 0; // UPDATE: identity element
    int n;
    vector<ll> tr;
    vector<pair<int, ll>> hist;

    static ll merge(ll a, ll b) {
        return a + b;       // UPDATE: any associative op (non-commutative supported)
    }

    void init(int n_) {
        n = n_;
        tr.assign(2 * n, ID);
        hist.clear();
    }

    void build(const vector<ll>& v) {
        n = (int)v.size();
        tr.assign(2 * n, ID);
        hist.clear();
        for (int i = 0; i < n; ++i) tr[n + i] = v[i];
        for (int i = n - 1; i >= 1; --i)
            tr[i] = merge(tr[i << 1], tr[i << 1 | 1]);
    }

    void set_node(int idx, ll v) {
        hist.push_back({idx, tr[idx]});
        tr[idx] = v;
    }

    void upd(int p, ll v) {
        p += n;
        set_node(p, v);
        for (p >>= 1; p > 0; p >>= 1)
            set_node(p, merge(tr[p << 1], tr[p << 1 | 1]));
    }

    ll qry(int l, int r) const {
        ll resL = ID, resR = ID;
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) resL = merge(resL, tr[l++]);
            if (r & 1) resR = merge(tr[--r], resR);
        }
        return merge(resL, resR);
    }

    int snap() const { return (int)hist.size(); }

    void rollback(int s) {
        while ((int)hist.size() > s) {
            tr[hist.back().first] = hist.back().second;
            hist.pop_back();
        }
    }
};

// -----------------------------------------------------------------------------
// 2. IterRollbackRngPt: Iterative Range Update + Point Query with Rollback
// -----------------------------------------------------------------------------
// Problem: Range update on [l, r) (Range Assign via {time, val}, or chmax / + / ^),
//          point query at p, and LIFO rollback(snap). Direct drop-in replacement
//          for DFS Euler-tour persistent range updates!
// Idea: On [l, r) update, push (pos, old_tag) for each of the O(log N) touched
//       interval nodes before combining the new tag. Point query climbs p += n
//       up to 1 with 0 history entries. Keeping cur_time monotonically increasing
//       across rollbacks ensures every active descendant beats every ancestor.
// Traps:
//   - For plain commutative tags (+, chmax, chmin, ^), replace pair<int, ll>
//     with plain ll, init tr to ID, and replace max() with combine().
//   - For {time, val} Range Assign, internal nodes start at {-1, 0} and leaves
//     start at {0, init_val} so negative init_val still beats empty internal nodes.
// Complexity: Update O(log N) time & hist, Query O(log N) time & 0 hist, Space O(N).
//
// Usage (Range Assign default):
//   IterRollbackRngPt st;
//   st.init(n, -1);                  // all a[i] = -1, OR st.build(vec_ll);
//   st.hist.reserve((size_t)Q * (2 * __lg(max(n, 2)) + 4));
//   int s = st.snap();
//   st.upd(1, 5, 42);                // assign a[1..4] = 42 (1-based [L, R] -> (L - 1, R))
//   ll x = st.qry(3);                // point query a[3]    (1-based p -> p - 1)
//   st.rollback(s);                  // undoes range assign; cur_time keeps growing
//
// WHY `cur_time` MUST NEVER BE ROLLED BACK:
//   After rollback(s), surviving ancestors still hold older timestamps (<= t_old).
//   Every subsequent update gets a strictly larger ++cur_time (> t_old), so no two
//   live tags ever share a timestamp and newer updates always strictly beat surviving
//   ancestors (preventing tie-break collisions on .second).
//
// Variation Recipe (Switch {time, val} Range Assign -> Plain Commutative Tag):
//   For Range chmax / chmin / Add (+) / XOR (^):
//     1. Remove `cur_time`. Change `tr` to `vector<ll>` and `hist` to `vector<pair<int, ll>>`.
//     2. Define `ID` and `combine(a, b)`:
//          chmax: ID = -(ll)4e18, max(a, b) | chmin: ID = (ll)4e18, min(a, b)
//          add  : ID = 0,         a + b     | xor  : ID = 0,        a ^ b
//     3. In init(n_, init_val): `tr.assign(2 * n, ID);` and `tr[n + i] = init_val;`
//        (for build(v): `tr.assign(2 * n, ID);` and `tr[n + i] = v[i];`).
//     4. In apply_node(idx, ll v): `tr[idx] = combine(tr[idx], v);`.
//     5. In upd(l, r, ll val): pass `val` directly to `apply_node(...)`.
//     6. In qry(p): `ll res = ID; for (p += n; p > 0; p >>= 1) res = combine(res, tr[p]); return res;`

struct IterRollbackRngPt {
    int n, cur_time;
    vector<pair<int, ll>> tr; // UPDATE: replace pair<int, ll> with ll for + / chmax / ^
    vector<pair<int, pair<int, ll>>> hist;

    void init(int n_, ll init_val = 0) {
        n = n_;
        cur_time = 0;
        tr.assign(2 * n, {-1, 0});
        for (int i = 0; i < n; ++i) tr[n + i] = {0, init_val};
        hist.clear();
    }

    void build(const vector<ll>& v) {
        n = (int)v.size();
        cur_time = 0;
        tr.assign(2 * n, {-1, 0});
        for (int i = 0; i < n; ++i) tr[n + i] = {0, v[i]};
        hist.clear();
    }

    void apply_node(int idx, pair<int, ll> v) {
        hist.push_back({idx, tr[idx]});
        tr[idx] = max(tr[idx], v);
    }

    // Range assign a[l..r-1] = val
    void upd(int l, int r, ll val) {
        pair<int, ll> v = {++cur_time, val};
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) apply_node(l++, v);
            if (r & 1) apply_node(--r, v);
        }
    }

    ll qry(int p) const {
        pair<int, ll> res = {-1, 0};
        for (p += n; p > 0; p >>= 1) res = max(res, tr[p]);
        return res.second;
    }

    int snap() const { return (int)hist.size(); }

    void rollback(int s) {
        while ((int)hist.size() > s) {
            tr[hist.back().first] = hist.back().second;
            hist.pop_back();
        }
    }
};

// =============================================================================
// B. RECURSIVE ROLLBACK SEGMENT TREES (0-based inclusive [0, n-1], 4 * n)
// =============================================================================

// -----------------------------------------------------------------------------
// 3. RecRollbackPtRng: Recursive Point Update + Range Query with Rollback
// -----------------------------------------------------------------------------
// Problem: Point update a[pos] = val, inclusive range query [ql, qr], and LIFO
//          rollback(snap).
// Idea: Before modifying tr[u] on the root-to-leaf path in upd(), record
//       (u, tr[u]) on hist. Query is read-only and pushes 0 entries.
// Traps:
//   - Intervals are 0-based inclusive [ql, qr] (0 <= ql <= qr < n).
// Complexity: Update O(log N) time & hist, Query O(log N) time & 0 hist, Space O(N).
//
// Usage:
//   RecRollbackPtRng st;
//   st.init(n);                      // all ID, OR st.build(vec_ll);
//   st.hist.reserve((size_t)Q * (2 * __lg(max(n, 2)) + 4));
//   int s = st.snap();
//   st.upd(2, 10);                   // a[2] = 10 (1-based p -> p - 1)
//   ll ans = (ql <= qr) ? st.qry(ql, qr) : RecRollbackPtRng::ID; // 1-based [L, R] -> (L - 1, R - 1)
//   st.rollback(s);
//
// When to Prefer Over IterRollbackPtRng & Variations:
//   - Prefer RecRollbackPtRng when you need O(log N) binary search / `find_first`
//     on the segment tree (walk down `u << 1` / `u << 1 | 1` with 0 history pushes,
//     e.g., first index >= ql with a[i] >= X, or kth set bit).
//   - Non-commutative `struct Node` (Matrix, Affine, MaxSub) works out of the box:
//     both `merge(tr[u << 1], tr[u << 1 | 1])` in upd/build and
//     `merge(qry_rec(u<<1,...), qry_rec(u<<1|1,...))` preserve left-to-right order.
//   - Point Add: change `tr[u] = val;` at leaf to `tr[u] += val;`.
//   - Commutative IDs: `+` -> 0, `min` -> 4e18, `max` -> -4e18, `gcd` -> 0, `^` -> 0.

struct RecRollbackPtRng {
    static constexpr ll ID = 0; // UPDATE: identity element
    int n;
    vector<ll> tr;
    vector<pair<int, ll>> hist;

    static ll merge(ll a, ll b) {
        return a + b;       // UPDATE: +, min, max, gcd, ^, or non-commutative struct
    }

    void init(int n_) {
        n = n_;
        tr.assign(4 * n + 5, ID);
        hist.clear();
    }

    void build_rec(int u, int lx, int rx, const vector<ll>& v) {
        if (lx == rx) { tr[u] = v[lx]; return; }
        int mid = (lx + rx) >> 1;
        build_rec(u << 1, lx, mid, v);
        build_rec(u << 1 | 1, mid + 1, rx, v);
        tr[u] = merge(tr[u << 1], tr[u << 1 | 1]);
    }

    void build(const vector<ll>& v) {
        init((int)v.size());
        if (n > 0) build_rec(1, 0, n - 1, v);
    }

    void upd_rec(int u, int lx, int rx, int pos, ll val) {
        hist.push_back({u, tr[u]});
        if (lx == rx) { tr[u] = val; return; }
        int mid = (lx + rx) >> 1;
        if (pos <= mid) upd_rec(u << 1, lx, mid, pos, val);
        else            upd_rec(u << 1 | 1, mid + 1, rx, pos, val);
        tr[u] = merge(tr[u << 1], tr[u << 1 | 1]);
    }

    void upd(int pos, ll val) { upd_rec(1, 0, n - 1, pos, val); }

    ll qry_rec(int u, int lx, int rx, int ql, int qr) const {
        if (ql <= lx && rx <= qr) return tr[u];
        int mid = (lx + rx) >> 1;
        if (qr <= mid) return qry_rec(u << 1, lx, mid, ql, qr);
        if (ql > mid)  return qry_rec(u << 1 | 1, mid + 1, rx, ql, qr);
        return merge(qry_rec(u << 1, lx, mid, ql, qr),
                     qry_rec(u << 1 | 1, mid + 1, rx, ql, qr));
    }

    ll qry(int ql, int qr) const { return qry_rec(1, 0, n - 1, ql, qr); }

    int snap() const { return (int)hist.size(); }

    void rollback(int s) {
        while ((int)hist.size() > s) {
            tr[hist.back().first] = hist.back().second;
            hist.pop_back();
        }
    }
};

// -----------------------------------------------------------------------------
// 4. RecRollbackRngPt: Recursive Range Update + Point Query (Tag Permanence)
// -----------------------------------------------------------------------------
// Problem: Range update on [ql, qr] (chmax / chmin / + / ^ / {time, val} assign),
//          point query at pos, and LIFO rollback(snap) with ZERO pushdown.
// Idea: Tag Permanence -- upd() records (u, tag[u]) ONLY on the O(log N) maximal
//       covering nodes; qry() is strictly const and pushes 0 history entries.
// Traps:
//   - Combine op MUST be commutative & associative (use pair<int, ll>{++time, val}
//     with max() for Range Assign, identical to IterRollbackRngPt).
//   - Intervals are 0-based inclusive [ql, qr].
// Complexity: Update O(log N) time & hist, Query O(log N) time & 0 hist, Space O(N).
//
// Usage:
//   RecRollbackRngPt st;
//   st.init(n);                      // all ID, OR st.build(vec_ll);
//   st.hist.reserve((size_t)Q * (2 * __lg(max(n, 2)) + 4));
//   int s = st.snap();
//   if (ql <= qr) st.upd(ql, qr, v); // 0-based inclusive (1-based [L, R] -> (L - 1, R - 1))
//   ll x = st.qry(pos);              // 0-based point query (1-based p -> p - 1), 0 hist
//   st.rollback(s);
//
// Variation Table (ID + combine):
//   Operation    | Tag Type        | Internal ID | Leaf Init  | combine(a, b)
//   -------------+-----------------+-------------+------------+--------------
//   chmax (def.) | ll              | -(ll)4e18   | v[i]       | max(a, b)
//   chmin        | ll              | (ll)4e18    | v[i]       | min(a, b)
//   Range Add(+) | ll              | 0           | v[i]       | a + b
//   Range XOR(^) | ll              | 0           | v[i]       | a ^ b
//   Range Assign | pair<int, ll>   | {-1, 0}     | {0, v[i]}  | max(a, b)
//   * For Range Assign: add `int cur_time = 0;` (reset in init(), NEVER rolled back),
//     pass `{++cur_time, val}` in `upd()`, and return `qry_rec(...).second` in `qry()`.

struct RecRollbackRngPt {
    static constexpr ll ID = -(ll)4e18; // UPDATE: -4e18 (chmax), +4e18 (chmin), 0 (+ / ^)
    int n;
    vector<ll> tag;
    vector<pair<int, ll>> hist;

    static ll combine(ll a, ll b) {
        return max(a, b);           // UPDATE: max(a, b) | min(a, b) | a + b | a ^ b
    }

    void init(int n_) {
        n = n_;
        tag.assign(4 * n + 5, ID);
        hist.clear();
    }

    void build_rec(int u, int lx, int rx, const vector<ll>& v) {
        if (lx == rx) { tag[u] = v[lx]; return; }
        int mid = (lx + rx) >> 1;
        build_rec(u << 1, lx, mid, v);
        build_rec(u << 1 | 1, mid + 1, rx, v);
    }

    void build(const vector<ll>& v) {
        init((int)v.size());
        if (n > 0) build_rec(1, 0, n - 1, v);
    }

    void upd_rec(int u, int lx, int rx, int ql, int qr, ll v) {
        if (ql <= lx && rx <= qr) {
            hist.push_back({u, tag[u]});
            tag[u] = combine(tag[u], v);
            return;
        }
        int mid = (lx + rx) >> 1;
        if (ql <= mid) upd_rec(u << 1, lx, mid, ql, qr, v);
        if (qr > mid)  upd_rec(u << 1 | 1, mid + 1, rx, ql, qr, v);
    }

    void upd(int ql, int qr, ll v) { upd_rec(1, 0, n - 1, ql, qr, v); }

    ll qry_rec(int u, int lx, int rx, int pos) const {
        ll res = tag[u];
        if (lx == rx) return res;
        int mid = (lx + rx) >> 1;
        if (pos <= mid) return combine(res, qry_rec(u << 1, lx, mid, pos));
        return combine(res, qry_rec(u << 1 | 1, mid + 1, rx, pos));
    }

    ll qry(int pos) const { return qry_rec(1, 0, n - 1, pos); }

    int snap() const { return (int)hist.size(); }

    void rollback(int s) {
        while ((int)hist.size() > s) {
            tag[hist.back().first] = hist.back().second;
            hist.pop_back();
        }
    }
};

// -----------------------------------------------------------------------------
// 5. RecRollbackLazy: Recursive Range Update + Range Query with FULL Lazy Prop
// -----------------------------------------------------------------------------
// Problem: Range assign a[ql..qr] = v (or range add), range sum query [ql, qr],
//          and exact LIFO rollback(snap).
// Idea: CRITICAL MECHANIC -- EVERY single node mutation (inside apply(), push(),
//       and pull-up) goes through assign_node(u, new_val, new_lz, new_has), which
//       records (u, val[u], lz[u], has[u]) on the history stack. Even when push()
//       runs during qry(), its mutations are logged on hist so rollback(s) restores
//       the tree to the EXACT bit-for-bit prior state without corrupting history.
// Traps:
//   - Always take `int s = snap()` BEFORE any upd()/qry() you want undone.
//   - Because qry() may push lazy tags onto hist, if you run many queries at a
//     single state and want zero net hist growth from queries, wrap queries with
//     `int sq = snap(); ll ans = qry(l, r); rollback(sq);` (optional).
//   - To switch Range Assign -> Range Add: change apply() to
//     `assign_node(u, val[u] + v * (rx - lx + 1), lz[u] + v, 1);`.
// Complexity: Update O(log N) time & hist, Query O(log N) time & hist, Space O(N).
//
// Usage:
//   RecRollbackLazy st;
//   st.init(n);                      // all 0, OR st.build(vec_ll);
//   st.hist.reserve((size_t)(U + Q) * (4 * __lg(max(n, 2)) + 8));
//   int s = st.snap();
//   if (ql <= qr) st.upd(ql, qr, v); // 0-based inclusive (1-based [L, R] -> (L - 1, R - 1))
//   ll ans = (ql <= qr) ? st.qry(ql, qr) : 0; // NOTE: qry() calls push() -> logs hist!
//   st.rollback(s);                  // rolls back BOTH upd() and any push() from qry()
//
// CRITICAL `qry()` HISTORY WARNING + ZERO-GROWTH QUERY IDIOM:
//   - `qry()` is NOT const: `push()` mutates children and appends to `hist`.
//   - ALWAYS capture `int s = st.snap()` BEFORE any `upd()` OR `qry()` whose side
//     effects should be undone (never snapshot between an update and rollback if you
//     only mean to keep the update).
//   - For heavy query batches at a single DFS/D&C node (to keep hist size bounded):
//       int sq = st.snap();
//       ll ans = st.qry(ql, qr);
//       st.rollback(sq); // net 0 hist growth from query!
//
// Drop-In Lazy Variations Cheat Sheet (5 Classic Combos):
//   1. Range Assign + Range Sum (DEFAULT as written):
//        apply(): assign_node(u, v * (rx - lx + 1), v, 1);
//   2. Range Add + Range Sum:
//        apply(): assign_node(u, val[u] + v * (rx - lx + 1), lz[u] + v, 1);
//   3. Range Add + Range Min / Max:
//        - apply(): assign_node(u, val[u] + v, lz[u] + v, 1);
//        - build_rec & upd_rec pull-up: min(val[u << 1], val[u << 1 | 1]) (or max)
//        - qry_rec: init `ll res = (ll)4e18;` (min) or `-(ll)4e18;` (max), combine min/max.
//        - init(): `val.assign(4 * n + 5, 0);` (or your initial array via build(v)).
//   4. Range Assign + Range Min / Max:
//        - apply(): assign_node(u, v, v, 1);
//        - build_rec, upd_rec pull-up, and qry_rec: same min/max change as #3.
//   5. Range Affine (x -> a*x + b mod MOD) + Range Sum:
//        - Store `pair<ll, ll> lz` (identity `{1, 0}`) in `lz[]` and `Entry`.
//        - In init() / push() reset: set `lz = {1, 0}` and `has = 0`.
//        - In apply(u, lx, rx, pair<ll, ll> f): // compose f={a2,b2} over old lz={a1,b1}
//            ll nv = (f.first * val[u] + f.second * (rx - lx + 1)) % MOD;
//            pair<ll, ll> nlz = {f.first * lz[u].first % MOD,
//                                (f.first * lz[u].second + f.second) % MOD};
//            assign_node(u, nv, nlz, 1);
//        - Modulo `% MOD` in build_rec, upd_rec pull-up, and qry_rec sum.

struct RecRollbackLazy {
    struct Entry {
        int u;
        ll val, lz;
        char has;
    };

    int n;
    vector<ll> val, lz;
    vector<char> has;
    vector<Entry> hist;

    void init(int n_) {
        n = n_;
        val.assign(4 * n + 5, 0);
        lz.assign(4 * n + 5, 0);
        has.assign(4 * n + 5, 0);
        hist.clear();
    }

    void build_rec(int u, int lx, int rx, const vector<ll>& v) {
        if (lx == rx) { val[u] = v[lx]; return; }
        int mid = (lx + rx) >> 1;
        build_rec(u << 1, lx, mid, v);
        build_rec(u << 1 | 1, mid + 1, rx, v);
        val[u] = val[u << 1] + val[u << 1 | 1];
    }

    void build(const vector<ll>& v) {
        init((int)v.size());
        if (n > 0) build_rec(1, 0, n - 1, v);
    }

    void assign_node(int u, ll nval, ll nlz, char nhas) {
        hist.push_back({u, val[u], lz[u], has[u]});
        val[u] = nval;
        lz[u] = nlz;
        has[u] = nhas;
    }

    void apply(int u, int lx, int rx, ll v) {
        // Range Assign: val = v * len, lz = v, has = 1
        // UPDATE (Range Add): assign_node(u, val[u] + v * (rx - lx + 1), lz[u] + v, 1);
        assign_node(u, v * (rx - lx + 1), v, 1);
    }

    void push(int u, int lx, int rx) {
        if (!has[u]) return;
        int mid = (lx + rx) >> 1;
        ll v = lz[u];
        apply(u << 1, lx, mid, v);
        apply(u << 1 | 1, mid + 1, rx, v);
        assign_node(u, val[u], 0, 0);
    }

    void upd_rec(int u, int lx, int rx, int ql, int qr, ll v) {
        if (ql <= lx && rx <= qr) {
            apply(u, lx, rx, v);
            return;
        }
        push(u, lx, rx);
        int mid = (lx + rx) >> 1;
        if (ql <= mid) upd_rec(u << 1, lx, mid, ql, qr, v);
        if (qr > mid)  upd_rec(u << 1 | 1, mid + 1, rx, ql, qr, v);
        assign_node(u, val[u << 1] + val[u << 1 | 1], lz[u], has[u]);
    }

    void upd(int ql, int qr, ll v) { upd_rec(1, 0, n - 1, ql, qr, v); }

    ll qry_rec(int u, int lx, int rx, int ql, int qr) {
        if (ql <= lx && rx <= qr) return val[u];
        push(u, lx, rx);
        int mid = (lx + rx) >> 1;
        ll res = 0;
        if (ql <= mid) res += qry_rec(u << 1, lx, mid, ql, qr);
        if (qr > mid)  res += qry_rec(u << 1 | 1, mid + 1, rx, ql, qr);
        return res;
    }

    ll qry(int ql, int qr) { return qry_rec(1, 0, n - 1, ql, qr); }

    int snap() const { return (int)hist.size(); }

    void rollback(int s) {
        while ((int)hist.size() > s) {
            Entry e = hist.back();
            hist.pop_back();
            val[e.u] = e.val;
            lz[e.u] = e.lz;
            has[e.u] = e.has;
        }
    }
};
