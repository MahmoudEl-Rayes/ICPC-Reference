// Persistent Range-Update Point-Query Segment Tree (Tag Permanence)
//
// INDEX:
//   1. Global Static Pool (upd_ru_pq / qry_ru_pq):
//      - Persistent Range Update + Point Query for ANY commutative/associative op
//        (chmax, chmin, +, ^) with ZERO pushdown and ZERO allocations on query.
//   2. PersistRangeAssign (Timestamp-Pair Trick):
//      - Persistent Range Assign + Point Query using max on pair<int, ll>{time, val}
//        in the exact same 10-line template with ZERO pushdown!
//
// MEMORY & COMPLEXITY:
//   - Each update allocates O(log(COORD_RANGE)) nodes (~30 nodes for [0, 1e9]).
//   - Query allocates 0 nodes (read-only path walk from root to leaf).
//   - Set MAXM = Q * ceil(log2(COORD_RANGE) + 2) (e.g., 2e5 * 32 ~ 6.4e6).
//
// WHEN TO USE ROLLBACK SEGMENT TREE INSTEAD:
//   - If versions are only visited in LIFO order (offline DFS along a tree or
//     Divide & Conquer on Time), replace this with Rollback Segment Tree
//     (see Rollback_Segment_Tree.cpp): memory drops from O(Q log C) to O(N)
//     and constant factors are ~3-5x faster.
//   - Use Persistent SegTree when queries jump arbitrarily between historical
//     versions online or fork permanently into a version DAG/tree.

// -----------------------------------------------------------------------------
// 1. Tag Permanence: Commutative Range Update + Point Query (Global Static Pool)
// -----------------------------------------------------------------------------
// Problem: Persistent range updates (chmax, chmin, +, ^) and point queries over
//          dense [0, N-1] or sparse [0, 1e9] coordinates.
// Idea: Never push lazy tags down. Instead, store each update's tag permanently
//       on the O(log C) covering nodes along the newly cloned path, and combine
//       all tags encountered from root to leaf during point query.
// Traps:
//   - Node 0 is the implicit identity node (lc[0] = rc[0] = 0, tag[0] = TAG_ID).
//   - Always call reset_persist() between testcases (O(1): sets tot = 0 and node 0).
//   - Use ll coordinates and mid = lx + (rx - lx) / 2 so sparse/negative bounds
//     like [-1e9, 1e9] never overflow or mis-round toward zero.
//   - Only works for commutative & associative ops (for Range Assign, use #2 below).
// Complexity: Update O(log C) time & nodes, Query O(log C) time & 0 nodes.

const int MAXM = 4000005;      // UPDATE: ~Q * (log2(COORD_RANGE) + 2)
const ll TAG_ID = -(ll)4e18;   // UPDATE: -4e18 (chmax), +4e18 (chmin), 0 (+ / ^)

int lc[MAXM], rc[MAXM], tot;
ll tag[MAXM];

inline ll combine_tag(ll a, ll b) {
    return max(a, b);          // UPDATE: max(a, b) | min(a, b) | a + b | a ^ b
}

void reset_persist() {
    tot = 0;
    lc[0] = rc[0] = 0;
    tag[0] = TAG_ID;
}

int upd_ru_pq(int prev, ll lx, ll rx, ll ql, ll qr, ll v) {
    int u = ++tot;
    lc[u] = lc[prev];
    rc[u] = rc[prev];
    tag[u] = tag[prev];
    if (ql <= lx && rx <= qr) {
        tag[u] = combine_tag(tag[u], v);
        return u;
    }
    ll mid = lx + (rx - lx) / 2;
    if (ql <= mid) lc[u] = upd_ru_pq(lc[prev], lx, mid, ql, qr, v);
    if (qr > mid)  rc[u] = upd_ru_pq(rc[prev], mid + 1, rx, ql, qr, v);
    return u;
}

ll qry_ru_pq(int u, ll lx, ll rx, ll pos) {
    if (!u) return TAG_ID;
    ll res = tag[u];
    if (lx == rx) return res;
    ll mid = lx + (rx - lx) / 2;
    if (pos <= mid) return combine_tag(res, qry_ru_pq(lc[u], lx, mid, pos));
    return combine_tag(res, qry_ru_pq(rc[u], mid + 1, rx, pos));
}

// -----------------------------------------------------------------------------
// 2. Tag Permanence: Persistent Range Assign + Point Query ({time, val} Trick)
// -----------------------------------------------------------------------------
// Problem: Persistent range assignment a[ql..qr] = val and point query a[pos],
//          with ZERO pushdown and ZERO allocations during query.
// Idea: Range assign is non-commutative, so raw tags cannot be combined out of
//       order. Pair each assigned value with a strictly increasing global timestamp
//       {++cur_time, val} and take max() on pairs! Because every child version gets
//       a timestamp strictly greater than all ancestor versions (even on forked
//       version trees), max along the root-to-leaf path always recovers the latest
//       assignment covering pos.
// Traps:
//   - Keep cur_time monotonically increasing across ALL updates/branches (never
//     decrement cur_time when branching from an older root).
//   - Allocate PersistRangeAssign globally (static pool exceeds stack size).
// Complexity: Update O(log C) time & nodes, Query O(log C) time & 0 nodes.

struct PersistRangeAssign {
    static constexpr int POOL = 4000005; // UPDATE: ~Q * (log2(COORD_RANGE) + 2)
    int lc[POOL], rc[POOL], tot, cur_time;
    pair<int, ll> tag[POOL];

    void reset(ll init_val = 0) {
        tot = 0;
        cur_time = 0;
        lc[0] = rc[0] = 0;
        tag[0] = {0, init_val};
    }

    int upd_node(int prev, ll lx, ll rx, ll ql, ll qr, pair<int, ll> v) {
        int u = ++tot;
        lc[u] = lc[prev];
        rc[u] = rc[prev];
        tag[u] = tag[prev];
        if (ql <= lx && rx <= qr) {
            tag[u] = max(tag[u], v);
            return u;
        }
        ll mid = lx + (rx - lx) / 2;
        if (ql <= mid) lc[u] = upd_node(lc[prev], lx, mid, ql, qr, v);
        if (qr > mid)  rc[u] = upd_node(rc[prev], mid + 1, rx, ql, qr, v);
        return u;
    }

    int upd_ru_pq(int prev, ll lx, ll rx, ll ql, ll qr, ll val) {
        return upd_node(prev, lx, rx, ql, qr, {++cur_time, val});
    }

    pair<int, ll> qry_pair(int u, ll lx, ll rx, ll pos) const {
        if (!u) return tag[0];
        pair<int, ll> res = tag[u];
        if (lx == rx) return res;
        ll mid = lx + (rx - lx) / 2;
        if (pos <= mid) return max(res, qry_pair(lc[u], lx, mid, pos));
        return max(res, qry_pair(rc[u], mid + 1, rx, pos));
    }

    ll qry_ru_pq(int u, ll lx, ll rx, ll pos) const {
        return qry_pair(u, lx, rx, pos).second;
    }
};

PersistRangeAssign pra;
