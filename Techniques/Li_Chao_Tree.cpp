// ============================================================================
// Dynamic Convex Hull Trick: LineContainer & Sparse Li-Chao Tree
// ============================================================================
// When to use:
//   - Optimize 1D DP transitions of the form:
//       DP[i] = max/min_{j < i} (DP[j] + M[j] * X[i]) + C[i]
//     or expanded quadratic costs like (H[i] - H[j])^2:
//       (H[i] - H[j])^2 = (-2 * H[j]) * H[i] + H[j]^2 + H[i]^2.
//   - Choose the right CHT structure:
//       1. Slopes monotonic AND queries monotonic   -> DequeCHT (O(N))
//       2. Arbitrary slopes OR arbitrary queries    -> LineContainer (O(N log N))
//       3. Line SEGMENTS on [ql, qr] / rollback /   -> LiChaoTree (O(log X)
//          bounded integer domain [min_x, max_x]       line, O(log^2 X) seg)
//
// Complexities (N = lines, X = max_x - min_x + 1):
//   - LineContainer::add / query:     O(log N) amortized / O(log N)
//   - LiChaoTree::add_line / query:   O(log X) time, <= 1 node per full line
//   - LiChaoTree::add_segment:        O(log^2 X) time & nodes
//   - Space:                          O(N) for LineContainer / full-line LiChao
//
// Convention (BOTH structs compute MAXIMUM):
//   - For MINIMUM: insert (-m, -c) and negate the returned answer `-query(x)`.
//
// Indexing & Traps:
//   - Empty hull query returns `-INF` (never asserts/crashes).
//   - Both structs use `__int128` internally so intersection checks and
//     intermediate `m * x + c` evaluations at large `mid` never overflow `ll`.
//   - LiChaoTree uses `mid = l + ((r - l) >> 1)` (floor midpoint) so negative
//     coordinate ranges like [-1e9, 1e9] NEVER infinitely recurse on [-1, 0].
//   - LiChaoTree enforces `MAX_LC_NODES` so segment insertions cannot OOM.
//   - Call `clear()` on either struct between testcases.
// ============================================================================

const ll INF = (ll)4e18;         // UPDATE: sentinel larger than any valid |y|
const int MAX_LC_NODES = 2000000; // UPDATE: max Li-Chao nodes (~N for lines, ~N log^2 X for segments)

struct Line {
    mutable ll m, c, p;
    bool operator<(const Line &o) const { return m < o.m; }
    bool operator<(ll x) const { return p < x; }
};

// Problem: Maintain the upper envelope of arbitrary lines `y = m * x + c`
//          supporting online insertions and MAX queries in O(log N).
// Idea: Keep lines sorted by slope `m` in a `multiset` with heterogeneous
//       `less<>` lookup. Each line stores `p`, the rightmost integer `x` where
//       it beats its successor; erase neighbors made redundant on insert.
// Traps: Returns `-INF` when empty. Uses `__int128` floored division in
//        `div_floor` so `y->c - x->c` never overflows `ll`. Requires C++14+
//        for `multiset<Line, less<>>` heterogeneous `lower_bound(x)`.
// Complexity: Time O(log N) per add/query, Space O(N).
struct LineContainer : multiset<Line, less<>> {
    static const ll inf = LLONG_MAX;

    ll div_floor(__int128 a, __int128 b) const {
        if (b < 0) a = -a, b = -b;
        __int128 q = a / b - (a < 0 && a % b != 0);
        if (q > inf) return inf;
        if (q < -inf) return -inf;
        return (ll)q;
    }

    bool isect(iterator x, iterator y) {
        if (y == end()) return x->p = inf, false;
        if (x->m == y->m) x->p = (x->c > y->c ? inf : -inf);
        else x->p = div_floor((__int128)y->c - x->c, (__int128)x->m - y->m);
        return x->p >= y->p;
    }

    void add(ll m, ll c) {
        auto z = insert({m, c, 0}), y = z++, x = y;
        while (isect(y, z)) z = erase(z);
        if (x != begin() && isect(--x, y)) isect(x, y = erase(y));
        while ((y = x) != begin() && (--x)->p >= y->p) {
            isect(x, erase(y));
        }
    }

    ll query(ll x) const {
        if (empty()) return -INF;
        auto l = *lower_bound(x);
        return l.m * x + l.c;
    }
};

// Problem: Maintain the upper envelope of full lines OR line segments on
//          integer domain `[min_x, max_x]` (supports negative coordinates).
// Idea: Dynamic sparse segment tree storing one dominant line per visited
//       interval `[l, r]`. At `mid = l + ((r - l) >> 1)`, keep the winner at
//       `mid` in the node and push the loser down to the single half where the
//       two lines can intersect.
// Traps: Always use `l + ((r - l) >> 1)` (NOT `(l + r) / 2`) so negative ranges
//        like [-1, 0] split properly. Copy child index to a local `int` before
//        recursing so `nodes.push_back()` reallocation never invalidates refs.
//        Keep `max_x - min_x <= 4e18` so `r - l` fits in `ll`.
// Complexity: add_line O(log X), add_segment O(log^2 X), query O(log X).
struct LiChaoTree {
    struct LCLine {
        ll m, c;
    };

    struct LCNode {
        LCLine line;
        int lc, rc;
        bool has;
    };

    ll min_x, max_x;
    int root;
    vector<LCNode> nodes;

    LiChaoTree(ll lo = -1000000000LL, ll hi = 1000000000LL) {
        init(lo, hi);
    }

    void init(ll lo, ll hi) {
        min_x = lo;
        max_x = hi;
        root = -1;
        nodes.clear();
    }

    void clear() {
        root = -1;
        nodes.clear();
    }

    inline __int128 eval128(LCLine l, ll x) const {
        return (__int128)l.m * x + l.c;
    }

    int new_node(LCLine l, bool has) {
        if ((int)nodes.size() >= MAX_LC_NODES) return -1;
        nodes.push_back({l, -1, -1, has});
        return (int)nodes.size() - 1;
    }

    void insert_line(int &u, ll l, ll r, LCLine nw) {
        if (u == -1) {
            u = new_node(nw, true);
            return;
        }
        if (!nodes[u].has) {
            nodes[u].line = nw;
            nodes[u].has = true;
            return;
        }
        ll mid = l + ((r - l) >> 1);
        bool left_better = eval128(nw, l) > eval128(nodes[u].line, l);
        bool mid_better = eval128(nw, mid) > eval128(nodes[u].line, mid);
        if (mid_better) swap(nodes[u].line, nw);
        if (l == r) return;
        if (left_better != mid_better) {
            int lc = nodes[u].lc;
            insert_line(lc, l, mid, nw);
            nodes[u].lc = lc;
        } else {
            int rc = nodes[u].rc;
            insert_line(rc, mid + 1, r, nw);
            nodes[u].rc = rc;
        }
    }

    void insert_segment(int &u, ll l, ll r, ll ql, ll qr, LCLine nw) {
        if (ql <= l && r <= qr) {
            insert_line(u, l, r, nw);
            return;
        }
        if (u == -1) {
            u = new_node({0, 0}, false);
            if (u == -1) return;
        }
        ll mid = l + ((r - l) >> 1);
        if (ql <= mid) {
            int lc = nodes[u].lc;
            insert_segment(lc, l, mid, ql, qr, nw);
            nodes[u].lc = lc;
        }
        if (qr > mid) {
            int rc = nodes[u].rc;
            insert_segment(rc, mid + 1, r, ql, qr, nw);
            nodes[u].rc = rc;
        }
    }

    // Add full line y = m * x + c over [min_x, max_x]
    void add_line(ll m, ll c) {
        insert_line(root, min_x, max_x, {m, c});
    }

    // Add line segment y = m * x + c active only on [ql, qr]
    void add_segment(ll ql, ll qr, ll m, ll c) {
        ql = max(ql, min_x);
        qr = min(qr, max_x);
        if (ql > qr) return;
        insert_segment(root, min_x, max_x, ql, qr, {m, c});
    }

    // Query max(m * x + c) at x (returns -INF if empty)
    ll query(ll x) const {
        int u = root;
        ll l = min_x, r = max_x, best = -INF;
        while (u != -1) {
            if (nodes[u].has) {
                best = max(best, nodes[u].line.m * x + nodes[u].line.c);
            }
            if (l == r) break;
            ll mid = l + ((r - l) >> 1);
            if (x <= mid) {
                u = nodes[u].lc;
                r = mid;
            } else {
                u = nodes[u].rc;
                l = mid + 1;
            }
        }
        return best;
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // Example 1: LineContainer for MIN (negate slope, intercept, and answer)
    LineContainer cht;
    cht.add(-2, -5); // original line: 2x + 5
    cht.add(-4, -1); // original line: 4x + 1
    ll min_ans = -cht.query(3); // min(11, 13) = 11
    cout << min_ans << "\n";
    cht.clear();

    // Example 2: LiChaoTree on negative coordinates with full line & segment
    LiChaoTree lct(-1000000000LL, 1000000000LL);
    lct.add_line(2, 5);
    lct.add_segment(-10, 0, -3, 10);
    cout << lct.query(-5) << " " << lct.query(5) << "\n"; // max(-5, 25)=25, 15
    lct.clear();

    return 0;
}
