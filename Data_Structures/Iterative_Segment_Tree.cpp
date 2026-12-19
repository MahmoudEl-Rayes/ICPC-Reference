// Iterative Segment Trees (0-based, Half-Open Intervals [l, r))
//
// INDEX (3 Essential Variations -- Iterative Lazy intentionally omitted;
//        for Range Update + Range Query, use recursive LazySegmentTree):
//   1. IterSegNonComm : Point Update + Range Query (2 * n array, ANY n,
//                       supports BOTH commutative and non-commutative ops).
//   2. IterSegRangePt : Range Update + Point Query (2 * n array, ANY n,
//                       commutative tag +, max, min, ^ or {time, val} assign,
//                       plus O(N) push_all() materialization).
//   3. IterSegWalk    : Power-of-2 padded O(log N) Iterative Binary Search /
//                       Segment Tree Walk (max_right, min_left, kth).
//
// WHY ITERATIVE?
//   - Zero recursion, 2 * n memory (Variations 1 & 2), ~3-5x faster than
//     recursive Segment Tree in tight time-limit problems.

// -----------------------------------------------------------------------------
// 1. IterSegNonComm: Point Update + Range Query (Commutative & Non-Commutative)
// -----------------------------------------------------------------------------
// Problem: Point assign a[p] = v and range fold a[l] op a[l+1] op ... op a[r-1]
//          for ANY associative op (Matrix Multiplication, Max Subarray Sum,
//          Polynomial Hashing, Affine Functions, or commutative +, min, max, gcd, ^).
// Idea: Store leaves at [n .. 2n-1] and parents at p >> 1 with NO power-of-2
//       padding required. Keep separate left/right accumulators resL, resR:
//         if (l & 1) resL = merge(resL, tr[l++]);
//         if (r & 1) resR = merge(tr[--r], resR);
//         return merge(resL, resR);
//       For commutative ops (+, min, max, gcd, ^), resL and resR collapse into
//       a single accumulator `res`.
// Traps:
//   - In upd(), ALWAYS write tr[p] = merge(tr[p << 1], tr[p << 1 | 1]).
//     NEVER write merge(tr[p], tr[p ^ 1]) -- that reverses child order when p is odd!
//   - Intervals are 0-based half-open [l, r). Empty query l == r returns ID.
//   - UPDATE: Replace Mat2 + merge() with ll (or MaxSub / Affine) for your problem.
// Complexity: Build O(N), Update O(log N), Query O(log N), Space O(N) (exact 2*N).

struct Mat2 {
    static constexpr ll M = 1000000007LL; // UPDATE
    ll a[2][2];

    static Mat2 id() { return {{{1, 0}, {0, 1}}}; }

    bool operator==(const Mat2& o) const {
        return a[0][0] == o.a[0][0] && a[0][1] == o.a[0][1] &&
               a[1][0] == o.a[1][0] && a[1][1] == o.a[1][1];
    }
};

struct IterSegNonComm {
    int n;
    vector<Mat2> tr;

    static Mat2 merge(const Mat2& x, const Mat2& y) {
        Mat2 r = {{{0, 0}, {0, 0}}};
        for (int i = 0; i < 2; ++i)
            for (int k = 0; k < 2; ++k)
                for (int j = 0; j < 2; ++j)
                    r.a[i][j] = (r.a[i][j] + x.a[i][k] * y.a[k][j]) % Mat2::M;
        return r;
    }

    IterSegNonComm() : n(0) {}
    IterSegNonComm(int n_) { init(n_); }

    void init(int n_) {
        n = n_;
        tr.assign(2 * n, Mat2::id());
    }

    void build(const vector<Mat2>& v) {
        n = (int)v.size();
        tr.assign(2 * n, Mat2::id());
        for (int i = 0; i < n; ++i) tr[n + i] = v[i];
        for (int i = n - 1; i >= 1; --i)
            tr[i] = merge(tr[i << 1], tr[i << 1 | 1]);
    }

    void upd(int p, const Mat2& val) {
        for (tr[p += n] = val; p >>= 1; )
            tr[p] = merge(tr[p << 1], tr[p << 1 | 1]);
    }

    // Half-open [l, r), exact left-to-right order.
    // For commutative ops, merge both branches into a single `res`.
    Mat2 qry(int l, int r) const {
        Mat2 resL = Mat2::id(), resR = Mat2::id();
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) resL = merge(resL, tr[l++]);
            if (r & 1) resR = merge(tr[--r], resR);
        }
        return merge(resL, resR);
    }
};

// -----------------------------------------------------------------------------
// 2. IterSegRangePt: Range Update + Point Query
// -----------------------------------------------------------------------------
// Problem: Range update on 0-based [l, r) with a commutative/associative tag
//          (+, max, min, ^, OR max on pair<int, ll>{++time, val} for Range Assign!)
//          and point query at index p.
// Idea: Dual of IterSegNonComm. Range update decomposes [l, r) into O(log N)
//       disjoint nodes and combines the tag onto them; point query walks p += n
//       up to root 1 combining every ancestor tag. push_all() pushes all internal
//       tags down in topological order 1..n-1 in O(N) total time.
// Traps:
//   - Tag op MUST be commutative & associative (since ancestor tags are combined
//     bottom-up without timestamps). For Range Assign, store pair<int, ll>{time, val}
//     with max() and ID = {0, init_val}.
//   - After push_all(), final values sit in tr[n + i] (and internal tags reset to ID,
//     so further upd/qry calls remain valid).
// Complexity: Update O(log N), Point Query O(log N), push_all O(N), Space O(N).

struct IterSegRangePt {
    static constexpr ll ID = 0; // UPDATE: 0 (+ / ^), -4e18 (chmax), +4e18 (chmin)
    int n;
    vector<ll> tr;

    static ll combine(ll a, ll b) {
        return a + b;       // UPDATE: a + b | max(a, b) | min(a, b) | a ^ b
    }

    IterSegRangePt() : n(0) {}
    IterSegRangePt(int n_) { init(n_); }

    void init(int n_) {
        n = n_;
        tr.assign(2 * n, ID);
    }

    void build(const vector<ll>& v) {
        n = (int)v.size();
        tr.assign(2 * n, ID);
        for (int i = 0; i < n; ++i) tr[n + i] = v[i];
    }

    // Apply tag v to half-open [l, r)
    void upd(int l, int r, ll v) {
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) { tr[l] = combine(tr[l], v); ++l; }
            if (r & 1) { --r; tr[r] = combine(tr[r], v); }
        }
    }

    ll qry(int p) const {
        ll res = ID;
        for (p += n; p > 0; p >>= 1) res = combine(res, tr[p]);
        return res;
    }

    // Materialize all final leaf values into tr[n .. 2n-1] in O(N)
    void push_all() {
        for (int i = 1; i < n; ++i) {
            tr[i << 1]     = combine(tr[i << 1],     tr[i]);
            tr[i << 1 | 1] = combine(tr[i << 1 | 1], tr[i]);
            tr[i] = ID;
        }
    }
};

// -----------------------------------------------------------------------------
// 3. IterSegWalk: Iterative Binary Search / Segment Tree Walk (O(log N))
// -----------------------------------------------------------------------------
// Problem: Find the longest prefix/suffix from l/r satisfying a monotone
//          predicate (max_right, min_left) or the 0-indexed k-th element in a
//          non-negative frequency tree (kth), in strict O(log N) with NO recursion.
// Idea: Pad size up to a power of 2 (sz >= max(1, n)) with identity leaves so
//       every internal node represents a clean power-of-2 block. Climb right
//       (or left) while the combined aggregate satisfies ok(), then descend once
//       into the first failing block to pinpoint the exact boundary index.
// Traps:
//   - Power-of-2 padding is MANDATORY for iterative walk (unlike Variations 1 & 2).
//   - Predicate ok(sm, target) MUST be monotone and satisfy ok(ID, target) == true
//     (e.g., for non-negative sums: ok(sm, target) = (sm <= target) with target >= 0;
//     for range max: merge = max, ID = -4e18, ok(sm, target) = (sm < target)).
//   - kth(k) requires non-negative leaf weights (frequency/sum tree); returns n
//     if total sum <= k.
// Complexity: Build O(N), Update/Query/max_right/min_left/kth O(log N), Space O(N).

struct IterSegWalk {
    static constexpr ll ID = 0; // UPDATE: 0 (sum), -4e18 (max), +4e18 (min)
    int n, sz;
    vector<ll> tr;

    static ll merge(ll a, ll b) {
        return a + b;       // UPDATE: a + b | max(a, b) | min(a, b)
    }

    static bool ok(ll sm, ll target) {
        return sm <= target; // UPDATE: sm <= target (sum) | sm < target (max)
    }

    IterSegWalk() : n(0), sz(1) {}
    IterSegWalk(int n_) { init(n_); }

    void init(int n_) {
        n = n_;
        sz = 1;
        while (sz < n) sz <<= 1;
        tr.assign(2 * sz, ID);
    }

    void build(const vector<ll>& v) {
        init((int)v.size());
        for (int i = 0; i < n; ++i) tr[sz + i] = v[i];
        for (int i = sz - 1; i >= 1; --i)
            tr[i] = merge(tr[i << 1], tr[i << 1 | 1]);
    }

    void upd(int p, ll val) {
        for (tr[p += sz] = val; p >>= 1; )
            tr[p] = merge(tr[p << 1], tr[p << 1 | 1]);
    }

    ll qry(int l, int r) const {
        ll resL = ID, resR = ID;
        for (l += sz, r += sz; l < r; l >>= 1, r >>= 1) {
            if (l & 1) resL = merge(resL, tr[l++]);
            if (r & 1) resR = merge(tr[--r], resR);
        }
        return merge(resL, resR);
    }

    // Largest r in [l, n] such that ok(qry(l, r), target) is true.
    int max_right(int l, ll target) const {
        if (l == n) return n;
        l += sz;
        ll sm = ID;
        do {
            while ((l & 1) == 0) l >>= 1;
            if (!ok(merge(sm, tr[l]), target)) {
                while (l < sz) {
                    l <<= 1;
                    if (ok(merge(sm, tr[l]), target)) {
                        sm = merge(sm, tr[l]);
                        ++l;
                    }
                }
                return l - sz;
            }
            sm = merge(sm, tr[l]);
            ++l;
        } while ((l & -l) != l);
        return n;
    }

    // Smallest l in [0, r] such that ok(qry(l, r), target) is true.
    int min_left(int r, ll target) const {
        if (r == 0) return 0;
        r += sz;
        ll sm = ID;
        do {
            --r;
            while (r > 1 && (r & 1)) r >>= 1;
            if (!ok(merge(tr[r], sm), target)) {
                while (r < sz) {
                    r = (r << 1) | 1;
                    if (ok(merge(tr[r], sm), target)) {
                        sm = merge(tr[r], sm);
                        --r;
                    }
                }
                return r + 1 - sz;
            }
            sm = merge(tr[r], sm);
        } while ((r & -r) != r);
        return 0;
    }

    // 0-indexed k-th element in a non-negative sum/frequency tree.
    // Returns smallest idx in [0, n) with sum[0..idx] > k, or n if tr[1] <= k.
    int kth(ll k) const {
        if (k < 0 || tr[1] <= k) return n;
        int u = 1;
        while (u < sz) {
            u <<= 1;
            if (tr[u] <= k) {
                k -= tr[u];
                ++u;
            }
        }
        return u - sz;
    }
};

// --- Stress-Test Variants for IterSegRangePt (chmax & {time, val} assign) ---
struct IterSegRangeChmax {
    static constexpr ll ID = -(ll)4e18;
    int n;
    vector<ll> tr;
    void init(int n_) { n = n_; tr.assign(2 * n, ID); }
    void upd(int l, int r, ll v) {
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) { tr[l] = max(tr[l], v); ++l; }
            if (r & 1) { --r; tr[r] = max(tr[r], v); }
        }
    }
    ll qry(int p) const {
        ll res = ID;
        for (p += n; p > 0; p >>= 1) res = max(res, tr[p]);
        return res;
    }
    void push_all() {
        for (int i = 1; i < n; ++i) {
            tr[i << 1]     = max(tr[i << 1],     tr[i]);
            tr[i << 1 | 1] = max(tr[i << 1 | 1], tr[i]);
            tr[i] = ID;
        }
    }
};

struct IterSegRangeAssign {
    int n, cur_time;
    vector<pair<int, ll>> tr;
    void init(int n_, ll init_val = 0) {
        n = n_;
        cur_time = 0;
        tr.assign(2 * n, {-1, 0});
        for (int i = 0; i < n; ++i) tr[n + i] = {0, init_val};
    }
    void upd(int l, int r, ll val) {
        pair<int, ll> v = {++cur_time, val};
        for (l += n, r += n; l < r; l >>= 1, r >>= 1) {
            if (l & 1) { tr[l] = max(tr[l], v); ++l; }
            if (r & 1) { --r; tr[r] = max(tr[r], v); }
        }
    }
    ll qry(int p) const {
        pair<int, ll> res = {-1, 0};
        for (p += n; p > 0; p >>= 1) res = max(res, tr[p]);
        return res.second;
    }
    void push_all() {
        for (int i = 1; i < n; ++i) {
            tr[i << 1]     = max(tr[i << 1],     tr[i]);
            tr[i << 1 | 1] = max(tr[i << 1 | 1], tr[i]);
            tr[i] = {-1, 0};
        }
    }
};

struct IterSegWalkMax {
    static constexpr ll ID = -(ll)4e18;
    int n, sz;
    vector<ll> tr;
    void build(const vector<ll>& v) {
        n = (int)v.size();
        sz = 1;
        while (sz < n) sz <<= 1;
        tr.assign(2 * sz, ID);
        for (int i = 0; i < n; ++i) tr[sz + i] = v[i];
        for (int i = sz - 1; i >= 1; --i) tr[i] = max(tr[i << 1], tr[i << 1 | 1]);
    }
    int max_right(int l, ll target) const { // max < target
        if (l == n) return n;
        l += sz;
        ll sm = ID;
        do {
            while ((l & 1) == 0) l >>= 1;
            if (max(sm, tr[l]) >= target) {
                while (l < sz) {
                    l <<= 1;
                    if (max(sm, tr[l]) < target) { sm = max(sm, tr[l]); ++l; }
                }
                return l - sz;
            }
            sm = max(sm, tr[l]);
            ++l;
        } while ((l & -l) != l);
        return n;
    }
};
