// Disjoint Sparse Table (Static O(1) Range Queries for ANY Associative Op)
// 0-based indexing, inclusive queries [l, r] (0 <= l <= r < n).
//
// WHAT IS IT?
//   A static divide-and-conquer table built over an array padded to a power of 2
//   (sz = 2^lg >= max(2, n)). Each level h (0 <= h < lg) partitions [0..sz-1] into
//   blocks of length 2^(h+1) with midpoint mid = start + 2^h:
//     - Left half  [start .. mid-1]: suffix aggregates ending at mid-1
//     - Right half [mid .. start+2^(h+1)-1]: prefix aggregates starting at mid
//
// WHEN TO USE OVER REGULAR SPARSE TABLE / SEGMENT TREE:
//   - Regular Sparse Table gives O(1) ONLY for idempotent ops (min, max, gcd, &, |)
//     and falls back to O(log N) for non-idempotent ops.
//   - Prefix sums/products require an inverse (impossible mod composite M or for matrices).
//   - Disjoint Sparse Table answers ANY associative operation in STRICT O(1) with ZERO
//     idempotence, ZERO commutativity, and ZERO inverse required!
//     Examples: product mod composite M, 2x2/KxK matrix multiplication, affine functions
//     f(x) = a*x + b, max subarray sum, polynomial hashing, semigroup merges.
//   - Static only: if updates are needed, use a Segment Tree instead.
//
// WHY `h = __lg(l ^ r)` WORKS (for l < r):
//   Consider the implicit binary divide-and-conquer tree over [0..sz-1].
//   Indices l and r have the same high bits above bit h = __lg(l ^ r), while bit h
//   of l is 0 and bit h of r is 1. Thus at level h, l and r lie in the SAME block of
//   size 2^(h+1), with l in its left half [start .. mid-1] and r in its right half
//   [mid .. start+2^(h+1)-1]. Therefore [l, r] splits into TWO DISJOINT pieces:
//     [l .. mid-1] (stored in st[h][l]) and [mid .. r] (stored in st[h][r]).
//   Notice every merged element lies strictly in [l, r], so padded indices >= n are
//   NEVER read by valid queries (even semigroups with no identity element work!).
//
// NON-COMMUTATIVE MERGE ORDER (CRITICAL):
//   - Left half  (going right-to-left): st[h][i] = merge(a[i], st[h][i + 1])
//   - Right half (going left-to-right): st[h][i] = merge(st[h][i - 1], a[i])
//   - Query [l, r] (l < r):             return merge(st[h][l], st[h][r])
//   This guarantees exact left-to-right evaluation: a[l] op a[l+1] op ... op a[r].

// Problem: Static O(1) range queries for any associative (even non-idempotent,
//          non-commutative) operation over an immutable array.
// Idea: Build lg levels of midpoint suffix/prefix tables; query [l, r] finds the unique
//       level h = __lg(l ^ r) where l and r straddle a block midpoint, then merges once.
// Traps:
//   - Always handle l == r separately before computing __lg(l ^ r) (since __lg(0) is UB!).
//   - Pad sz to at least 2 (power of 2) so lg >= 1 when n == 1.
//   - Do NOT swap argument order in merge() when the operation is non-commutative.
//   - For custom structs (e.g., matrices/affine), replace `ll` with your struct type.
// Complexity: Build O(N log N), Query O(1), Space O(N log N).
struct DisjointSparseTable {
    static constexpr ll MOD = 1000000000LL; // UPDATE: composite mod example (no inverse!)
    static constexpr ll ID = 1;             // UPDATE: dummy padding value

    int n, sz, lg;
    vector<ll> a;
    vector<vector<ll>> st;

    static ll merge(ll x, ll y) {
        return (x * y) % MOD; // UPDATE: any associative op (preserves left-to-right order)
    }

    DisjointSparseTable() : n(0), sz(0), lg(0) {}
    DisjointSparseTable(const vector<ll>& v) { build(v); }

    void build(const vector<ll>& v) {
        n = (int)v.size();
        if (n == 0) { sz = lg = 0; a.clear(); st.clear(); return; }
        sz = 2;
        lg = 1;
        while (sz < n) sz <<= 1, ++lg;
        a = v;
        a.resize(sz, ID);
        st.assign(lg, vector<ll>(sz));
        for (int h = 0; h < lg; ++h) {
            int half = 1 << h, len = half << 1;
            for (int start = 0; start < sz; start += len) {
                int mid = start + half;
                // Left half: suffixes going left -> merge(a[i], st[h][i + 1])
                st[h][mid - 1] = a[mid - 1];
                for (int i = mid - 2; i >= start; --i)
                    st[h][i] = merge(a[i], st[h][i + 1]);
                // Right half: prefixes going right -> merge(st[h][i - 1], a[i])
                st[h][mid] = a[mid];
                for (int i = mid + 1; i < start + len; ++i)
                    st[h][i] = merge(st[h][i - 1], a[i]);
            }
        }
    }

    // Strict O(1) query over inclusive [l, r] (0 <= l <= r < n)
    ll query(int l, int r) const {
        if (l == r) return a[l];
        int h = __lg(l ^ r);
        return merge(st[h][l], st[h][r]);
    }
};

// --- Non-commutative 2x2 Matrix DST helper for stress testing in main() ---
struct Mat2 {
    static constexpr ll M = 1000000007LL;
    ll v[2][2];
    static Mat2 ident() { return {{{1, 0}, {0, 1}}}; }
    bool operator==(const Mat2& o) const {
        return v[0][0] == o.v[0][0] && v[0][1] == o.v[0][1] &&
               v[1][0] == o.v[1][0] && v[1][1] == o.v[1][1];
    }
};

struct DisjointSparseTableMat {
    int n, sz, lg;
    vector<Mat2> a;
    vector<vector<Mat2>> st;

    static Mat2 merge(const Mat2& x, const Mat2& y) {
        Mat2 r = {{{0, 0}, {0, 0}}};
        for (int i = 0; i < 2; ++i)
            for (int k = 0; k < 2; ++k)
                for (int j = 0; j < 2; ++j)
                    r.v[i][j] = (r.v[i][j] + x.v[i][k] * y.v[k][j]) % Mat2::M;
        return r;
    }

    void build(const vector<Mat2>& v) {
        n = (int)v.size();
        if (n == 0) { sz = lg = 0; a.clear(); st.clear(); return; }
        sz = 2; lg = 1;
        while (sz < n) sz <<= 1, ++lg;
        a = v;
        a.resize(sz, Mat2::ident());
        st.assign(lg, vector<Mat2>(sz));
        for (int h = 0; h < lg; ++h) {
            int half = 1 << h, len = half << 1;
            for (int start = 0; start < sz; start += len) {
                int mid = start + half;
                st[h][mid - 1] = a[mid - 1];
                for (int i = mid - 2; i >= start; --i)
                    st[h][i] = merge(a[i], st[h][i + 1]);
                st[h][mid] = a[mid];
                for (int i = mid + 1; i < start + len; ++i)
                    st[h][i] = merge(st[h][i - 1], a[i]);
            }
        }
    }

    Mat2 query(int l, int r) const {
        if (l == r) return a[l];
        int h = __lg(l ^ r);
        return merge(st[h][l], st[h][r]);
    }
};
