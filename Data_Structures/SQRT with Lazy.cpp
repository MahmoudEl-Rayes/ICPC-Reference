// Zero-Based Square Root Decomposition with Lazy Propagation (Skeleton)
// Divides an array of size N into ~ sqrt(N) independent buckets of
// size sqrt(N). Supports range updates and range queries in O(sqrt(N)) time.
// Operates on strictly 0-BASED array indices and INCLUSIVE intervals [left, right].
//
// --- WHY USE LAZY SQRT OVER LAZY SEGTREE? ---
// A Lazy Segment Tree answers queries in O(log N), which is theoretically faster
// than O(sqrt(N)). However, Lazy SQRT Decomposition is essential when:
// 1. Hard-to-Merge Operations: The problem requires maintaining complex block states
//    (like a sorted vector inside each block for 2D counting) that cannot be combined
//    in O(1) time inside a Segment Tree node.
// 2. Heavy Block Rebuilding: Rebuilding a block of size sqrt(N) from scratch is
//    mathematically much simpler than propagating lazy tags down a tree.
// 3. Asymmetric Time Limits: You want O(1) whole-block updates and O(sqrt(N))
//    queries (or vice-versa).
//
// --- HOW TO WIRE UP THE BUCKET STRUCT ---
// To solve a specific problem (e.g., Range Add / Range Sum), implement the
// placeholder methods inside `Bucket` as follows:
//
// 1. `Bucket(int l, int r)`:
//    - Initialize `lazy = 0`, `sum = 0`.
//    - Loop `i` from `l` to `r` to compute the initial bucket state.
//
// 2. `void build()`:
//    - First, push `lazy` down to the actual array elements: `a[i] += lazy`.
//    - Reset `lazy = 0` and recompute aggregate values (e.g., `sum = 0; ...`).
//
// 3. `void update(const long long &val)` (Whole Bucket Update):
//    - Apply directly in O(1): `lazy += val; sum += (r - l + 1) * val;`
//
// 4. `void update(int start, int end, const long long &val)` (Partial Bucket):
//    - Push existing lazy tags first: call `build()`.
//    - Brute-force update the partial range: loop `i` from `start` to `end`, `a[i] += val`.
//    - Recompute the bucket aggregate: call `build()` again.
//
// 5. `long long query()` (Whole Bucket Query):
//    - Return the aggregate immediately in O(1): `return sum;`
//
// 6. `long long query(int start, int end)` (Partial Bucket Query):
//    - Iterate `i` from `start` to `end` and include `lazy`:
//      `long long res = 0; for(...) res += a[i] + lazy; return res;`
//
// Time Complexities:
// - Construction: O(N)
// - Range Update: O(sqrt(N))
// - Range Query:  O(sqrt(N))
//
// Space Complexity: O(N)
//
// Usage:
// SQRT_Decomposition sq(n);
// sq.update(1, 5, 10);      // Add 10 to inclusive range [1, 5]
// long long ans = sq.query(0, 4); // Query inclusive range [0, 4]
#include <bits/stdc++.h>
using namespace std;

// zero based SQRT_Decomposition with lazy propagation
class SQRT_Decomposition {
    struct Bucket {
        int l, r;
        long long lazy;
        Bucket(int l, int r) :
                l(l), r(r) {
            // set default value to lazy
            // build bucket for the first time
        }
        void build() {
            // update all bucket with lazy if have
            // rebuild the bucket
            // clear lazy
        }
        // update all bucket
        void update(const long long &val) {
            // just update lazy
        }
        // update range in bucket
        void update(int start, int end, const long long &val) {
            if (start == l && end == r) {
                update(val);
                return;
            }
            // update bucket
            // rebuild the bucket if need
        }
        // query about all bucket
        long long query() {
            // calc with lazy
            return 0;
        }
        // query about range in bucket
        long long query(int start, int end) {
            if (start == l && end == r)
                return query();
            // push lazy if have
            // calc
            return 0;
        }
    };

    int n, sqrtN;
    vector<Bucket> bucket;
    int begin(int idx) {
        return idx * sqrtN;
    }
    int end(int idx) {
        return min(sqrtN * (idx + 1), n) - 1;
    }
    int which_block(int idx) {
        return idx / sqrtN;
    }
public:
    SQRT_Decomposition(int n) {
        this->n = n;
        sqrtN = sqrt(n);
        for (int i = 0; i < n; i += sqrtN)
            bucket.push_back(Bucket(i, min(i + sqrtN, n) - 1));
    }

    void update(int left, int right, long long val) {
        int st = which_block(left), ed = which_block(right);
        bucket[st].update(left, min(bucket[st].r, right), val);
        for (int i = st + 1; i < ed; i++)
            bucket[i].update(val);
        if (st != ed)
            bucket[ed].update(bucket[ed].l, right, val);
    }

    long long query(int left, int right) {
        int st = which_block(left), ed = which_block(right);
        long long rt = bucket[st].query(left, min(bucket[st].r, right));
        for (int i = st + 1; i < ed; i++)
            rt += bucket[i].query();
        if (st != ed)
            rt += bucket[ed].query(bucket[ed].l, right);
        return rt;
    }
};