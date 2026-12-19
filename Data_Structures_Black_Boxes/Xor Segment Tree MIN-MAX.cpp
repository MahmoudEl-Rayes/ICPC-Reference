// XOR Segment Tree (MIN/MAX over XOR-Shifted Indices with Logical-Index Updates)
// Variant of Xor Segment Tree.cpp whose solve() demonstrates logical-index updates
// (physical_idx = idx ^ global_xor) paired with cumulative global XOR shifts.
//
// Indexing & Bounds:
// - Strictly 0-based indices [0, N - 1], INCLUSIVE query interval [L, R].
// - N = 1 << K MUST be a power of 2 >= array size; pad indices [n..N-1] with INF.
// - XOR mask X must satisfy 0 <= X < N; initial `layer` MUST be K - 1.
//
// Complexity:
// - Build: O(N), Point Update: O(log N), XOR-Shifted Range Query: O(log N).
// - Space: O(4 * N) (~4 MB for K = 17, N = 131072).
//
// Usage:
//   static XORMinSegmentTree st;                 // Global or static (do NOT allocate 4 MB on stack!)
//   for (int i = 0; i < N; i++) a[i] = (i < n ? arr[i] : INF);
//   st.build(1, 0, N - 1);
//   st.upd(1, 0, N - 1, idx ^ global_xor, val);  // Logical index update
//   long long ans = st.query(1, 0, N - 1, L, R, X ^ global_xor, K - 1);
//
// Traps & Tips:
// - Always keep st static/global (4 MB local struct overflows the stack).
// - Always pass `X ^ global_xor` to query() whenever Type 3 global XOR shifts are active.
// - Always build over [0, N - 1] (full 2^K), NOT [0, n - 1].
// - For MAX queries: change INF to -1e18 and min() to max() (for SUM: identity 0 and +).
// - Only valid for commutative ops (min/max/sum/xor/gcd), NOT order-sensitive ops (subarray max).

#include <bits/stdc++.h>
using namespace std;

// Set K such that 2^K is strictly greater than the maximum possible N.
// For N <= 10^5, K = 17 (2^17 = 131072)
const int K = 17;
const int N = (1 << K);
const long long INF = 1e18; // Use -INF for MAX queries
using T = long long;

T a[N];

struct XORMinSegmentTree {
    T t[4 * N];

    XORMinSegmentTree() {
        fill(t, t + 4 * N, INF);
    }

    // b = 0, e = N - 1
    void build(int n, int b, int e) {
        if (b == e) {
            t[n] = a[b];
            return;
        }
        int mid = (b + e) >> 1, l = n << 1, r = l | 1;
        build(l, b, mid);
        build(r, mid + 1, e);
        t[n] = min(t[l], t[r]); // Change to max() for Maximum queries
    }

    // Standard Point Update: Updates the PHYSICAL index `i` to value `val`
    void upd(int n, int b, int e, int i, T val) {
        if (b == e) {
            t[n] = val; // or += val depending on problem requirements
            return;
        }
        int mid = (b + e) >> 1, l = n << 1, r = l | 1;
        if (i <= mid) upd(l, b, mid, i, val);
        else upd(r, mid + 1, e, i, val);

        t[n] = min(t[l], t[r]); // Change to max() for Maximum queries
    }

    // Range Query with global XOR shift `x`
    // Initial call: query(1, 0, N - 1, L, R, X, K - 1)
    T query(int n, int b, int e, int i, int j, int x, int layer) {
        // Out of bounds
        if (i > j || b > j || e < i) return INF;

        // If fully covered, the MIN is invariant!
        if (b >= i && e <= j) return t[n];

        int mid = (b + e) >> 1, l = n << 1, r = l | 1;

        // If current bit is 0, Logical halves match Physical halves
        if (!(x >> layer & 1)) {
            return min(query(l, b, mid, i, j, x, layer - 1),
                       query(r, mid + 1, e, i, j, x, layer - 1));
        }
            // If current bit is 1, the Physical halves are SWAPPED!
        else {
            int i1 = max(i, b), j1 = min(j, mid);
            int i2 = max(i, mid + 1), j2 = min(j, e);

            int half = mid + 1 - b; // Shift offset
            T ans = INF;

            if (i1 <= j1) {
                // Route to physical right (r), shift bounds forward
                ans = min(ans, query(r, mid + 1, e, i1 + half, j1 + half, x, layer - 1));
            }
            if (i2 <= j2) {
                // Route to physical left (l), shift bounds backward
                ans = min(ans, query(l, b, mid, i2 - half, j2 - half, x, layer - 1));
            }
            return ans;
        }
    }
};

// ============================================================================
// MAIN FUNCTION (Usage Example)
// ============================================================================
void solve() {
    int n, q;
    if (!(cin >> n >> q)) return;

    // 1. Read input and handle PADDING
    for (int i = 0; i < N; i++) {
        if (i < n) {
            cin >> a[i]; // Read actual array values
        } else {
            a[i] = INF;  // Pad the rest of the 2^K array with INF (or -INF for max)
        }
    }

    // 2. Initialize and Build
    static XORMinSegmentTree st;
    st.build(1, 0, N - 1); // Note: We build using N (131072), NOT n.

    // 3. Process Queries
    int global_xor = 0; // Sometimes problems ask you to accumulate XOR shifts over time

    while (q--) {
        int type;
        cin >> type;

        if (type == 1) {
            // Update: change value at 1-based index 'idx' to 'val'
            int idx;
            long long val;
            cin >> idx >> val;
            idx--; // Convert 1-based to 0-based

            // Note: If the array is currently XOR-shifted globally and the problem
            // says "update the element currently at index idx", the actual physical
            // element in the array is at (idx ^ global_xor). Read problem carefully!
            int physical_idx = idx ^ global_xor;

            st.upd(1, 0, N - 1, physical_idx, val);
        }
        else if (type == 2) {
            // Query: Find minimum in 1-based range [L, R] with XOR mask X
            int L, R, X;
            cin >> L >> R >> X;
            L--; R--; // Convert 1-based to 0-based closed interval [L, R]

            // Query requires: root_node=1, bounds=[0, N-1], query=[L, R], mask=X, layer=K-1
            long long ans = st.query(1, 0, N - 1, L, R, X ^ global_xor, K - 1);
            cout << ans << "\n";
        }
        else if (type == 3) {
            // Global XOR update: "XOR all indices by X"
            int X;
            cin >> X;
            global_xor ^= X;
            // We don't update the tree! We just pass `global_xor` into future queries.
        }
    }
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}