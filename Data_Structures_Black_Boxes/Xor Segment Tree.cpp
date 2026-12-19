// XOR Segment Tree (Range MIN/MAX/SUM/XOR over XOR-Shifted Indices A[p ^ X])
// Answers "min_{L <= p <= R} A[p ^ X]" with point updates and O(1) global XOR shifts.
// Works for ANY commutative/associative op (min, max, sum, xor, gcd) because full-node
// aggregates are invariant under internal XOR permutations (only O(N) space needed!).
//
// Indexing & Bounds:
// - Strictly 0-based indices [0, N - 1], INCLUSIVE query interval [L, R].
// - N MUST be a power of 2: N = 1 << K >= array size (pad unused slots [n..N-1] with INF).
// - XOR mask X must satisfy 0 <= X < N; initial `layer` argument MUST be K - 1.
//
// Complexity:
// - Build: O(N), Point Update: O(log N), XOR-Shifted Range Query: O(log N).
// - Space: O(4 * N) (~4 MB for K = 17, N = 131072).
//
// Usage:
//   static XORMinSegmentTree st;                 // Global or static (4 MB - do NOT put on stack!)
//   for (int i = 0; i < N; i++) a[i] = (i < n ? arr[i] : INF);
//   st.build(1, 0, N - 1);
//   st.upd(1, 0, N - 1, idx ^ global_xor, val);  // Update logical idx (or physical idx directly)
//   long long ans = st.query(1, 0, N - 1, L, R, X ^ global_xor, K - 1);
//
// Traps & Tips:
// - NEVER declare XORMinSegmentTree as a local stack variable (~4 MB causes stack overflow!).
// - Always build on [0, N - 1] (the full power of 2), NEVER on [0, n - 1], or XOR swaps break.
// - Check whether updates refer to PHYSICAL index `idx` or LOGICAL index `idx ^ global_xor`.
// - For MAX queries: change INF to -1e18 and min() to max() (for SUM: identity 0 and +).
// - For NON-COMMUTATIVE ops (e.g., max subarray sum under XOR shift), O(N) is insufficient;
//   you need O(N log N) XOR Segment Tree storing all 2^layer permutations per node.

#include <bits/stdc++.h>
using namespace std;

// Set K such that 2^K > max(N). For N = 10^5, K = 17 (131072)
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

    // Call with: build(1, 0, N - 1)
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
            t[n] = val; // or += val depending on problem
            return;
        }
        int mid = (b + e) >> 1, l = n << 1, r = l | 1;
        if (i <= mid) upd(l, b, mid, i, val);
        else upd(r, mid + 1, e, i, val);

        t[n] = min(t[l], t[r]);
    }

    // Range Query with global XOR shift `x`
    // Call with: query(1, 0, N - 1, L, R, X, K - 1)
    T query(int n, int b, int e, int i, int j, int x, int layer) {
        if (i > j || b > j || e < i) return INF;

        // If fully covered, the MIN is invariant! No matter how 'x'
        // scrambles the internal elements, the overall minimum is the same.
        if (b >= i && e <= j) return t[n];

        int mid = (b + e) >> 1, l = n << 1, r = l | 1;

        // If current bit is 0, Logical halves match Physical halves
        if (!(x >> layer & 1)) {
            return min(query(l, b, mid, i, j, x, layer - 1),
                       query(r, mid + 1, e, i, j, x, layer - 1));
        }
            // If current bit is 1, the Physical halves are SWAPPED!
        else {
            // Logical left half [b, mid] maps to Physical right half
            int i1 = max(i, b), j1 = min(j, mid);
            // Logical right half [mid+1, e] maps to Physical left half
            int i2 = max(i, mid + 1), j2 = min(j, e);

            int half = mid + 1 - b; // Shift offset
            T ans = INF;

            if (i1 <= j1) {
                // Route to physical right (r), shift bounds forward by 'half'
                ans = min(ans, query(r, mid + 1, e, i1 + half, j1 + half, x, layer - 1));
            }
            if (i2 <= j2) {
                // Route to physical left (l), shift bounds backward by 'half'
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

    // 1. Read actual array and PAD the rest with INF
    for (int i = 0; i < N; i++) {
        if (i < n) cin >> a[i];
        else a[i] = INF; // Padding ensures out-of-bounds indices never win min()
    }

    // 2. Build the tree on the FULL power-of-2 size (N), not n
    static XORMinSegmentTree st;
    st.build(1, 0, N - 1);

    int global_xor = 0; // Tracks cumulative XOR operations if problem requires it

    while (q--) {
        int type;
        cin >> type;

        if (type == 1) { // Point Update
            int physical_idx;
            long long val;
            cin >> physical_idx >> val;

            physical_idx--; // Convert 1-based input to 0-based

            // Note: If the problem says "update the logical index idx",
            // you must apply the global_xor to find its physical location:
            // physical_idx = logical_idx ^ global_xor;

            st.upd(1, 0, N - 1, physical_idx, val);
        }
        else if (type == 2) { // Range Query
            int L, R, X;
            cin >> L >> R >> X;

            L--; R--; // Convert 1-based input to 0-based closed interval [L, R]

            // Apply cumulative XOR if the problem accumulates shifts over time
            int effective_xor = X ^ global_xor;

            // layer ALWAYS starts at K - 1
            long long ans = st.query(1, 0, N - 1, L, R, effective_xor, K - 1);
            cout << ans << "\n";
        }
        else if (type == 3) { // Global XOR Update
            int X;
            cin >> X;
            global_xor ^= X;
            // We do NOT rebuild the tree! We just track it.
        }
    }
}

int main() {
    // Fast I/O
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}