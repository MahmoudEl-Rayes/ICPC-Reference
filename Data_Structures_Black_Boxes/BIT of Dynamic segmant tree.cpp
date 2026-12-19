// Fenwick Tree of Dynamic Segment Trees (Dynamic Range K-th & 2D Range Counting)
// Supports online point updates with range K-th smallest, range <= X count, predecessor/successor,
// and dynamic inversion counting in O(log N * log MAX_VAL).
//
// Indexing & Bounds:
// - Strictly 1-based array indices [1, n], inclusive range [L, R], 1-based K.
// - Value domain is [1, MAX_VAL] (default MAX_VAL = 1e9; shift or compress if values <= 0).
//
// Complexity:
// - Point Update: O(log N * log MAX_VAL).
// - get_kth / get_count_le: O(log N * log MAX_VAL).
// - Space: O((N + Q) * log N * log MAX_VAL) nodes (~12 bytes/node).
//
// Usage:
//   // Init: for (int i = 1; i <= n; i++) update_bit(i, a[i], 1);
//   // Point set a[idx] = X: update_bit(idx, a[idx], -1); a[idx] = X; update_bit(idx, a[idx], 1);
//   // K-th smallest in [L, R]:         int v = get_kth(L, R, K);
//   // Count in [L, R] with val in [X, Y]: int c = get_count_le(L, R, Y) - get_count_le(L, R, X - 1);
//   // Predecessor <= X in [L, R]:      int c = get_count_le(L, R, X); ans = c ? get_kth(L, R, c) : -1;
//   // Successor >= X in [L, R]:        int c = get_count_le(L, R, X - 1); ans = (c < R-L+1) ? get_kth(L, R, c+1) : -1;
//   // Dynamic inversions on a[idx]=X:  subtract (get_count_le(1,idx-1,MAX_VAL)-get_count_le(1,idx-1,old))
//   //                                  + get_count_le(idx+1,n,old-1), update, then add same for X.
//
// Traps & Tips:
// - MEMORY WARNING: tree[MAXN * 400] uses ~480 MB! Tune pool size to fit ML (e.g., 256 MB -> ~2e7 nodes),
//   and coordinate-compress values to [1, N + Q] to shrink log(MAX_VAL) from 30 to ~18 (~40% less memory).
// - Values MUST be in [1, MAX_VAL]; val <= 0 or val > MAX_VAL causes wrong paths / crash.
// - get_kth(L, R, K) assumes 1 <= K <= R - L + 1 (if K exceeds range size, returns MAX_VAL).
// - get_count_le(L, R, X) is safe for L == R + 1 (returns 0), but returns negative if L > R + 1.
// - Multi-testcase: reset root[1..n] = 0, zero tree[1..next_free_node - 1], and set next_free_node = 1.

#include <iostream>
#include <vector>

using namespace std;

const int MAXN = 100005;
const int MAX_VAL = 1e9; // The maximum possible value in the array

// A node in the Dynamic Segment Tree
struct Node {
    int count;       // Frequency of elements in this node's range
    int left_child;  // Pointer to the left child node
    int right_child; // Pointer to the right child node
} tree[MAXN * 400];  // Massive array to handle dynamic node allocation

int next_free_node = 1;
int root[MAXN]; // root[i] is the root of the Segment Tree for BIT index i
int a[MAXN];
int n;

// ========================================================================
// 1. UPDATES
// ========================================================================

void update_seg(int &node, int l, int r, int val, int delta) {
    if (!node) node = next_free_node++;
    tree[node].count += delta;
    if (l == r) return;

    int mid = l + (r - l) / 2;
    if (val <= mid) update_seg(tree[node].left_child, l, mid, val, delta);
    else update_seg(tree[node].right_child, mid + 1, r, val, delta);
}

void update_bit(int idx, int val, int delta) {
    for (; idx <= n; idx += idx & -idx) {
        update_seg(root[idx], 1, MAX_VAL, val, delta);
    }
}

// ========================================================================
// 2. QUERY: K-th Smallest Element
// ========================================================================

int query_kth(vector<int>& pos, vector<int>& neg, int l, int r, int k) {
    if (l == r) return l;

    int count_left = 0;
    for (int node : pos) count_left += tree[tree[node].left_child].count;
    for (int node : neg) count_left -= tree[tree[node].left_child].count;

    int mid = l + (r - l) / 2;
    if (count_left >= k) {
        for (int &node : pos) node = tree[node].left_child;
        for (int &node : neg) node = tree[node].left_child;
        return query_kth(pos, neg, l, mid, k);
    } else {
        for (int &node : pos) node = tree[node].right_child;
        for (int &node : neg) node = tree[node].right_child;
        return query_kth(pos, neg, mid + 1, r, k - count_left);
    }
}

int get_kth(int L, int R, int K) {
    vector<int> pos, neg;
    for (int i = R; i > 0; i -= i & -i) if (root[i]) pos.push_back(root[i]);
    for (int i = L - 1; i > 0; i -= i & -i) if (root[i]) neg.push_back(root[i]);
    return query_kth(pos, neg, 1, MAX_VAL, K);
}

// ========================================================================
// 3. QUERY: Count Elements <= X
// ========================================================================

int query_less_equal(vector<int>& pos, vector<int>& neg, int l, int r, int X) {
    if (l == r) {
        int count = 0;
        for (int node : pos) count += tree[node].count;
        for (int node : neg) count -= tree[node].count;
        return count;
    }

    int mid = l + (r - l) / 2;
    if (X <= mid) {
        for (int &node : pos) node = tree[node].left_child;
        for (int &node : neg) node = tree[node].left_child;
        return query_less_equal(pos, neg, l, mid, X);
    } else {
        int count_left = 0;
        for (int &node : pos) {
            count_left += tree[tree[node].left_child].count;
            node = tree[node].right_child;
        }
        for (int &node : neg) {
            count_left -= tree[tree[node].left_child].count;
            node = tree[node].right_child;
        }
        return count_left + query_less_equal(pos, neg, mid + 1, r, X);
    }
}

int get_count_le(int L, int R, int X) {
    if (X < 1) return 0;
    if (X >= MAX_VAL) X = MAX_VAL;

    vector<int> pos, neg;
    for (int i = R; i > 0; i -= i & -i) if (root[i]) pos.push_back(root[i]);
    for (int i = L - 1; i > 0; i -= i & -i) if (root[i]) neg.push_back(root[i]);
    return query_less_equal(pos, neg, 1, MAX_VAL, X);
}

// ========================================================================
// MAIN FUNCTION
// ========================================================================

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int q;
    if (!(cin >> n >> q)) return 0;

    for (int i = 1; i <= n; i++) {
        cin >> a[i];
        update_bit(i, a[i], 1);
    }

    while (q--) {
        int type;
        cin >> type;

        if (type == 1) {
            // Example Query: K-th smallest
            int L, R, K;
            cin >> L >> R >> K;
            cout << get_kth(L, R, K) << "\n";
        }
        else if (type == 2) {
            // Example Update
            int idx, new_val;
            cin >> idx >> new_val;

            update_bit(idx, a[idx], -1);
            a[idx] = new_val;
            update_bit(idx, a[idx], 1);
        }
    }

    return 0;
}