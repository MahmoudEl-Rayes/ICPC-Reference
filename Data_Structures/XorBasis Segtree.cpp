#include <bits/stdc++.h>
using namespace std;

const int MAX_BITS = 60;

struct XORBasis {
    long long basis[MAX_BITS];

    XORBasis() {
        memset(basis, 0, sizeof(basis));
    }

    void insert(long long x) {
        for (int i = MAX_BITS - 1; i >= 0; i--) {
            if ((x >> i) & 1) {
                if (!basis[i]) {
                    basis[i] = x;
                    return;
                }
                x ^= basis[i];
            }
        }
    }

    long long get_max(long long start_val = 0) {
        long long res = start_val;
        for (int i = MAX_BITS - 1; i >= 0; i--) {
            if ((res ^ basis[i]) > res) {
                res ^= basis[i];
            }
        }
        return res;
    }
};

XORBasis merge_basis(const XORBasis& a, const XORBasis& b) {
    XORBasis res = a;
    for (int i = MAX_BITS - 1; i >= 0; i--) {
        if (b.basis[i]) {
            res.insert(b.basis[i]);
        }
    }
    return res;
}

struct SegmentTree {
    int n;
    vector<XORBasis> tree;

    SegmentTree(int n, const vector<long long>& a) {
        this->n = n;
        tree.resize(4 * n);
        build(a, 1, 0, n - 1);
    }

    void build(const vector<long long>& a, int node, int start, int end) {
        if (start == end) {
            tree[node].insert(a[start]);
            return;
        }
        int mid = start + (end - start) / 2;
        build(a, 2 * node, start, mid);
        build(a, 2 * node + 1, mid + 1, end);

        tree[node] = merge_basis(tree[2 * node], tree[2 * node + 1]);
    }

    void update(int node, int start, int end, int idx, long long val) {
        if (start == end) {
            tree[node] = XORBasis();
            tree[node].insert(val);
            return;
        }

        int mid = start + (end - start) / 2;
        if (idx <= mid) {
            update(2 * node, start, mid, idx, val);
        } else {
            update(2 * node + 1, mid + 1, end, idx, val);
        }

        tree[node] = merge_basis(tree[2 * node], tree[2 * node + 1]);
    }

    XORBasis query(int node, int start, int end, int l, int r) {
        if (r < start || end < l) {
            return XORBasis();
        }
        if (l <= start && end <= r) {
            return tree[node];
        }

        int mid = start + (end - start) / 2;
        XORBasis left_res = query(2 * node, start, mid, l, r);
        XORBasis right_res = query(2 * node + 1, mid + 1, end, l, r);

        return merge_basis(left_res, right_res);
    }

    void update_point(int idx, long long val) {
        update(1, 0, n - 1, idx, val);
    }

    long long query_max_xor(int l, int r) {
        XORBasis res_basis = query(1, 0, n - 1, l, r);
        return res_basis.get_max();
    }
};

// Example Usage:
// int main() {
//     vector<long long> arr = {1, 2, 3, 4, 5, 6};
//     SegmentTree st(arr.size(), arr);
//     cout << st.query_max_xor(1, 4) << "\n";
//
//     st.update_point(3, 10); // Updates arr[3] to 10
//     cout << st.query_max_xor(1, 4) << "\n";
//
//     return 0;
// }
