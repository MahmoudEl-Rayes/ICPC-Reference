// 3D Mo's Algorithm (Offline Mo's with Point Updates)
// Default problem: range [l, r] distinct element count with point updates.
// Block size B ~ cbrt(2 * N^2) (~ N^(2/3)); queries sorted by (l / B, r / B, t)
// with alternating r-block and t-axis order to minimize pointer movement.
// 1-based indexing. Values must lie in [0..MAXV - 1] (coordinate-compress if > 1e6).
//
// Time:  O((N + Q) * N^(2/3)) with B ~ N^(2/3)
// Space: O(N + Q + MAXV)

#include <bits/stdc++.h>
using namespace std;

const int MAXN = 100005;
const int MAXQ = 100005;
const int MAXV = 1000005;

struct Query {
    int l, r, t, id;
};

struct Upd {
    int pos, prev_val, new_val;
};

int arr[MAXN], init_arr[MAXN];
int freq[MAXV];
int ans[MAXQ];
Query qs[MAXQ];
Upd upds[MAXQ];
int blk_sz, cur_l, cur_r, cur_t, cur_ans;
int q_cnt, u_cnt;

bool cmp_query(const Query &a, const Query &b) {
    int ba = a.l / blk_sz, bb = b.l / blk_sz;
    if (ba != bb) return ba < bb;
    int ra = a.r / blk_sz, rb = b.r / blk_sz;
    if (ra != rb) return (ba & 1) ? (ra > rb) : (ra < rb);
    return (ra & 1) ? (a.t > b.t) : (a.t < b.t);
}

void add_val(int val) {
    if (freq[val]++ == 0) ++cur_ans;
}

void rem_val(int val) {
    if (--freq[val] == 0) --cur_ans;
}

void apply_upd(int idx, bool forward) {
    int pos = upds[idx].pos;
    int val = forward ? upds[idx].new_val : upds[idx].prev_val;
    if (cur_l <= pos && pos <= cur_r) {
        rem_val(arr[pos]);
        add_val(val);
    }
    arr[pos] = val;
}

void solve_3d_mo(int n) {
    blk_sz = max(1, (int)cbrt(2.0 * n * n));
    for (int i = 1; i <= n; ++i) arr[i] = init_arr[i];
    sort(qs, qs + q_cnt, cmp_query);

    cur_l = 1;
    cur_r = 0;
    cur_t = 0;
    cur_ans = 0;

    for (int i = 0; i < q_cnt; ++i) {
        while (cur_l > qs[i].l) add_val(arr[--cur_l]);
        while (cur_r < qs[i].r) add_val(arr[++cur_r]);
        while (cur_l < qs[i].l) rem_val(arr[cur_l++]);
        while (cur_r > qs[i].r) rem_val(arr[cur_r--]);
        while (cur_t < qs[i].t) apply_upd(++cur_t, true);
        while (cur_t > qs[i].t) apply_upd(cur_t--, false);
        ans[qs[i].id] = cur_ans;
    }

    // Reset freq[] cleanly in O(N) for multi-testcase safety
    while (cur_l <= cur_r) rem_val(arr[cur_l++]);
}
