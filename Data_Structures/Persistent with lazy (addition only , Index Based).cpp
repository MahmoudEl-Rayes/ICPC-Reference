// Persistent Segment Tree with Addition-Only Lazy Tag (Index-Based)
// Supports range-add updates and range-sum queries on any historical version.
// Lazy tags are NEVER pushed down onto shared nodes; accumulated carry is
// passed down during queries so queries allocate ZERO new nodes.
// 1-based closed intervals [l, r]. Index 0 is the empty/null node.
//
// Time:  build O(N), upd O(log N), qry O(log N)
// Space: O(N + Q log N)

#include <bits/stdc++.h>
using namespace std;

const int MAXN = 100005;
const int MAXQ = 100005;
const int MAXM = 4500005; // ~108 MB (24 bytes/node)

int lc[MAXM], rc[MAXM];
long long sum[MAXM], lz[MAXM];
long long arr[MAXN];
int nodes, root[MAXQ];

int build(int l, int r) {
    int u = ++nodes;
    lz[u] = 0;
    if (l == r) {
        lc[u] = rc[u] = 0;
        sum[u] = arr[l];
        return u;
    }
    int mid = (l + r) >> 1;
    lc[u] = build(l, mid);
    rc[u] = build(mid + 1, r);
    sum[u] = sum[lc[u]] + sum[rc[u]];
    return u;
}

int upd(int prev, int l, int r, int ql, int qr, long long val) {
    if (qr < l || r < ql) return prev;
    int u = ++nodes;
    lc[u] = lc[prev];
    rc[u] = rc[prev];
    sum[u] = sum[prev];
    lz[u] = lz[prev];
    if (ql <= l && r <= qr) {
        lz[u] += val;
        sum[u] += val * (r - l + 1);
        return u;
    }
    int mid = (l + r) >> 1;
    if (ql <= mid) lc[u] = upd(lc[prev], l, mid, ql, qr, val);
    if (qr > mid) rc[u] = upd(rc[prev], mid + 1, r, ql, qr, val);
    sum[u] = sum[lc[u]] + sum[rc[u]] + lz[u] * (r - l + 1);
    return u;
}

long long qry(int u, int l, int r, int ql, int qr, long long carry = 0) {
    if (!u || qr < l || r < ql) return 0;
    if (ql <= l && r <= qr) return sum[u] + carry * (r - l + 1);
    int mid = (l + r) >> 1;
    long long next_carry = carry + lz[u];
    long long res = 0;
    if (ql <= mid) res += qry(lc[u], l, mid, ql, qr, next_carry);
    if (qr > mid) res += qry(rc[u], mid + 1, r, ql, qr, next_carry);
    return res;
}
