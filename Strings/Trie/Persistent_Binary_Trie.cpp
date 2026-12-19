// Persistent Binary Trie (Index-Based Array Pool)
// Supports range [l, r] XOR queries over a 1-based array a[1..n] using prefix
// roots root[l - 1] and root[r]: max_xor, min_xor, count_less_xor, kth_xor.
// Valid values: 0 <= x <= (1LL << (BITS + 1)) - 1 (BITS = 30 covers [0, 2^31-1]).
//
// Time:  insert_val / max_xor / min_xor / count_less_xor / kth_xor: O(BITS)
// Space: O(N * BITS)

#include <bits/stdc++.h>
using namespace std;

const int MAXN = 200005;
const int BITS = 30;
const int MAXM = MAXN * (BITS + 2); // ~6.4M nodes, ~77 MB (12 bytes/node)

int ch[MAXM][2], cnt[MAXM], root[MAXN], nodes;

void init_trie() {
    nodes = 0;
    ch[0][0] = ch[0][1] = cnt[0] = 0;
    root[0] = 0;
}

int insert_val(int prev_root, int x) {
    int new_root = ++nodes;
    int cur = new_root, prev = prev_root;
    ch[cur][0] = ch[prev][0];
    ch[cur][1] = ch[prev][1];
    cnt[cur] = cnt[prev] + 1;
    for (int b = BITS; b >= 0; --b) {
        int bit = (x >> b) & 1;
        int nxt = ++nodes;
        int p_nxt = ch[prev][bit];
        ch[cur][bit] = nxt;
        ch[nxt][0] = ch[p_nxt][0];
        ch[nxt][1] = ch[p_nxt][1];
        cnt[nxt] = cnt[p_nxt] + 1;
        cur = nxt;
        prev = p_nxt;
    }
    return new_root;
}

// Returns max(a[i] ^ x) for i in [l, r], or -1 if empty
int max_xor(int l, int r, int x) {
    int u = root[l - 1], v = root[r];
    if (cnt[v] - cnt[u] <= 0) return -1;
    int res = 0;
    for (int b = BITS; b >= 0; --b) {
        int bit = (x >> b) & 1;
        int want = bit ^ 1;
        if (cnt[ch[v][want]] - cnt[ch[u][want]] > 0) {
            res |= (1 << b);
            u = ch[u][want];
            v = ch[v][want];
        } else {
            u = ch[u][bit];
            v = ch[v][bit];
        }
    }
    return res;
}

// Returns min(a[i] ^ x) for i in [l, r], or -1 if empty
int min_xor(int l, int r, int x) {
    int u = root[l - 1], v = root[r];
    if (cnt[v] - cnt[u] <= 0) return -1;
    int res = 0;
    for (int b = BITS; b >= 0; --b) {
        int bit = (x >> b) & 1;
        if (cnt[ch[v][bit]] - cnt[ch[u][bit]] > 0) {
            u = ch[u][bit];
            v = ch[v][bit];
        } else {
            res |= (1 << b);
            u = ch[u][bit ^ 1];
            v = ch[v][bit ^ 1];
        }
    }
    return res;
}

// Returns count of i in [l, r] such that (a[i] ^ x) < lim
int count_less_xor(int l, int r, int x, int lim) {
    if (lim <= 0) return 0;
    int u = root[l - 1], v = root[r];
    if (cnt[v] - cnt[u] <= 0) return 0;
    int res = 0;
    for (int b = BITS; b >= 0; --b) {
        if (cnt[v] - cnt[u] <= 0) break;
        int xb = (x >> b) & 1;
        int lb = (lim >> b) & 1;
        if (lb == 1) {
            res += cnt[ch[v][xb]] - cnt[ch[u][xb]];
            u = ch[u][xb ^ 1];
            v = ch[v][xb ^ 1];
        } else {
            u = ch[u][xb];
            v = ch[v][xb];
        }
    }
    return res;
}

// Returns k-th smallest (1-indexed) value of (a[i] ^ x) for i in [l, r], or -1
int kth_xor(int l, int r, int x, int k) {
    int u = root[l - 1], v = root[r];
    if (k < 1 || k > cnt[v] - cnt[u]) return -1;
    int res = 0;
    for (int b = BITS; b >= 0; --b) {
        int bit = (x >> b) & 1;
        int zero_cnt = cnt[ch[v][bit]] - cnt[ch[u][bit]];
        if (k <= zero_cnt) {
            u = ch[u][bit];
            v = ch[v][bit];
        } else {
            k -= zero_cnt;
            res |= (1 << b);
            u = ch[u][bit ^ 1];
            v = ch[v][bit ^ 1];
        }
    }
    return res;
}
