// MAX PATH-PREFIX XOR (HLD + PERSISTENT TRIE)
//
// Problem:
// Given a weighted tree, answer Q queries (u, v):
// Find a node x on the simple path between u and v such that the XOR sum of
// edges on the path from u to x is maximized.
//
// Idea:
// 1. Tree XOR Trick: PathXOR(u, x) = xorRoot[u] ^ xorRoot[x].
//    For fixed u, maximize xorRoot[u] ^ xorRoot[x] over x on path(u, v).
// 2. HLD flattens path(u, v) into O(log N) contiguous array segments [L, R].
// 3. Persistent Trie answers max XOR with a constant over subarray [L, R].
//
// Complexity:
// - Preprocessing: O(N * 30)
// - Query: O(Q * log N * 30)
// - Space: O(N * 30)

#include <bits/stdc++.h>
using namespace std;
typedef long long ll;

const int N = 100000 + 5;
const int MAXBIT = 29;         // Max bits for values
const int MAXTR = 32 * N;      // Space for Persistent Trie

// Graph & HLD arrays
int n, q;
vector<pair<int, int>> g[N];
int parentArr[N], depthArr[N], heavy[N], sz[N];
int headArr[N], pos[N], curPos;
int xorRoot[N];
int baseVal[N]; // Flattened tree values mapped by HLD

// Persistent Trie arrays
int lc[MAXTR], rc[MAXTR], cntT[MAXTR], totT;
int rootTrie[N];

// ==========================================
// FAST I/O SETUP
// ==========================================
void PRE() {
    ios_base::sync_with_stdio(false);
    cin.tie(0);
    cout.tie(0);
}

// ==========================================
// PERSISTENT TRIE OPERATIONS
// ==========================================
int newNode() {
    ++totT;
    lc[totT] = rc[totT] = cntT[totT] = 0;
    return totT;
}

int insertTrie(int prev, int val) {
    int cur = newNode();
    lc[cur] = lc[prev];
    rc[cur] = rc[prev];
    cntT[cur] = cntT[prev] + 1;

    int curPrev = prev;
    int curNew = cur;

    for (int b = MAXBIT; b >= 0; --b) {
        int bit = (val >> b) & 1;
        int prevChild = bit ? rc[curPrev] : lc[curPrev];
        int newChild = newNode();

        lc[newChild] = lc[prevChild];
        rc[newChild] = rc[prevChild];
        cntT[newChild] = cntT[prevChild] + 1;

        if (bit) rc[curNew] = newChild;
        else lc[curNew] = newChild;

        curPrev = prevChild;
        curNew = newChild;
    }
    return cur;
}

// Queries max XOR with 'x' strictly in range bounded by [oldR, newR]
int queryTrie(int oldR, int newR, int x) {
    int res = 0;
    int curOld = oldR, curNew = newR;

    for (int b = MAXBIT; b >= 0; --b) {
        int bit = (x >> b) & 1;
        int want = !bit; // Greedily try to find the opposite bit

        int newChild = want ? rc[curNew] : lc[curNew];
        int oldChild = want ? rc[curOld] : lc[curOld];
        int have = cntT[newChild] - cntT[oldChild];

        // If the optimal branch exists in this range, take it
        if (have > 0) {
            res |= (1 << b);
            curNew = newChild;
            curOld = oldChild;
        } else {
            // Otherwise, forced to take the sub-optimal branch
            curNew = bit ? rc[curNew] : lc[curNew];
            curOld = bit ? rc[curOld] : lc[curOld];
        }
        if (!curNew && !curOld) break;
    }
    return res;
}

// ==========================================
// HEAVY-LIGHT DECOMPOSITION (HLD)
// ==========================================
void dfs1(int u, int p) {
    parentArr[u] = p;
    depthArr[u] = (p ? depthArr[p] + 1 : 0);
    sz[u] = 1;
    heavy[u] = -1;

    for (auto &e : g[u]) {
        int v = e.first, w = e.second;
        if (v == p) continue;

        xorRoot[v] = xorRoot[u] ^ w;
        dfs1(v, u);

        if (heavy[u] == -1 || sz[v] > sz[heavy[u]]) {
            heavy[u] = v;
        }
        sz[u] += sz[v];
    }
}

void dfs2(int u, int h) {
    headArr[u] = h;
    pos[u] = ++curPos;
    baseVal[curPos] = xorRoot[u];

    if (heavy[u] != -1) {
        dfs2(heavy[u], h);
    }

    for (auto &e : g[u]) {
        int v = e.first;
        if (v == parentArr[u] || v == heavy[u]) continue;
        dfs2(v, v);
    }
}

// ==========================================
// PATH QUERIES
// ==========================================
int pathQuery(int u, int v) {
    int constVal = xorRoot[u];
    int ans = 0;

    // Jump up the heavy chains until both nodes are on the same chain
    while (headArr[u] != headArr[v]) {
        if (depthArr[headArr[u]] < depthArr[headArr[v]]) swap(u, v);

        int l = pos[headArr[u]], r = pos[u];
        ans = max(ans, queryTrie(rootTrie[l - 1], rootTrie[r], constVal));

        u = parentArr[headArr[u]];
    }

    // Process the final segment on the shared chain
    if (depthArr[u] > depthArr[v]) swap(u, v);
    int l = pos[u], r = pos[v];
    ans = max(ans, queryTrie(rootTrie[l - 1], rootTrie[r], constVal));

    return ans;
}

// ==========================================
// DRIVER
// ==========================================
int main() {
    PRE();
    int T;
    if (!(cin >> T)) return 0;

    while (T--) {
        cin >> n >> q;

        // Reset state for test cases
        for (int i = 1; i <= n; ++i) {
            g[i].clear();
            parentArr[i] = depthArr[i] = heavy[i] = sz[i] = headArr[i] = pos[i] = 0;
            xorRoot[i] = 0;
        }
        curPos = 0;
        totT = 0;
        lc[0] = rc[0] = cntT[0] = 0;
        xorRoot[1] = 0;

        // Read Graph
        for (int i = 0; i < n - 1; ++i) {
            int u, v, w;
            cin >> u >> v >> w;
            g[u].emplace_back(v, w);
            g[v].emplace_back(u, w);
        }

        // Build HLD
        dfs1(1, 0);
        dfs2(1, 1);

        // Build Persistent Trie over the HLD flattened array
        rootTrie[0] = 0;
        for (int i = 1; i <= n; ++i) {
            rootTrie[i] = insertTrie(rootTrie[i - 1], baseVal[i]);
        }

        // Answer Queries
        while (q--) {
            int u, v;
            cin >> u >> v;
            cout << pathQuery(u, v) << '\n';
        }
    }
    return 0;
}
