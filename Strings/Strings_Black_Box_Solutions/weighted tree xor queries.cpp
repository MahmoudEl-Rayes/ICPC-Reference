// HLD + Persistent Trie for Weighted Tree XOR Queries
//
// Complexity:
// - Build: O(N * 30)
// - Path Query: O(log N * 30)
// - Subtree Query: O(30)
// - Space: O(N * 30)

#include <bits/stdc++.h>
using namespace std;
typedef long long ll;

const int N = 100000 + 5;
const int MAXBIT = 29;
const int MAXTR = 32 * N;

// Graph & HLD arrays
int n, q;
vector<pair<int, int>> g[N];
int parentArr[N], depthArr[N], heavy[N], sz[N];
int headArr[N], pos[N], curPos;
int xorRoot[N];
int baseVal[N];

// Persistent Trie arrays
int lc[MAXTR], rc[MAXTR], cntT[MAXTR], totT;
int rootTrie[N];

void PRE() {
    ios_base::sync_with_stdio(false);
    cin.tie(0); cout.tie(0);
}

// ==========================================
// 1. TRIE CORE
// ==========================================
int newNode() {
    ++totT;
    lc[totT] = rc[totT] = cntT[totT] = 0;
    return totT;
}

int insertTrie(int prev, int val) {
    int cur = newNode();
    lc[cur] = lc[prev]; rc[cur] = rc[prev];
    cntT[cur] = cntT[prev] + 1;

    int curPrev = prev, curNew = cur;
    for (int b = MAXBIT; b >= 0; --b) {
        int bit = (val >> b) & 1;
        int prevChild = bit ? rc[curPrev] : lc[curPrev];
        int newChild = newNode();

        lc[newChild] = lc[prevChild]; rc[newChild] = rc[prevChild];
        cntT[newChild] = cntT[prevChild] + 1;

        if (bit) rc[curNew] = newChild;
        else lc[curNew] = newChild;

        curPrev = prevChild; curNew = newChild;
    }
    return cur;
}

inline int child(int node, int bit) {
    return bit ? rc[node] : lc[node];
}

// ==========================================
// 2. SEGMENT EXTRACTORS
// ==========================================
vector<pair<int, int>> getPathSegments(int u, int v) {
    vector<pair<int, int>> segments;
    while (headArr[u] != headArr[v]) {
        if (depthArr[headArr[u]] < depthArr[headArr[v]]) swap(u, v);
        int l = pos[headArr[u]], r = pos[u];
        segments.push_back({rootTrie[l - 1], rootTrie[r]});
        u = parentArr[headArr[u]];
    }
    if (depthArr[u] > depthArr[v]) swap(u, v);
    segments.push_back({rootTrie[pos[u] - 1], rootTrie[pos[v]]});
    return segments;
}

vector<pair<int, int>> getSubtreeSegments(int u) {
    int l = pos[u];
    int r = pos[u] + sz[u] - 1;
    return {{rootTrie[l - 1], rootTrie[r]}};
}

// ==========================================
// 3. QUERY API
// ==========================================

// Problem:
// Given nodes u, v, find a node x on the path maximizing/minimizing PathXOR(u, x).
// Or given node u and integer Y, find x in subtree(u) maximizing/minimizing xorRoot[x] ^ Y.
int queryExtreme(vector<pair<int, int>> segments, int val, bool maximize = true) {
    int res = 0;
    for (int b = MAXBIT; b >= 0; --b) {
        int bit = (val >> b) & 1;
        int want = maximize ? (!bit) : bit;

        int available = 0;
        for (auto& seg : segments) {
            available += cntT[child(seg.second, want)] - cntT[child(seg.first, want)];
        }

        int go = (available > 0) ? want : !want;
        if (go != bit) res |= (1 << b);

        for (auto& seg : segments) {
            seg.first = child(seg.first, go);
            seg.second = child(seg.second, go);
        }
    }
    return res;
}

// Problem:
// K-th largest/smallest XOR value achievable by picking a node in segments.
int queryKth(vector<pair<int, int>> segments, int val, int k, bool maximize = true) {
    int res = 0;
    for (int b = MAXBIT; b >= 0; --b) {
        int bit = (val >> b) & 1;
        int want = maximize ? (!bit) : bit;

        int available = 0;
        for (auto& seg : segments) {
            available += cntT[child(seg.second, want)] - cntT[child(seg.first, want)];
        }

        int go;
        if (available >= k) {
            go = want;
        } else {
            k -= available;
            go = !want;
        }

        if (go != bit) res |= (1 << b);

        for (auto& seg : segments) {
            seg.first = child(seg.first, go);
            seg.second = child(seg.second, go);
        }
    }
    return res;
}

// Problem:
// Count nodes in segments whose XOR with val is <= limit.
// Useful as a binary-search checker for median XOR on a path or subtree.
int countLessEqual(vector<pair<int, int>> segments, int val, int limit) {
    int count = 0;
    for (int b = MAXBIT; b >= 0; --b) {
        int bitV = (val >> b) & 1;
        int bitL = (limit >> b) & 1;

        int yieldZero = bitV;
        int yieldOne = !bitV;

        if (bitL == 1) {
            for (auto& seg : segments) {
                count += cntT[child(seg.second, yieldZero)] - cntT[child(seg.first, yieldZero)];
                seg.first = child(seg.first, yieldOne);
                seg.second = child(seg.second, yieldOne);
            }
        } else {
            for (auto& seg : segments) {
                seg.first = child(seg.first, yieldZero);
                seg.second = child(seg.second, yieldZero);
            }
        }

        bool active = false;
        for (auto& seg : segments) if (seg.first || seg.second) active = true;
        if (!active) break;
    }

    for (auto& seg : segments) {
        count += cntT[seg.second] - cntT[seg.first];
    }
    return count;
}

// ==========================================
// 4. HLD BUILDERS
// ==========================================
void dfs1(int u, int p) {
    parentArr[u] = p;
    depthArr[u] = (p ? depthArr[p] + 1 : 0);
    sz[u] = 1; heavy[u] = -1;
    for (auto &e : g[u]) {
        int v = e.first, w = e.second;
        if (v == p) continue;
        xorRoot[v] = xorRoot[u] ^ w;
        dfs1(v, u);
        if (heavy[u] == -1 || sz[v] > sz[heavy[u]]) heavy[u] = v;
        sz[u] += sz[v];
    }
}

void dfs2(int u, int h) {
    headArr[u] = h;
    pos[u] = ++curPos;
    baseVal[curPos] = xorRoot[u];
    if (heavy[u] != -1) dfs2(heavy[u], h);
    for (auto &e : g[u]) {
        int v = e.first;
        if (v == parentArr[u] || v == heavy[u]) continue;
        dfs2(v, v);
    }
}

// ==========================================
// 5. SIMULATION (MAIN)
// ==========================================
int main() {
    PRE();

    // 1. Setup a mock tree:
    // Nodes = 5.
    // Edges: (1-2, w=5), (1-3, w=2), (2-4, w=7), (2-5, w=1)
    n = 5;
    g[1].push_back({2, 5}); g[2].push_back({1, 5});
    g[1].push_back({3, 2}); g[3].push_back({1, 2});
    g[2].push_back({4, 7}); g[4].push_back({2, 7});
    g[2].push_back({5, 1}); g[5].push_back({2, 1});

    // 2. Initialize HLD
    curPos = totT = 0;
    lc[0] = rc[0] = cntT[0] = 0;
    xorRoot[1] = 0;

    dfs1(1, 0);
    dfs2(1, 1);

    // 3. Build Persistent Trie
    rootTrie[0] = 0;
    for (int i = 1; i <= n; ++i) {
        rootTrie[i] = insertTrie(rootTrie[i - 1], baseVal[i]);
    }

    // 4. Test Queries
    cout << "--- SIMULATION RESULTS ---\n";

    int u = 4, v = 5;
    vector<pair<int, int>> pathSegs = getPathSegments(u, v);

    // Test A: Max XOR on path from 4 to 5 starting with xorRoot[4]
    int max_xor = queryExtreme(pathSegs, xorRoot[u], true);
    cout << "Max PathXOR(4, x) where x is on path 4->5: " << max_xor << "\n";

    // Test B: 2nd Max XOR on the same path
    int second_max_xor = queryKth(pathSegs, xorRoot[u], 2, true);
    cout << "2nd Max PathXOR(4, x) on path 4->5: " << second_max_xor << "\n";

    // Test C: How many nodes on the path yield XOR <= 6?
    int count_le = countLessEqual(pathSegs, xorRoot[u], 6);
    cout << "Nodes on path 4->5 yielding XOR <= 6: " << count_le << "\n";

    // Test D: Subtree query! Max XOR with a random constant (e.g., 10) in the subtree of node 2
    int sub_u = 2;
    vector<pair<int, int>> subSegs = getSubtreeSegments(sub_u);
    int sub_max = queryExtreme(subSegs, 10, true);
    cout << "Max (10 ^ xorRoot[x]) where x is in subtree of 2: " << sub_max << "\n";

    return 0;
}
