// Segment Tree of Li-Chao Tree (2D Range CHT - Online)
// Solves DP with range transitions [L, R] when slopes are arbitrary.
//
// Core Idea:
// 1. Outer Segment Tree manages the DP indices (e.g., 0 to N - 1).
// 2. Inner Li-Chao Tree (for each outer node) manages the X-coordinates.
// 3. Uses a flat vector memory pool for inner trees to avoid pointer allocation overhead.

#include <iostream>
#include <vector>
#include <algorithm>

using namespace std;

const long long INF = 2e18;

// --- IMPORTANT: Set these to the absolute minimum and maximum X in your problem ---
// The smaller the domain, the less memory and time the Li-Chao Tree uses.
const long long MIN_X = -1e9;
const long long MAX_X = 1e9;

struct Line {
    long long m, c;

    // Evaluate y = mx + c. Handles dummy lines safely.
    inline long long eval(long long x) const {
        if (c <= -INF) return -INF;
        return m * x + c;
    }
};

// Node for the Inner Li-Chao Tree
struct LCTNode {
    Line line;
    int lc, rc; // Indices of left and right children in the memory pool

    LCTNode() : line({0, -INF}), lc(-1), rc(-1) {
    }

    LCTNode(Line l) : line(l), lc(-1), rc(-1) {
    }
};

struct SegTreeLiChao {
    int n;
    vector<int> seg; // Outer Tree: Stores the index of the root of the inner LCT
    vector<LCTNode> pool; // Memory Pool: Stores ALL inner LCT nodes securely and contiguously

    SegTreeLiChao(int n) : n(n) {
        seg.assign(4 * n + 5, -1);

        // Reserve memory to prevent vector reallocation overhead.
        // Rough estimate: N * log(N) * average depth of Li-Chao.
        pool.reserve(n * 400);
    }

    // --- INNER LI-CHAO TREE OPERATIONS ---

    // Allocate a new node in the pool and return its index
    int new_node(Line l = {0, -INF}) {
        pool.push_back(LCTNode(l));
        return pool.size() - 1;
    }

    // Insert a line into a specific Li-Chao Tree recursively
    void insert_lct(int &u, long long l, long long r, Line nw) {
        if (u == -1) u = new_node(); // Create root if it doesn't exist

        // (l + (r - l) / 2) is safe from negative division issues
        long long mid = l + (r - l) / 2;

        bool left_better = nw.eval(l) > pool[u].line.eval(l);
        bool mid_better = nw.eval(mid) > pool[u].line.eval(mid);

        // If the new line is better at the midpoint, it dominates the majority of this range.
        // We keep the best at 'mid' in the current node, and push the old one down.
        if (mid_better) {
            swap(pool[u].line, nw);
        }

        if (l == r) return; // Base case: reached single coordinate

        // If the new line (now the "loser" at mid) was better at the left boundary,
        // it must intersect and be better in the left half. Else, the right half.
        if (left_better != mid_better) {
            insert_lct(pool[u].lc, l, mid, nw);
        } else {
            insert_lct(pool[u].rc, mid + 1, r, nw);
        }
    }

    // Query the maximum value at x in a specific Li-Chao Tree
    long long query_lct(int u, long long l, long long r, long long x) {
        if (u == -1) return -INF;

        long long ans = pool[u].line.eval(x);
        if (l == r) return ans;

        long long mid = l + (r - l) / 2;
        if (x <= mid) {
            return max(ans, query_lct(pool[u].lc, l, mid, x));
        } else {
            return max(ans, query_lct(pool[u].rc, mid + 1, r, x));
        }
    }

    // --- OUTER SEGMENT TREE OPERATIONS ---

    // Add a line generated at DP index 'idx'
    void update(int node, int l, int r, int idx, Line nw) {
        // Every outer node that covers 'idx' gets the line added to its inner LCT
        insert_lct(seg[node], MIN_X, MAX_X, nw);

        if (l == r) return;

        int mid = l + (r - l) / 2;
        if (idx <= mid) {
            update(2 * node, l, mid, idx, nw);
        } else {
            update(2 * node + 1, mid + 1, r, idx, nw);
        }
    }

    // Query the best line covering the index range [ql, qr] at point X
    long long query(int node, int l, int r, int ql, int qr, long long x) {
        // Disjoint
        if (ql > r || qr < l) return -INF;

        // Completely covered: query the inner LCT of this node
        if (ql <= l && r <= qr) {
            return query_lct(seg[node], MIN_X, MAX_X, x);
        }

        // Partially covered: split and take max
        int mid = l + (r - l) / 2;
        return max(query(2 * node, l, mid, ql, qr, x),
                   query(2 * node + 1, mid + 1, r, ql, qr, x));
    }

    // --- WRAPPER FUNCTIONS (0-indexed) ---
    void add_line(int idx, long long m, long long c) {
        update(1, 0, n - 1, idx, {m, c});
    }

    long long get_max(int L, int R, long long x) {
        if (L > R) return -INF;
        return query(1, 0, n - 1, L, R, x);
    }
};

// ============================================================================
// MAIN FUNCTION (Usage Example)
// ============================================================================
void solve() {
    int n = 5;
    SegTreeLiChao dpTree(n);

    // DP states adding lines...
    // add_line(DP_index, slope, intercept)
    dpTree.add_line(0, 2, 3);
    dpTree.add_line(1, -1, 10);
    dpTree.add_line(2, 4, -2);

    // Querying max for x=2 using only lines generated in DP indices [0, 1]
    long long ans = dpTree.get_max(0, 1, 2);
    // Line 0: 2(2) + 3 = 7
    // Line 1: -1(2) + 10 = 8
    // Result should be 8.

    cout << "Max at x=2 in DP range [0, 1] is: " << ans << "\n";
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}
