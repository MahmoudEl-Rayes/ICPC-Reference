// 2D Spatial Segment Tree (Quad-Tree) with Lazy Propagation
//
// Divides the 2D grid into quadrants. Supports 2D Range Updates and Queries
// for non-reversible operations (like Max/Min).
//
// Time Complexities:
// - Build: O(N * M)
// - Update/Query: Worst case O(N + M) for perimeter intersection, but
//   practically acts like O(log N * log M) on average.
// Space Complexity: O(N * M)

#include <vector>
#include <algorithm>
#include <iostream>

using namespace std;

const long long INF = 2e18; // Use for Min/Max limits

struct Node {
    int x1, y1, x2, y2;
    long long max_val;
    long long lazy;
    int tl, tr, bl, br; // Indices of children (-1 if none)

    Node(int x1, int y1, int x2, int y2)
            : x1(x1), y1(y1), x2(x2), y2(y2), max_val(0), lazy(0),
              tl(-1), tr(-1), bl(-1), br(-1) {}
};

struct QuadTree {
    vector<Node> tree;
    int root;

    QuadTree(int n, int m) {
        // Reserve memory to prevent reallocations (approx 4/3 * N * M nodes max)
        tree.reserve(n * m * 2);
        root = build(0, 0, n - 1, m - 1);
    }

    // Recursively build the 4 quadrants
    int build(int x1, int y1, int x2, int y2) {
        if (x1 > x2 || y1 > y2) return -1;

        int id = tree.size();
        tree.push_back(Node(x1, y1, x2, y2));

        // Leaf node
        if (x1 == x2 && y1 == y2) return id;

        int mx = x1 + (x2 - x1) / 2;
        int my = y1 + (y2 - y1) / 2;

        if (x1 < x2 && y1 < y2) {
            // Split into 4 quadrants
            tree[id].tl = build(x1, y1, mx, my);
            tree[id].tr = build(x1, my + 1, mx, y2);
            tree[id].bl = build(mx + 1, y1, x2, my);
            tree[id].br = build(mx + 1, my + 1, x2, y2);
        } else if (x1 < x2) {
            // Flat horizontally, split into 2 halves (X only)
            tree[id].tl = build(x1, y1, mx, y2);
            tree[id].bl = build(mx + 1, y1, x2, y2);
        } else if (y1 < y2) {
            // Flat vertically, split into 2 halves (Y only)
            tree[id].tl = build(x1, y1, x2, my);
            tree[id].tr = build(x1, my + 1, x2, y2);
        }

        return id;
    }

    // Push lazy tag down to children
    void push_down(int u) {
        if (tree[u].lazy != 0) {
            long long lz = tree[u].lazy;
            int children[] = {tree[u].tl, tree[u].tr, tree[u].bl, tree[u].br};

            for (int child : children) {
                if (child != -1) {
                    tree[child].max_val += lz;
                    tree[child].lazy += lz;
                }
            }
            tree[u].lazy = 0;
        }
    }

    // Check if node's region overlaps with query region
    bool overlaps(int u, int qx1, int qy1, int qx2, int qy2) {
        if (u == -1) return false;
        return !(tree[u].x2 < qx1 || tree[u].x1 > qx2 || tree[u].y2 < qy1 || tree[u].y1 > qy2);
    }

    // Check if node's region is entirely inside query region
    bool inside(int u, int qx1, int qy1, int qx2, int qy2) {
        if (u == -1) return false;
        return (tree[u].x1 >= qx1 && tree[u].x2 <= qx2 && tree[u].y1 >= qy1 && tree[u].y2 <= qy2);
    }

    // Recompute current node based on children
    void pull_up(int u) {
        tree[u].max_val = -INF;
        int children[] = {tree[u].tl, tree[u].tr, tree[u].bl, tree[u].br};
        for (int child : children) {
            if (child != -1) {
                tree[u].max_val = max(tree[u].max_val, tree[child].max_val);
            }
        }
    }

    void update(int u, int qx1, int qy1, int qx2, int qy2, long long val) {
        if (u == -1 || !overlaps(u, qx1, qy1, qx2, qy2)) return;

        // Perfect match: apply lazy tag
        if (inside(u, qx1, qy1, qx2, qy2)) {
            tree[u].max_val += val;
            tree[u].lazy += val;
            return;
        }

        push_down(u);

        update(tree[u].tl, qx1, qy1, qx2, qy2, val);
        update(tree[u].tr, qx1, qy1, qx2, qy2, val);
        update(tree[u].bl, qx1, qy1, qx2, qy2, val);
        update(tree[u].br, qx1, qy1, qx2, qy2, val);

        pull_up(u);
    }

    long long query(int u, int qx1, int qy1, int qx2, int qy2) {
        if (u == -1 || !overlaps(u, qx1, qy1, qx2, qy2)) return -INF;

        if (inside(u, qx1, qy1, qx2, qy2)) {
            return tree[u].max_val;
        }

        push_down(u);

        long long ans = -INF;
        ans = max(ans, query(tree[u].tl, qx1, qy1, qx2, qy2));
        ans = max(ans, query(tree[u].tr, qx1, qy1, qx2, qy2));
        ans = max(ans, query(tree[u].bl, qx1, qy1, qx2, qy2));
        ans = max(ans, query(tree[u].br, qx1, qy1, qx2, qy2));

        return ans;
    }

    // Public wrapper methods (0-based indexing)
    void update(int x1, int y1, int x2, int y2, long long val) {
        update(root, x1, y1, x2, y2, val);
    }

    long long query(int x1, int y1, int x2, int y2) {
        return query(root, x1, y1, x2, y2);
    }
};

// ==========================================
// USAGE DEMONSTRATION
// ==========================================
int main() {
    // 1. Initialize a 5x5 Grid (Indices 0 to 4 in both dimensions)
    // Initially, the entire grid is populated with 0.
    int N = 5, M = 5;
    QuadTree qt(N, M);

    cout << "--- Initial State ---" << "\n";
    cout << "Max in full grid (0,0 to 4,4): " << qt.query(0, 0, 4, 4) << "\n\n";

    // 2. Perform a 2D Range Update
    // Add 10 to all cells in the rectangle from top-left (1, 1) to bottom-right (3, 3)
    cout << "--- Adding 10 to rectangle (1,1) -> (3,3) ---" << "\n";
    qt.update(1, 1, 3, 3, 10);

    // 3. Perform some Queries
    // Querying a point exactly inside the updated area
    cout << "Max at single point (2,2): " << qt.query(2, 2, 2, 2) << "\n";
    // Querying an area completely outside the updated area
    cout << "Max in untouched rectangle (0,0) -> (0,4): " << qt.query(0, 0, 0, 4) << "\n";

    cout << "\n";

    // 4. Overlapping Range Update
    // Add 5 to all cells in the rectangle from (2, 2) to (4, 4)
    cout << "--- Adding 5 to rectangle (2,2) -> (4,4) ---" << "\n";
    qt.update(2, 2, 4, 4, 5);

    // 5. Advanced Queries verifying Lazy Propagation
    // The region (2,2) to (3,3) was hit by BOTH updates (10 + 5 = 15)
    cout << "Max in full grid (0,0 to 4,4): " << qt.query(0, 0, 4, 4) << "\n";

    // The region (4,4) was only hit by the second update (0 + 5 = 5)
    cout << "Max at single point (4,4): " << qt.query(4, 4, 4, 4) << "\n";

    // The region (1,1) was only hit by the first update (0 + 10 = 10)
    cout << "Max at single point (1,1): " << qt.query(1, 1, 1, 1) << "\n";

    return 0;
}