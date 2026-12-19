// Merge Sort Tree with Fractional Cascading
// Speeds up the query time from O(log^2 N) to O(log N).
//
// How it works:
// Instead of just storing the sorted arrays, we also maintain a `to_left` array
// for every internal node. `to_left[ni][i]` tells us exactly how many of the first
// `i` elements in the parent node originated from the left child during the merge.
//
// By doing a single binary search at the root, we find `pos` (how many elements are <= k).
// Then, as we traverse down, `next_pos_L = to_left[ni][pos]` tells us in O(1) time
// exactly how many elements in the left child are <= k, bypassing binary search completely!
//
// Time Complexities:
// - Build: O(N log N)
// - Range Query: O(log N) (Exactly ONE binary search at the root!)
//
// Space Complexity: O(N log N)

#include <vector>
#include <algorithm>

using namespace std;

struct FractionalCascadingMST {
// Optimized macros
#define L (ni << 1 | 1)
#define R (L + 1)
#define mid ((lx + rx) >> 1)
#define Left L, lx, mid
#define Right R, mid, rx
#define Default 0, 0, tree_size

    int tree_size;
    vector<vector<int>> SegData;
    vector<vector<int>> to_left; // The Fractional Cascading Pointers

    FractionalCascadingMST(int n) {
        tree_size = 1;
        while (tree_size < n) tree_size <<= 1;
        SegData.assign(tree_size << 1, vector<int>());
        to_left.assign(tree_size << 1, vector<int>());
    }

    FractionalCascadingMST(vector<int> &v) : FractionalCascadingMST(v.size()) {
        Build(v, Default);
    }

    void Build(vector<int> &v, int ni, int lx, int rx) {
        if (rx - lx == 1) {
            if (lx < v.size()) SegData[ni].push_back(v[lx]);
            return;
        }
        Build(v, Left);
        Build(v, Right);

        int L_sz = SegData[L].size();
        int R_sz = SegData[R].size();

        SegData[ni].reserve(L_sz + R_sz);
        to_left[ni].reserve(L_sz + R_sz + 1);

        // Manual merge to construct the Fractional Cascading pointers in O(N)
        int pL = 0, pR = 0, count_from_left = 0;
        to_left[ni].push_back(0); // 0 elements taken initially

        while (pL < L_sz && pR < R_sz) {
            if (SegData[L][pL] <= SegData[R][pR]) {
                SegData[ni].push_back(SegData[L][pL++]);
                count_from_left++;
            } else {
                SegData[ni].push_back(SegData[R][pR++]);
            }
            to_left[ni].push_back(count_from_left);
        }

        // Flush remaining elements
        while (pL < L_sz) {
            SegData[ni].push_back(SegData[L][pL++]);
            count_from_left++;
            to_left[ni].push_back(count_from_left);
        }
        while (pR < R_sz) {
            SegData[ni].push_back(SegData[R][pR++]);
            to_left[ni].push_back(count_from_left);
        }
    }

    void Build(vector<int> &v) {
        Build(v, Default);
    }

    // Counts how many elements are <= k in the range [l, r)
    int query(int l, int r, int k) {
        // Step 1: The ONLY binary search happens right here at the root!
        int pos = std::upper_bound(SegData[0].begin(), SegData[0].end(), k) - SegData[0].begin();

        // Step 2: Push the 'pos' down the tree in O(1) transitions
        return query(l, r, pos, Default);
    }

    int query(int l, int r, int pos, int ni, int lx, int rx) {
        // If there are no valid elements left, or we are out of bounds, stop.
        if (pos == 0 || rx <= l || r <= lx) return 0;

        if (l <= lx && rx <= r) {
            // Fully covered node: we ALREADY know exactly how many elements are <= k!
            return pos;
        }

        // --- FRACTIONAL CASCADING MAGIC (O(1) Transition) ---
        int next_pos_L = to_left[ni][pos];       // Elements from Left child
        int next_pos_R = pos - next_pos_L;       // Elements from Right child

        int lf = query(l, r, next_pos_L, Left);
        int ri = query(l, r, next_pos_R, Right);

        return lf + ri;
    }

#undef L
#undef R
#undef mid
#undef Left
#undef Right
#undef Default
};