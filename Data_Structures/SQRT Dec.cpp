// Square Root Decomposition for 2D Queries (Point Update)
// Handles queries like "count elements <= K in range [l, r]" while
// supporting point updates. Drastically outperforms Segment Tree of Sets in
// memory and real-world execution time due to vector cache locality.
//
// Time Complexities:
// - Build: O(N log sqrt(N))
// - Point Update: O(sqrt(N))
// - Range Query: O(sqrt(N) log sqrt(N))
//
// Space Complexity: O(N)
//
// Usage:
// vector<long long> arr = {5, 1, 9, 3, 4};
// SqrtDecomp sq(arr);
// sq.update(2, 2);           // Changes arr[2] from 9 to 2
// int ans = sq.query(0, 4, 3); // Counts elements <= 3 in range [0, 4]

#include <vector>
#include <cmath>
#include <algorithm>

using namespace std;

struct SqrtDecomp {
    int n, sq;
    vector<long long> v;
    vector<vector<long long>> blocks;

    // 1. Build the blocks
    SqrtDecomp(const vector<long long>& initial_array) {
        v = initial_array;
        n = v.size();
        sq = max(1, (int)sqrt(n) + 1);

        blocks.assign(n / sq + 1, vector<long long>());
        for (int i = 0; i < n; ++i) {
            blocks[i / sq].push_back(v[i]);
        }
        for (auto& block : blocks) {
            std::sort(block.begin(), block.end());
        }
    }

    // 2. Point Update: Change v[idx] to val in O(sqrt N)
    void update(int idx, long long val) {
        int b_idx = idx / sq;
        long long old_val = v[idx];

        if (old_val == val) return; // No change needed

        v[idx] = val;

        // Remove the old value. std::erase is O(sqrt N) but highly cache-optimized
        auto it_erase = std::lower_bound(blocks[b_idx].begin(), blocks[b_idx].end(), old_val);
        blocks[b_idx].erase(it_erase);

        // Insert the new value in the correct sorted position
        auto it_insert = std::lower_bound(blocks[b_idx].begin(), blocks[b_idx].end(), val);
        blocks[b_idx].insert(it_insert, val);
    }

    // 3. Range Query: Count elements <= val in range [l, r]
    int query(int l, int r, long long val) {
        int res = 0;
        int b_l = l / sq;
        int b_r = r / sq;

        if (b_l == b_r) {
            // Case 1: Query is entirely contained within a single block
            for (int i = l; i <= r; ++i) {
                if (v[i] <= val) res++;
            }
        } else {
            // Case 2: Query spans multiple blocks

            // Left partial block (Iterate linearly)
            int end_l = (b_l + 1) * sq - 1;
            for (int i = l; i <= end_l; ++i) {
                if (v[i] <= val) res++;
            }

            // Fully contained middle blocks (Binary Search)
            for (int b = b_l + 1; b < b_r; ++b) {
                res += std::upper_bound(blocks[b].begin(), blocks[b].end(), val) - blocks[b].begin();
            }

            // Right partial block (Iterate linearly)
            int start_r = b_r * sq;
            for (int i = start_r; i <= r; ++i) {
                if (v[i] <= val) res++;
            }
        }
        return res;
    }
};
