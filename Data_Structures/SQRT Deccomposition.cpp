// Square Root Decomposition (Sorted Blocks)
// Maintains an array partitioned into blocks of size sqrt(N).
// Each block is kept sorted to allow O(log(sqrt(N))) binary searches for range queries.
// Current query logic: Counts elements >= 'val' in range [l, r].
//
// Time Complexities:
// - Build: O(N log(sqrt(N)))
// - Point Update: O(sqrt(N) log(sqrt(N)))
// - Range Query: O(sqrt(N) log(sqrt(N)))
//
// Space Complexity: O(N)
//
// Usage:
// vector<int> arr = { ... };
// SqrtDecomp sq(arr);
// sq.update(idx, val);          // 0-indexed update
// int ans = sq.query(l, r, x);  // 0-indexed range query [l, r]
struct SqrtDecomp {
    int n, sq;
    vector<int> v;
    vector<vector<int>> blocks;

    // Initializes the structure and dynamically calculates the optimal block size
    SqrtDecomp(const vector<int>& initial_array) {
        v = initial_array;
        n = v.size();
        sq = max(1, (int)sqrt(n) + 1); // Dynamically sized block

        blocks.assign(n / sq + 1, vector<int>());
        for (int i = 0; i < n; ++i) {
            blocks[i / sq].push_back(v[i]);
        }
        for (auto& block : blocks) {
            sort(block.begin(), block.end());
        }
    }

    // 0-indexed point update
    void update(int idx, int val) {
        int b_idx = idx / sq;

        // Find the old value in the sorted block
        auto it = lower_bound(blocks[b_idx].begin(), blocks[b_idx].end(), v[idx]);

        // Update the value in both the original array and the block
        *it = val;
        v[idx] = val;

        // Resort the block to maintain binary search invariant
        sort(blocks[b_idx].begin(), blocks[b_idx].end());
    }

    // 0-indexed range query [l, r]
    int query(int l, int r, int val) {
        int res = 0;
        int b_l = l / sq;
        int b_r = r / sq;

        if (b_l == b_r) {
            // Case 1: The query is entirely contained within a single block
            for (int i = l; i <= r; ++i) {
                res += (v[i] >= val);
            }
        } else {
            // Case 2: The query spans multiple blocks

            // Left partial block
            for (int i = l, end = (b_l + 1) * sq - 1; i <= end; ++i) {
                res += (v[i] >= val);
            }

            // Fully contained middle blocks (Binary Search)
            for (int b = b_l + 1; b < b_r; ++b) {
                res += blocks[b].end() - lower_bound(blocks[b].begin(), blocks[b].end(), val);
            }

            // Right partial block
            for (int i = b_r * sq; i <= r; ++i) {
                res += (v[i] >= val);
            }
        }
        return res;
    }
};