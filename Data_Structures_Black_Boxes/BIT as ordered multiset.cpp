// Fenwick Tree as Ordered Multiset (Order Statistics via Binary Lifting)
// Supports insert, erase, frequency lookup, rank (< X), and O(log N) K-th smallest over [1, n].
// Much faster constant factor than PBDS ordered_set when values are small or coordinate-compressed.
//
// Indexing & Bounds:
// - Strictly 1-based: indices/values in [1, n], K is 1-based (1 = smallest element).
// - All stored frequencies must remain >= 0 for findKth() and getIdx() to be valid.
//
// Complexity:
// - Init: O(N), add / getAccum / getValue / findKth: O(log N), getIdx: O(log^2 N).
// - Space: O(N).
//
// Usage:
//   fenwick_tree<int> ft(MAX_VAL);
//   ft.add(x, 1);                    // Insert x
//   if (ft.getValue(x) > 0) ft.add(x, -1); // Safe erase one copy of x
//   int less_cnt = ft.getAccum(x - 1);     // Count of elements < x
//   int kth = ft.findKth(k);               // 1-based k-th smallest (O(log N))
//
// Traps & Tips:
// - Calling add(0, val) triggers assert(idx > 0); shift 0/negatives by +offset or compress to [1, K].
// - findKth(k) returns (n + 1) when k > total_count (whereas getIdx(k) returns -1); check k <= total!
// - Never erase an element not in the multiset (negative frequency breaks binary lifting).
// - For unique set mode: guard with `if (ft.getValue(x) == 0) ft.add(x, 1);`.
// - Use fenwick_tree<long long> if total frequency or weighted prefix sums can exceed 2e9.

#include <vector>
#include <cassert>
using namespace std;

template <typename T>
struct fenwick_tree {
    vector<T> BIT;
    int n;

    // 1. Initialize the tree with size n (1-based indexing)
    // If your max value after offset/compression is MAX_VAL, n should be MAX_VAL
    fenwick_tree(int n) : n(n), BIT(n + 1, 0) {}

    // 2. Point Update: Adds 'val' to index 'idx'
    void add(int idx, T val) {
        assert(idx > 0); // 1-based indexing strictly requires idx > 0
        while (idx <= n) {
            BIT[idx] += val;
            idx += (idx & -idx);
        }
    }

    // 3. Prefix Query: Returns sum of elements in range [1, idx]
    T getAccum(int idx) {
        T sum = 0;
        while (idx > 0) {
            sum += BIT[idx];
            idx -= (idx & -idx);
        }
        return sum;
    }

    // 4. Single Element Query: Returns the exact value at 'idx'
    T getValue(int idx) {
        return getAccum(idx) - getAccum(idx - 1);
    }

    // 5. Binary Search (O(log^2 N)): Returns the FIRST index where prefix sum >= accum
    // NOTE: For this to work correctly, all values in the BIT must be non-negative.
    int getIdx(T accum) {
        int start = 1, end = n, rt = -1;
        while (start <= end) {
            int mid = start + (end - start) / 2;
            T val = getAccum(mid);
            if (val >= accum) {
                rt = mid;
                end = mid - 1;
            } else {
                start = mid + 1;
            }
        }
        return rt;
    }

    // 6. Binary Lifting (O(log N)): Same as getIdx but heavily optimized.
    // Finds the FIRST index where the prefix sum >= k (Effectively finding the K-th element)
    // NOTE: All values in the BIT must be non-negative.
    int findKth(T k) {
        int idx = 0;

        // Find the highest power of 2 that is <= n
        int bit_mask = 1;
        while ((bit_mask << 1) <= n) bit_mask <<= 1;

        // Traverse bits from highest to lowest
        for (int step = bit_mask; step > 0; step >>= 1) {
            int next_idx = idx + step;

            // If the next index is within bounds and the sum up to there is strictly less than k
            if (next_idx <= n && BIT[next_idx] < k) {
                idx = next_idx;       // Move the index forward
                k -= BIT[next_idx];   // Subtract the prefix sum of this chunk
            }
        }
        // idx is currently the LARGEST index with prefix sum < k.
        // Therefore, idx + 1 is the FIRST index with prefix sum >= k.
        return idx + 1;
    }
};