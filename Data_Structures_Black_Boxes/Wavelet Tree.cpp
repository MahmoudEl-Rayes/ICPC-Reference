// Wavelet Tree (Static Online Range K-th Smallest, Range <= X Count & Exact Frequency)
// Partitions a static array recursively by value range [lo, hi] using prefix frequency arrays.
// Faster than Merge Sort Tree for lte (O(log V) vs O(log^2 N)) and supports online range k-th.
//
// Indexing & Bounds:
// - 0-based array indices [0, n - 1]; all queries take INCLUSIVE [l, r]; k in kth() is 1-based.
// - All array values must satisfy lo <= arr[i] <= hi (coordinate-compress if values are up to 1e9).
//
// Complexity:
// - Build: O(N log V), kth / lte / count: O(log V), where V = hi - lo + 1.
// - Space: O(N log V).
//
// Usage:
//   vector<int> arr = {3, 1, 4, 1, 5, 2, 4};
//   WaveletTree wt(arr, 0, (int)arr.size() - 1, 1, 5);
//   int k = wt.kth(1, 4, 2);     // 2nd smallest in arr[1..4] (1-based k)
//   int c1 = wt.lte(0, 5, 3);    // Count of elements <= 3 in arr[0..5]
//   int c2 = wt.count(0, 6, 4);  // Exact occurrences of 4 in arr[0..6]
//   // Range count in [X, Y]: wt.lte(l, r, Y) - wt.lte(l, r, X - 1).
//
// Traps & Tips:
// - Static array ONLY (no point updates; for updates, use BIT of Dynamic SegTrees).
// - Pass valid non-empty ranges 0 <= l <= r < n and 1 <= k <= r - l + 1 (k out of bounds crashes on nullptr).
// - Do NOT build on an empty array (l > r) and then query it (freq is empty -> OOB crash).
// - Watch integer overflow in (high - low) if low < -1e9 and high > 1e9; always coordinate-compress to [1, N].
// - Rule of Three: owns raw child pointers freed in ~WaveletTree(); do NOT copy WaveletTree by value!
#include <bits/stdc++.h>
using namespace std;

#define sz(x) (int)(x).size()

class WaveletTree { // 0-based indexing; array values should be coordinate compressed
public:
    int low, high;
    WaveletTree *left, *right;
    vector<int> freq;

    WaveletTree(vector<int>& arr, int l, int r, int lo, int hi)
            : low(lo), high(hi), left(nullptr), right(nullptr) {
        if (lo == hi || l > r) return;

        int mid = low + (high - low) / 2;
        freq.reserve(r - l + 2);
        freq.push_back(0);

        for (int i = l; i <= r; i++) {
            freq.push_back(freq.back() + (arr[i] <= mid));
        }

        vector<int> leftArr, rightArr;
        for (int i = l; i <= r; i++) {
            if (arr[i] <= mid)
                leftArr.push_back(arr[i]);
            else
                rightArr.push_back(arr[i]);
        }

        if (!leftArr.empty()) {
            left = new WaveletTree(leftArr, 0, sz(leftArr) - 1, low, mid);
        }
        if (!rightArr.empty()) {
            right = new WaveletTree(rightArr, 0, sz(rightArr) - 1, mid + 1, high);
        }
    }

    // K-th smallest element in subarray arr[l...r] (1-based K)
    int kth(int l, int r, int k) {
        if (low == high) return low;
        int inLeft = freq[r + 1] - freq[l];
        if (k <= inLeft) {
            return left->kth(freq[l], freq[r + 1] - 1, k);
        } else {
            return right->kth(l - freq[l], r - freq[r + 1], k - inLeft);
        }
    }

    // Count elements <= x in subarray arr[l...r]
    int lte(int l, int r, int x) {
        if (x < low) return 0;
        if (x >= high) return r - l + 1;
        return (left ? left->lte(freq[l], freq[r + 1] - 1, x) : 0) +
               (right ? right->lte(l - freq[l], r - freq[r + 1], x) : 0);
    }

    // Count occurrences of x in subarray arr[l...r]
    int count(int l, int r, int x) {
        if (low == high) return (low == x) ? r - l + 1 : 0;
        int mid = low + (high - low) / 2;
        if (x <= mid) {
            return left ? left->count(freq[l], freq[r + 1] - 1, x) : 0;
        } else {
            return right ? right->count(l - freq[l], r - freq[r + 1], x) : 0;
        }
    }

    ~WaveletTree() {
        delete left;
        delete right;
    }
};