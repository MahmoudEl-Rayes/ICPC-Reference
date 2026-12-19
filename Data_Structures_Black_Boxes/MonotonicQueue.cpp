// Monotonic Queue (Sliding Window Min/Max & O(N) DP Optimizer)
// Deque-based sliding window maintaining the min or max over any monotonic range [L, R]
// in O(1) amortized time. Also supports pure FIFO min/max queue via an increasing ticket counter.
//
// Indexing & Bounds:
// - Arbitrary integer indices/timestamps (0-based or 1-based), provided pushed indices are monotonic.
// - Comparator selects mode: less<T> (default) -> MAX queue; greater<T> -> MIN queue.
//
// Complexity:
// - push(val, idx): O(1) amortized, pop_outdated(left_limit): O(1) amortized, get_opt(): O(1).
// - Space: O(K), where K is max active window size.
//
// Usage:
//   MonoQueue<long long> max_q;                       // MAX queue (default less<T>)
//   MonoQueue<long long, greater<long long>> min_q;   // MIN queue
//   for (int i = 0; i < n; i++) {
//       max_q.push(a[i], i);
//       max_q.pop_outdated(i - K + 1);                // Keep indices >= i - K + 1
//       if (i >= K - 1) ans[i] = max_q.get_opt();
//   }
//   // DP optimization: DP[i] = max_{i-K <= j < i} DP[j] + cost[i] -> pop_outdated(i-K), get_opt(), push(DP[i], i).
//   // FIFO queue trick: push(val, r++) and dequeue oldest via pop_outdated(++l).
//
// Traps & Tips:
// - NEVER call get_opt() when empty() is true (UB on dq.front()).
// - Indices passed to push() must be non-decreasing, and left_limit_idx in pop_outdated() non-decreasing.
// - Ties: less<T> keeps equal values (oldest at front); use less_equal<T> (or greater_equal<T> for min)
//   to evict older equal elements and keep only the newest index at front.
// - Need the argmax/argmin index? Read dq.front().second.
// - Multi-testcase: call clear() or construct a fresh MonoQueue.
#include <iostream>
#include <vector>
#include <deque>
#include <functional>
#include <utility>
using namespace std;

template <typename T, class Compare = less<T>>
struct MonoQueue {
    deque<pair<T, int>> dq;
    Compare cmp;

    // cmp = less<T>()    -> Max Queue (removes smaller elements from back)
    // cmp = greater<T>() -> Min Queue (removes larger elements from back)

    void push(T val, int idx) {
        while (!dq.empty() && cmp(dq.back().first, val)) {
            dq.pop_back();
        }
        dq.push_back({val, idx});
    }

    void pop_outdated(int left_limit_idx) {
        while (!dq.empty() && dq.front().second < left_limit_idx) {
            dq.pop_front();
        }
    }

    T get_opt() const { return dq.front().first; }
    bool empty() const { return dq.empty(); }
    void clear() { dq.clear(); }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // =========================================================================
    // 1. STANDARD SLIDING WINDOW MAXIMUM (Fixed Window Size K = 3)
    // =========================================================================
    MonoQueue<long long> max_q;
    vector<long long> arr = {10, 5, 20, 15, 8};
    int K = 3;

    cout << "Sliding Window Max (K=3): ";
    for (int i = 0; i < (int)arr.size(); i++) {
        max_q.push(arr[i], i);
        max_q.pop_outdated(i - K + 1); // Expire items outside [i - K + 1, i]

        if (i >= K - 1) {
            cout << max_q.get_opt() << " ";
            // Window [0..2]={10,5,20} -> 20 | [1..3]={5,20,15} -> 20 | [2..4]={20,15,8} -> 20
        }
    }
    cout << "\n";

    // =========================================================================
    // 2. PURE FIFO QUEUE (The Counter Trick for Arbitrary Push/Pop)
    // =========================================================================
    MonoQueue<long long, greater<long long>> min_q; // Min Queue
    int l = 0, r = 0;

    min_q.push(30, r++);     // Enqueue 30 -> ticket r=0, r becomes 1
    min_q.push(10, r++);     // Enqueue 10 -> ticket r=1, r becomes 2
    min_q.push(20, r++);     // Enqueue 20 -> ticket r=2, r becomes 3

    cout << "Min after pushes: " << min_q.get_opt() << "\n"; // Expected: 10

    min_q.pop_outdated(++l); // Dequeue oldest (ticket 0 expires: 30 removed), l becomes 1
    cout << "Min after 1st pop: " << min_q.get_opt() << "\n"; // Expected: 10 (still in queue)

    min_q.pop_outdated(++l); // Dequeue next oldest (ticket 1 expires: 10 removed), l becomes 2
    cout << "Min after 2nd pop: " << min_q.get_opt() << "\n"; // Expected: 20

    return 0;
}