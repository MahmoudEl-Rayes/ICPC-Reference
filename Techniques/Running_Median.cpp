// ============================================================================
// Running Median & Running Percentile (Two Priority Queues)
// ============================================================================
// When to use:
//   - Maintain the median of a stream of numbers as elements are inserted one
//     by one (insert-only).
//   - General P-th percentile (e.g., P = 90/100 = 0.90):
//       1. Push `num` to `max_heap` if empty or `num <= max_heap.top()`, else
//          to `min_heap`.
//       2. Compute exact integer `expected_left = (total * num_p + den_p - 1) / den_p`
//          (avoids floating-point `ceil(total * P)` rounding bugs; clamp to >= 1).
//       3. Rebalance with while loops:
//            while ((int)max_heap.size() > expected_left) move top max -> min;
//            while ((int)max_heap.size() < expected_left && !min_heap.empty())
//                move top min -> max;
//       4. The P-th percentile is always `max_heap.top()`.
//   - If deletions are also needed, use two `multiset<ll>` (or Fenwick Tree +
//     Binary Lifting / Order Statistic Tree).
//
// Complexities (N = elements inserted so far):
//   - add(num):    O(log N)
//   - getMedian(): O(1)
//   - clear():     O(N)
//   - Space:       O(N)
//
// Indexing & Traps:
//   - Guard empty heaps before calling `getMedian()`: returns `0.0` if empty
//     (check `empty()` first if 0.0 is a valid value).
//   - Uses `ll` elements and casts each top to `double` BEFORE adding so even
//     values near `+-4e18` never overflow signed 32-bit/64-bit addition.
//   - `max_heap.top()` is always the lower median (exact median for odd N,
//     `(N / 2)`-th smallest for even N).
//   - Call `clear()` between testcases (`priority_queue` has no `.clear()`).
// ============================================================================

// Problem: Maintain the running median of an insert-only stream of `ll` values.
// Idea: Split elements into `max_heap` (smaller half, top = greatest) and
//       `min_heap` (larger half, top = smallest) keeping the invariant:
//       `min_heap.size() <= max_heap.size() <= min_heap.size() + 1`.
//       Then odd-size median is `max_heap.top()`, and even-size median is the
//       average of `max_heap.top()` and `min_heap.top()`.
// Traps: Accessing `.top()` on empty heaps is UB; `getMedian()` guards empty
//        state and returns `0.0`. Cast tops to `double` before summing to
//        prevent `ll` overflow on large inputs.
// Complexity: Time O(log N) per `add`, O(1) per `getMedian`; Space O(N).
struct RunningMedian {
    priority_queue<ll> max_heap;                             // Smaller half (returns greatest)
    priority_queue<ll, vector<ll>, greater<ll>> min_heap;    // Larger half (returns smallest)

    void clear() {
        max_heap = priority_queue<ll>();
        min_heap = priority_queue<ll, vector<ll>, greater<ll>>();
    }

    bool empty() const {
        return max_heap.empty();
    }

    void add(ll num) {
        if (max_heap.empty() || num <= max_heap.top()) {
            max_heap.push(num);
        } else {
            min_heap.push(num);
        }

        // Rebalance for 50/50 split: max_heap holds the extra element when odd
        if ((int)max_heap.size() > (int)min_heap.size() + 1) {
            min_heap.push(max_heap.top());
            max_heap.pop();
        } else if ((int)min_heap.size() > (int)max_heap.size()) {
            max_heap.push(min_heap.top());
            min_heap.pop();
        }
    }

    double getMedian() const {
        if (max_heap.empty()) return 0.0;
        if (max_heap.size() == min_heap.size()) {
            return ((double)max_heap.top() + (double)min_heap.top()) / 2.0;
        }
        return (double)max_heap.top();
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    RunningMedian rm;
    vector<ll> stream = {5, -10, 0, 100, 2};
    cout << fixed << setprecision(1);
    for (ll x : stream) {
        rm.add(x);
        cout << "After " << x << " -> median = " << rm.getMedian() << "\n";
    }

    rm.clear();
    cout << "Empty: " << rm.empty() << "\n";
    return 0;
}
