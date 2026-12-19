// ============================================================================
// Dynamic Range Mode (Sliding Window / Mo's Algorithm Frequency Tracker)
// ============================================================================
// When to use:
//   - Maintain the most frequent element (mode) under online single-element
//     insertions and deletions (sliding windows, small-to-large, Mo's).
//   - Tie-breaking: among elements sharing the maximum frequency, `getBest()`
//     returns the SMALLEST value (for LARGEST, use `*it->second.rbegin()`).
//   - Constant-factor warning: `map` + `multiset` adds an O(log K) factor.
//     If Mo's Algorithm (O(N sqrt N) updates) TLEs, coordinate-compress values
//     to [0, N - 1] and use raw `freq[]` + `count_of_freq[]` for O(1) updates.
//
// Complexities (K = number of distinct elements currently in the window):
//   - add(x) / remove(x): O(log K)
//   - getBest():          O(1) amortized (O(log K) worst-case tree lookup)
//   - uniqueCount():      O(1)
//   - clear():            O(K)
//   - Space:              O(K)
//
// Indexing & Traps:
//   - Supports arbitrary `int` values (negative, zero, positive). Change `int`
//     keys to `ll` in `freq` and `fte` if values exceed 32-bit signed `int`.
//   - `remove(x)` uses `freq.find(x)` so removing an absent element is a safe
//     no-op and never inserts ghost zero-frequency keys into `freq`.
//   - `getBest()` returns `-1` when the window is empty; check
//     `uniqueCount() == 0` first if `-1` can appear as a valid input value.
//   - Call `clear()` between testcases.
// ============================================================================

// Problem: Dynamically insert/remove elements and query the mode (most
//          frequent element, breaking ties by smallest value) and distinct
//          element count.
// Idea: Maintain `freq[x]` = current count of `x`, and `fte[f]` = ordered
//       bucket of all values currently having frequency `f` (> 0). Moving `x`
//       between `fte[old]` and `fte[new]` keeps `fte.rbegin()` at the max
//       frequency and `*fte.rbegin()->second.begin()` at the smallest mode.
// Traps: Guard absent keys in `remove(x)` with `freq.find(x)` so `uniqueCount()`
//        is not polluted by zero entries. Check `uniqueCount() == 0` before
//        interpreting `-1` from `getBest()` when negative values are allowed.
// Complexity: Time O(log K) per add/remove, Space O(K).
struct WindowFreq {
    // UPDATE: change value type to `ll` (`map<ll, int>` / `map<int, multiset<ll>>`)
    // if element values can exceed 32-bit signed int.
    map<int, int> freq;
    map<int, multiset<int>> fte;

    void clear() {
        freq.clear();
        fte.clear();
    }

    void add(int x) {
        int &cnt = freq[x];
        int old = cnt;
        if (old > 0) {
            auto it = fte.find(old);
            it->second.erase(it->second.find(x));
            if (it->second.empty()) fte.erase(it);
        }
        cnt++;
        fte[cnt].insert(x);
    }

    void remove(int x) {
        auto fit = freq.find(x);
        if (fit == freq.end()) return;
        int old = fit->second;

        auto it = fte.find(old);
        it->second.erase(it->second.find(x));
        if (it->second.empty()) fte.erase(it);

        fit->second--;
        if (fit->second == 0) {
            freq.erase(fit);
            return;
        }
        fte[fit->second].insert(x);
    }

    int getBest() const {
        if (fte.empty()) return -1;
        auto it = fte.rbegin();
        return *it->second.begin();
    }

    int uniqueCount() const {
        return (int)freq.size();
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    WindowFreq wf;
    vector<int> a = {4, -2, 0, -2, 4, 0, 0};
    for (int x : a) wf.add(x);

    cout << "Mode: " << wf.getBest() << ", Distinct: " << wf.uniqueCount() << "\n"; // 0, 3

    wf.remove(0);
    wf.remove(999); // Absent element: safely ignored
    cout << "Mode after remove(0): " << wf.getBest() << "\n"; // -2 (tie 2-2-2, smallest)

    wf.clear();
    cout << "Empty distinct: " << wf.uniqueCount() << "\n"; // 0
    return 0;
}
