// ============================================================================
// Static Convex Hull Trick (Monotonic Deque / Offline O(1) Amortized)
// ============================================================================
// When to use:
//   - Maintaining the upper envelope of lines `y = m * x + c` (MAX queries)
//     when BOTH slopes `m` and query points `x` are monotonic.
//   - Faster and leaner than LineContainer / Li-Chao Tree when N <= 10^6 and
//     time limit is tight (O(N) total vs O(N log N)).
//   - If either slopes or query x-coordinates are NOT monotonic, use
//     `Li_Chao_Tree.cpp` (LineContainer or LiChaoTree) instead.
//
// Complexities (N = number of added lines, Q = number of queries):
//   - init / clear: O(1) (O(N) reserve on first init)
//   - add:          O(1) amortized
//   - query:        O(1) amortized
//   - Space:        O(N)
//
// Monotonicity Hacks (native mode: MAX, non-decreasing m, non-decreasing x):
//   1. MAX, m increasing, x increasing: add(m, c),  query(x)
//   2. MAX, m decreasing, x decreasing: add(-m, c), query(-x)
//   3. MIN, m decreasing, x increasing: add(-m, -c), -query(x)
//   4. MIN, m increasing, x decreasing: add(m, -c),  -query(-x)
//
// Indexing & Traps:
//   - Slopes `m` MUST be added in non-decreasing order (`m1 <= m2 <= ...`).
//   - Queries `x` MUST be asked in non-decreasing order (`x1 <= x2 <= ...`).
//   - Parallel lines (`m == last.m`) are handled safely (keeps larger `c`).
//   - Uses `__int128` cross-multiplication in `bad()` so intersection checks
//     never overflow 64-bit `ll` or lose `long double` precision.
//   - Returns `-INF` when queried on an empty hull (`-(-INF) = +INF` for MIN).
//   - Call `clear()` between testcases to reset `head = tail = 0` in O(1).
// ============================================================================

const ll INF = (ll)4e18; // UPDATE: sentinel larger than any valid |m * x + c|

// Problem: Compute `max_i (m_i * x + c_i)` online for monotonic slopes `m_i`
//          and monotonic queries `x` in O(1) amortized time.
// Idea: Maintain the upper convex hull in an array-backed deque `dq[head..tail)`.
//       Before pushing a new line `l`, drop inferior parallel lines and pop any
//       back line `l2` whose intersection with `l1` is >= the intersection of
//       `l1` and `l` (meaning `l2` is never optimal). On `query(x)`, advance
//       `head` while `dq[head + 1]` beats `dq[head]` at `x`.
// Traps: Violating slope or query monotonicity gives wrong answers. Ensure
//        `m * x + c` fits in signed 64-bit `ll`. Parallel lines must be handled
//        before `bad()` so denominators `m2 - m1` and `m3 - m1` stay > 0.
// Complexity: Time O(1) amortized per add/query, Space O(N).
struct DequeCHT {
    struct Line {
        ll m, c;
    };

    vector<Line> dq;
    int head, tail;

    DequeCHT(int N = 0) {
        init(N);
    }

    void init(int N = 0) {
        dq.clear();
        if (N > 0) dq.reserve(N);
        head = 0;
        tail = 0;
    }

    void clear() {
        head = 0;
        tail = 0;
    }

    bool empty() const {
        return head == tail;
    }

    inline ll get(Line l, ll x) const {
        return l.m * x + l.c;
    }

    // True iff `l2` is redundant between `l1` and `l3` (requires l1.m < l2.m < l3.m).
    // Checks x(l1, l3) <= x(l1, l2) via exact __int128 cross-multiplication.
    inline bool bad(Line l1, Line l2, Line l3) const {
        return ((__int128)l1.c - l3.c) * ((__int128)l2.m - l1.m)
            <= ((__int128)l1.c - l2.c) * ((__int128)l3.m - l1.m);
    }

    // Add a new line y = m * x + c (slopes MUST be non-decreasing)
    void add(ll m, ll c) {
        Line l = {m, c};
        // Handle parallel lines safely: keep only the higher intercept
        if (tail > head && dq[tail - 1].m == l.m) {
            if (l.c <= dq[tail - 1].c) return;
            tail--;
        }
        while (tail - head >= 2 && bad(dq[tail - 2], dq[tail - 1], l)) {
            tail--;
        }
        if (tail < (int)dq.size()) dq[tail++] = l;
        else {
            dq.push_back(l);
            tail++;
        }
    }

    // Query max(m * x + c) at x (queries MUST be non-decreasing)
    ll query(ll x) {
        if (head == tail) return -INF;
        while (tail - head >= 2 && get(dq[head], x) <= get(dq[head + 1], x)) {
            head++;
        }
        return get(dq[head], x);
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // Example: MIN query with DECREASING slopes and INCREASING x.
    // min(m * x + c) = -max((-m) * x + (-c)), where -m is INCREASING.
    DequeCHT cht(3);
    cht.add(-10, -5);  // original line: 10x + 5
    cht.add(-8, -10);  // original line: 8x + 10
    cht.add(-5, -20);  // original line: 5x + 20

    ll x = 5;
    ll min_ans = -cht.query(x); // min(55, 50, 45) = 45
    cout << min_ans << "\n";

    cht.clear();
    return 0;
}
