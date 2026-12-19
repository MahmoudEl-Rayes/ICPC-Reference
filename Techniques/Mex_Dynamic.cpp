// ============================================================================
// MEX (Minimum Excluded Non-Negative Integer): Static O(N) & Dynamic Point-Update
// ============================================================================
// When to use:
//   - Find the smallest non-negative integer (0, 1, 2, ...) absent from a set
//     or multiset of integers.
//   - Key fact: in any multiset of size N, `MEX <= N` (equals N iff the
//     multiset contains {0, 1, ..., N - 1}). Values < 0 or > N cannot affect
//     the MEX and are safely ignored.
//   - Archetypes:
//       1. Static Array MEX: `get_mex(v)` in O(N) time and O(N) space.
//       2. Dynamic Point Updates (insert / delete): `DynamicMex` using `freq`
//          and `set<int> missing` in O(log N) per update, O(1) per query.
//       3. Range MEX [L, R]:
//            - Offline: Mo's Algorithm + frequency array + sqrt buckets O(sqrt N).
//            - Online: Persistent Segment Tree tracking last-seen index per value.
//
// Complexities (N = array size or max tracked value <= MAX_MEX):
//   - get_mex(v):           O(N) time, O(N) space
//   - DynamicMex::init:     O(N) time (hinted sorted insertion), O(N) space
//   - DynamicMex::add/rem:  O(log N) time
//   - DynamicMex::get_mex:  O(1) time
//
// Indexing & Traps:
//   - Negative numbers and values exceeding the tracked cap are safely ignored.
//   - `DynamicMex::remove(x)` checks `freq[x] == 0` before decrementing so
//     deleting an absent element never underflows `freq[x]` to `-1`.
//   - `DynamicMex` inserts `0..limit + 1` into `missing` while only tracking
//     `[0, limit]`, so `limit + 1` stays as a permanent sentinel and `missing`
//     never empties after `init`. If queried before `init`, returns `0`.
//   - Update `MAX_MEX` if `N > 2e5`. Call `clear()` or `init(n)` per testcase.
// ============================================================================

const int MAX_MEX = 200005; // UPDATE: max tracked value (>= max active elements)

// Problem: Compute the MEX (smallest missing integer >= 0) of a static array `v`.
// Idea: Mark all elements of `v` lying in `[0, n - 1]` in a boolean array of
//       size `n + 1`, then scan upward from 0 to the first unmarked index.
// Traps: Returns 0 when `v` is empty or has no 0. Ignores `x < 0` and `x >= n`
//        so `present[n]` is always false and the scan never reads out of bounds.
// Complexity: Time O(N), Space O(N).
int get_mex(const vector<int> &v) {
    int n = (int)v.size();
    vector<bool> present(n + 1, false);

    for (int x : v) {
        if (x >= 0 && x < n) {
            present[x] = true;
        }
    }

    int mex = 0;
    while (mex <= n && present[mex]) {
        mex++;
    }
    return mex;
}

// Problem: Maintain the MEX of a dynamic multiset under point insertions and
//          deletions in O(log N) per update and O(1) per MEX query.
// Idea: Track `freq[x]` for `x` in `[0, limit]` and keep `set<int> missing`
//       containing every value in `[0, limit + 1]` with `freq[x] == 0`.
//       Erase `x` when `freq[x]` goes 0 -> 1; re-insert when it goes 1 -> 0.
//       The current MEX is always `*missing.begin()`.
// Traps: Clamps `max_n` to `[0, MAX_MEX]`. Guards `x < 0 || x > limit`,
//        `freq[x] == 0` on `remove`, and `missing.empty()` if called before
//        `init()`. Call `clear()` or `init(n)` between testcases.
// Complexity: Time O(N) init/clear, O(log N) add/remove, O(1) get_mex; Space O(N).
struct DynamicMex {
    int limit;
    vector<int> freq;
    set<int> missing;

    DynamicMex() : limit(-1) {}

    DynamicMex(int max_n) : limit(-1) {
        init(max_n);
    }

    void init(int max_n) {
        if (max_n < 0) max_n = 0;
        if (max_n > MAX_MEX) max_n = MAX_MEX;
        limit = max_n;
        freq.assign(limit + 1, 0);
        missing.clear();
        // Hint at end() builds the sorted set in O(limit) instead of O(limit log limit)
        for (int i = 0; i <= limit + 1; i++) {
            missing.emplace_hint(missing.end(), i);
        }
    }

    void clear() {
        if (limit < 0) return;
        fill(freq.begin(), freq.end(), 0);
        missing.clear();
        for (int i = 0; i <= limit + 1; i++) {
            missing.emplace_hint(missing.end(), i);
        }
    }

    void add(int x) {
        if (limit < 0 || x < 0 || x > limit) return;
        if (++freq[x] == 1) {
            missing.erase(x);
        }
    }

    void remove(int x) {
        if (limit < 0 || x < 0 || x > limit || freq[x] == 0) return;
        if (--freq[x] == 0) {
            missing.insert(x);
        }
    }

    int get_mex() const {
        if (missing.empty()) return 0;
        return *missing.begin();
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    vector<int> arr1 = {0, 1, 2, 4};
    vector<int> arr2 = {-5, -10, 2, 3};
    vector<int> arr3 = {0, 1, 2, 3};

    cout << "Static MEX 1: " << get_mex(arr1) << "\n"; // 3
    cout << "Static MEX 2: " << get_mex(arr2) << "\n"; // 0
    cout << "Static MEX 3: " << get_mex(arr3) << "\n"; // 4

    DynamicMex dm(5);
    dm.add(0);
    dm.add(1);
    dm.add(1);
    dm.add(2);
    cout << "Dynamic MEX: " << dm.get_mex() << "\n"; // 3
    dm.remove(1);
    cout << "After removing one 1: " << dm.get_mex() << "\n"; // 3
    dm.remove(1);
    cout << "After removing second 1: " << dm.get_mex() << "\n"; // 1
    dm.clear();
    cout << "After clear: " << dm.get_mex() << "\n"; // 0
    return 0;
}
