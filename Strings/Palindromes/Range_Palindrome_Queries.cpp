// ============================================================================
// 2D Range Palindrome Queries (Manacher + Wavelet Tree)
// ============================================================================
// When to use:
//   - Answer online queries: "How many palindromic substrings lie ENTIRELY
//     within S[L..R]?" in O(log N) per query on a static string.
//   - Standard Manacher and Eertree cannot answer arbitrary subarray counts
//     faster than O(R - L) without 2D range counting.
//   - Static string only (point updates require rebuilding in O(N log N)).
//
// Complexities (N = |s|):
//   - Build (init): O(N log N)
//   - Query [l, r]: O(log N)
//   - Space:        O(N log N) (~85 MB for N = 1e5 across 4 Wavelet Trees;
//                   be cautious if N > 3e5 under 256 MB)
//
// Indexing & Traps:
//   - `manacher(s)` returns 0-based arrays `{d1, d2}`:
//       * `d1[i]`: number of odd palindromes centered at `i` (radius >= 1).
//       * `d2[i]`: number of even palindromes centered between `i - 1` and `i`.
//   - `RangePalindromeCounter::query(l, r)` uses 1-BASED INCLUSIVE `[l, r]`.
//   - Pool-based WaveletTree (no raw pointers); calling `init(s)` resets
//     safely for multiple test cases and scales value bounds dynamically to `n`.
// ============================================================================

// Problem: Compute odd (`d1`) and even (`d2`) palindrome radii for every index
//          without dummy sentinel characters.
// Idea: Maintain rightmost palindrome box `[l, r]`. Mirror radius from
//       `l + r - i` (odd) or `l + r - i + 1` (even), then greedily expand.
// Traps: `d2[i]` is centered between `i - 1` and `i` (right-leaning center),
//        so `d2[0]` is always 0. Works safely on arbitrary/signed chars.
// Complexity: Time O(N), Space O(N).
pair<vector<int>, vector<int>> manacher(const string &s) {
    int n = (int)s.size();
    vector<int> d1(n), d2(n);

    for (int i = 0, l = 0, r = -1; i < n; ++i) {
        int k = (i > r) ? 1 : min(d1[l + r - i], r - i + 1);
        while (i - k >= 0 && i + k < n && s[i - k] == s[i + k]) ++k;
        d1[i] = k--;
        if (i + k > r) { l = i - k; r = i + k; }
    }

    for (int i = 0, l = 0, r = -1; i < n; ++i) {
        int k = (i > r) ? 0 : min(d2[l + r - i + 1], r - i + 1);
        while (i - k - 1 >= 0 && i + k < n && s[i - k - 1] == s[i + k]) ++k;
        d2[i] = k--;
        if (i + k > r) { l = i - k - 1; r = i + k; }
    }
    return {d1, d2};
}

// Problem: Answer 1-based subarray queries on a static integer array:
//          `kth(l, r, k)`, `LTE(l, r, k)` (count <= k), `count(l, r, k)`,
//          and `sum(l, r, k)` (sum of elements <= k).
// Idea: Recursively partition values around `mid = lo + (hi - lo) / 2` (exact
//       floor division even for negative values), storing prefix counts `b`
//       of elements going left and prefix sums `c` of all elements at each node.
// Traps: `build` mutates `arr[l..r]` in place. All values in `arr[l..r]` MUST
//        lie inside `[x, y]`. Queries use 1-based inclusive `[l, r]`.
// Complexity: Build O(N log V), Query O(log V), Space O(N log V).
struct WaveletTree {
    struct Node {
        int lo = 0, hi = 0;
        int L = -1, R = -1;
        vector<int> b;
        vector<ll> c;
    };

    vector<Node> nodes;
    int root = -1;

    int build_node(vector<int> &arr, int l, int r, int x, int y) {
        if (l > r) return -1;
        int u = (int)nodes.size();
        nodes.emplace_back();
        nodes[u].lo = x;
        nodes[u].hi = y;

        int len = r - l + 1;
        nodes[u].b.assign(len + 1, 0);
        nodes[u].c.assign(len + 1, 0);

        if (x == y) {
            for (int i = l; i <= r; ++i) {
                nodes[u].b[i - l + 1] = nodes[u].b[i - l] + 1;
                nodes[u].c[i - l + 1] = nodes[u].c[i - l] + arr[i];
            }
            return u;
        }

        // Exact floor midpoint even when x, y are negative
        int mid = x + (y - x) / 2;
        for (int i = l; i <= r; ++i) {
            nodes[u].b[i - l + 1] = nodes[u].b[i - l] + (arr[i] <= mid);
            nodes[u].c[i - l + 1] = nodes[u].c[i - l] + arr[i];
        }

        int left_cnt = nodes[u].b.back();
        vector<int> left, right;
        left.reserve(left_cnt);
        right.reserve(len - left_cnt);

        for (int i = l; i <= r; ++i) {
            if (arr[i] <= mid) left.push_back(arr[i]);
            else right.push_back(arr[i]);
        }

        int idx = l;
        for (int v : left) arr[idx++] = v;
        for (int v : right) arr[idx++] = v;

        // Store child IDs in locals before assigning to avoid vector realloc UB
        if (!left.empty()) {
            int left_id = build_node(arr, l, l + (int)left.size() - 1, x, mid);
            nodes[u].L = left_id;
        }
        if (!right.empty()) {
            int right_id = build_node(arr, l + (int)left.size(), r, mid + 1, y);
            nodes[u].R = right_id;
        }
        return u;
    }

    void build(vector<int> &arr, int l, int r, int x, int y) {
        nodes.clear();
        root = build_node(arr, l, r, x, y);
    }

    int kth_rec(int u, int l, int r, int k) const {
        if (u == -1 || l > r) return 0;
        if (nodes[u].lo == nodes[u].hi) return nodes[u].lo;
        int lb = nodes[u].b[l - 1], rb = nodes[u].b[r];
        int inLeft = rb - lb;
        if (k <= inLeft) return kth_rec(nodes[u].L, lb + 1, rb, k);
        return kth_rec(nodes[u].R, l - lb, r - rb, k - inLeft);
    }

    int LTE_rec(int u, int l, int r, int k) const {
        if (u == -1 || l > r || k < nodes[u].lo) return 0;
        if (nodes[u].hi <= k) return r - l + 1;
        int lb = nodes[u].b[l - 1], rb = nodes[u].b[r];
        return LTE_rec(nodes[u].L, lb + 1, rb, k)
             + LTE_rec(nodes[u].R, l - lb, r - rb, k);
    }

    int count_rec(int u, int l, int r, int k) const {
        if (u == -1 || l > r || k < nodes[u].lo || k > nodes[u].hi) return 0;
        if (nodes[u].lo == nodes[u].hi) return r - l + 1;
        int lb = nodes[u].b[l - 1], rb = nodes[u].b[r];
        int mid = nodes[u].lo + (nodes[u].hi - nodes[u].lo) / 2;
        if (k <= mid) return count_rec(nodes[u].L, lb + 1, rb, k);
        return count_rec(nodes[u].R, l - lb, r - rb, k);
    }

    ll sum_rec(int u, int l, int r, int k) const {
        if (u == -1 || l > r || k < nodes[u].lo) return 0;
        if (nodes[u].hi <= k) return nodes[u].c[r] - nodes[u].c[l - 1];
        int lb = nodes[u].b[l - 1], rb = nodes[u].b[r];
        return sum_rec(nodes[u].L, lb + 1, rb, k)
             + sum_rec(nodes[u].R, l - lb, r - rb, k);
    }

    int kth(int l, int r, int k) const { return kth_rec(root, l, r, k); }
    int LTE(int l, int r, int k) const { return LTE_rec(root, l, r, k); }
    int count(int l, int r, int k) const { return count_rec(root, l, r, k); }
    ll sum(int l, int r, int k) const { return sum_rec(root, l, r, k); }
};

inline ll range_sum(ll l, ll r) {
    if (l > r) return 0;
    return r * (r + 1) / 2 - (l - 1) * l / 2;
}

// Problem: Count the exact number of palindromic substrings contained entirely
//          within `s[l..r]` (1-based inclusive) in O(log N) per query.
// Idea: Split centers at `m = (l + r) / 2`. For left half `i in [l..m]`,
//       odd contribution is `min(d1[i-1], i - l + 1) = i + min(d1[i-1] - i, 1 - l)`;
//       for right half `i in [m+1..r]`, `min(d1[i-1], r - i + 1) = -i + min(d1[i-1] + i, 1 + r)`.
//       Even palindromes follow the same split with `min(d2[i-1], i - l)` and
//       `min(d2[i-1], r - i + 1)`. Four Wavelet Trees evaluate all capped sums.
// Traps: `query(l, r)` is 1-based inclusive `[1..n]`.
// Complexity: Build O(N log N), Query O(log N), Space O(N log N).
struct RangePalindromeCounter {
    int n = 0;
    WaveletTree oddL, oddR, evenL, evenR;

    void init(const string &s) {
        n = (int)s.size();
        auto [d1, d2] = manacher(s);

        vector<int> A(n + 1), B(n + 1), C(n + 1), D(n + 1);
        for (int i = 1; i <= n; ++i) A[i] = d1[i - 1] - i;
        for (int i = 1; i <= n; ++i) B[i] = d1[i - 1] + i;
        for (int i = 1; i <= n; ++i) C[i] = d2[i - 1] - i;
        for (int i = 1; i <= n; ++i) D[i] = d2[i - 1] + i;

        // Exact value ranges: A, C in [-n, 0]; B, D in [1, n + 1]
        oddL.build(A, 1, n, -n, 0);
        oddR.build(B, 1, n, 1, n + 1);
        evenL.build(C, 1, n, -n, 0);
        evenR.build(D, 1, n, 1, n + 1);
    }

    ll odd_contrib(int l, int r) const {
        int m = (l + r) / 2;
        int c1 = 1 - l;
        int lessL = oddL.LTE(l, m, c1);
        ll ansL = range_sum(l, m) + oddL.sum(l, m, c1) + (ll)(m - l + 1 - lessL) * c1;

        int c2 = 1 + r;
        int lessR = oddR.LTE(m + 1, r, c2);
        ll ansR = -range_sum(m + 1, r) + oddR.sum(m + 1, r, c2) + (ll)(r - m - lessR) * c2;

        return ansL + ansR;
    }

    ll even_contrib(int l, int r) const {
        int m = (l + r) / 2;
        int c1 = -l;
        int lessL = evenL.LTE(l, m, c1);
        ll ansL = range_sum(l, m) + evenL.sum(l, m, c1) + (ll)(m - l + 1 - lessL) * c1;

        int c2 = 1 + r;
        int lessR = evenR.LTE(m + 1, r, c2);
        ll ansR = -range_sum(m + 1, r) + evenR.sum(m + 1, r, c2) + (ll)(r - m - lessR) * c2;

        return ansL + ansR;
    }

    // Exact number of palindromic substrings inside 1-based inclusive [l, r]
    ll query(int l, int r) const {
        if (l > r) return 0;
        return odd_contrib(l, r) + even_contrib(l, r);
    }
};

int main() {
    string s = "abacaba";
    RangePalindromeCounter rpc;
    rpc.init(s);

    // 1-based inclusive: s[1..5] = "abaca" -> "a","b","a","c","a","aba","aca" = 7
    cout << "Palindromes in [1..5] ('abaca'): " << rpc.query(1, 5) << "\n";
    cout << "Palindromes in [1..7] ('abacaba'): " << rpc.query(1, 7) << "\n";
    return 0;
}
