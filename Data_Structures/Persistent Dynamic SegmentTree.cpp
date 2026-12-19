// Persistent Dynamic Segment Tree (Prefix Frequencies)
// Builds a segment tree over the array's VALUES, creating a new version
// for each prefix of the array. Allows querying how many elements in a subarray
// A[L...R] fall within a specific value range [val_L, val_R].
//
// --- WHY THIS IS POWERFUL ---
// 1. Persistent: vers[R] - vers[L-1] isolates the exact frequencies in subarray A[L...R].
// 2. Dynamic: The bounds are [0, 1e9+9], but nodes are only created when needed.
//    This entirely eliminates the need for Coordinate Compression!
// 3. Null-Safe: getL() and getR() safely handle unvisited branches as NULL.
//
// Time Complexities:
// - Build (N updates): O(N log(MAX_VAL))
// - Query: O(log(MAX_VAL))
//
// Space Complexity: O(N log(MAX_VAL)) (Creates ~30 nodes per array element)

#include <bits/stdc++.h>
using namespace std;

// If you don't study, you will stay in Egypt.
// So Think && work hard to leave this shit !!

#define ll long long

struct Node {
    Node *l{}, *r{};
    int freq{};
    Node(int val = 0) : freq(val) {}
};

// Safe accessors to handle NULL pointers for uncreated dynamic nodes
int getFreq(const Node *ni) { return ni ? ni->freq : 0; };
Node *getL(const Node *ni) { return ni ? ni->l : NULL; };
Node *getR(const Node *ni) { return ni ? ni->r : NULL; };

// Helper to merge left and right children into a new parent node
Node *new_par(Node *l, Node *r) {
    Node *res = new Node();
    res->freq = (getFreq(l) + getFreq(r));
    res->l = l;
    res->r = r;
    return res;
}

#define mid ((lx+rx)>>1ll)
ll N = 1e9 + 9; // The maximum possible value in the array domain

// Point Update: Creates a new path in the tree for the newly added value
Node *update(int idx, int val, const Node *ni, int lx = 0, int rx = N) {
    if (rx - lx == 1) return new Node(getFreq(ni) + val);

    if (idx < mid)
        return new_par(update(idx, val, getL(ni), lx, mid), getR(ni));

    return new_par(getL(ni), update(idx, val, getR(ni), mid, rx));
}

// Range Query: Returns the total frequency of elements in the value range [l, r)
int query(Node *ni, int l, int r, int lx = 0, int rx = N) {
    if (rx <= l || r <= lx) return 0ll;
    if (l <= lx && rx <= r) return getFreq(ni);

    return query(getL(ni), l, r, lx, mid) + query(getR(ni), l, r, mid, rx);
}

void solve() {
    int n;
    cin >> n;
    int q;

    // vers[i] stores the segment tree representing the prefix A[1...i]
    vector<Node *> vers{NULL};

    for (int i(0); i < n; ++i) {
        int x;
        cin >> x;
        // Build the current prefix version based on the previous prefix version
        vers.push_back(update(x, 1, vers.back()));
    }

    cin >> q;
    int ans(0);
    while (q--) {
        int a, b, c;
        cin >> a >> b >> c;

        // Decrypt the online query parameters
        int i(a ^ ans), j(b ^ ans), k(c ^ ans);
        i = max(1, i);
        j = min(n, j);

        // Invalid range check
        if (i > j) {
            ans = 0;
            cout << ans << '\n';
            continue;
        }

        // Query: How many elements in A[i...j] are strictly greater than k?
        // We query the value range [k + 1, N)
        // By subtracting the prefix i-1 from the prefix j, we isolate the subarray
        ans = (query(vers[j], k + 1, N) - query(vers[i - 1], k + 1, N));
        cout << ans << '\n';
    }
}

signed main() {
    ios_base::sync_with_stdio(false), cout.tie(NULL), cin.tie(NULL);
    solve();
    return (0 - 0);
}