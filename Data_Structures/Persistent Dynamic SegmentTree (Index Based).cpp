// Persistent Dynamic Segment Tree (Prefix Frequencies) - Index Based
// Builds a segment tree over the array's VALUES, creating a new version
// for each prefix of the array. Replaces pointers with a global `tree` vector to
// avoid TLE/MLE from massive heap allocations. Index 0 is the safe NULL node.
//
// --- WHY THIS IS POWERFUL ---
// 1. Persistent: vers[R] - vers[L-1] isolates the exact frequencies in subarray A[L...R].
// 2. Dynamic: The bounds are [0, 1e9+9], but nodes are only created when needed.
//    This entirely eliminates the need for Coordinate Compression!
// 3. Null-Safe: Node 0 acts as a universal empty node. Reading `tree[0]` returns 0.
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
    int l = 0, r = 0;
    int freq = 0;
    Node(int val = 0) : freq(val) {}
    Node(int left_child, int right_child, int f)
            : l(left_child), r(right_child), freq(f) {}
};

// Global tree array. Index 0 is strictly the dummy NULL node.
vector<Node> tree(1);

// Creates a leaf node
int create_node(int val = 0) {
    tree.push_back(Node(val));
    return tree.size() - 1;
}

// Creates an internal node by merging two children
int create_node(int l, int r) {
    tree.push_back(Node(l, r, tree[l].freq + tree[r].freq));
    return tree.size() - 1;
}

#define mid ((lx+rx)>>1ll)
ll N = 1e9 + 9; // The maximum possible value in the array domain

// Point Update: Creates a new path in the tree for the newly added value
int update(int idx, int val, int ni, int lx = 0, int rx = N) {
    if (rx - lx == 1) return create_node(tree[ni].freq + val);

    if (idx < mid)
        return create_node(update(idx, val, tree[ni].l, lx, mid), tree[ni].r);

    return create_node(tree[ni].l, update(idx, val, tree[ni].r, mid, rx));
}

// Range Query: Returns the total frequency of elements in the value range [l, r)
int query(int ni, int l, int r, int lx = 0, int rx = N) {
    // !ni instantly kills the search safely if the branch doesn't exist yet
    if (!ni || rx <= l || r <= lx) return 0ll;
    if (l <= lx && rx <= r) return tree[ni].freq;

    return query(tree[ni].l, l, r, lx, mid) + query(tree[ni].r, l, r, mid, rx);
}

void solve() {
    int n;
    if (!(cin >> n)) return;

    // IMPORTANT FOR MULTI-TESTCASES: Reset the global tree to just the NULL node!
    tree.assign(1, Node());

    // Optional: Pre-allocate memory to make it even faster (N * ~30 nodes)
    tree.reserve(n * 32);

    int q;

    // vers[i] stores the root INDEX representing the prefix A[1...i]
    // We start with 0, which represents the empty prefix (the NULL node)
    vector<int> vers;
    vers.push_back(0);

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
    ios_base::sync_with_stdio(false);
    cout.tie(NULL);
    cin.tie(NULL);
    solve();
    return (0 - 0);
}