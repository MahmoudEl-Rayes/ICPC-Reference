// ============================================================================
// Dynamic String Hashing (Lazy Segment Tree: Range Set, Forward & Rev Hash)
// ============================================================================
// When to use:
//   - Range Set (assign substring to char `c`) + substring equality,
//     periodicity, or dynamic palindrome queries (N, Q <= 2e5).
//   - Uses `pwSum[len]` for O(1) lazy tag hash computation.
//
// Complexities (N = string length):
//   - Build:            O(N)
//   - update(l, r, c):  O(log N)
//   - get_h / get_rev_h: O(log N)
//   - Space:            O(N)
//
// Indexing & Traps:
//   - 0-based HALF-OPEN [l, r). For 1-based [l, r], pad `s = '#' + s` and
//     pass `(l, r + 1)` (see `solve()` below).
//   - Single hash by default: instantiate 2 trees with different (MOD, Base)
//     for Double Hashing on hackable judges.
// ============================================================================

struct HashSegTree {
#define L (ni << 1 | 1)
#define R (L + 1)
#define mid (lx + (rx - lx) / 2)
#define Default 0, 0, tree_size
#define Left L, lx, mid
#define Right R, mid, rx

    struct Node {
        ll h, rev_h;
        int len;
        ll lazy;
        bool is_lazy;

        Node(ll h = 0, ll rev_h = 0, int len = 0)
            : h(h), rev_h(rev_h), len(len), lazy(0), is_lazy(false) {}

        void clear_lazy() {
            lazy = 0;
            is_lazy = false;
        }
    };

public:
    int tree_size;
    ll MOD, Base;
    vector<ll> p, pwSum;
    vector<Node> SegData;

    // UPDATE: pass different (MOD, Base) for a 2nd tree (Double Hashing)
    HashSegTree(int n, const string &s = "", ll MOD = 1000000321, ll Base = 321)
        : MOD(MOD), Base(Base) {
        tree_size = 1;
        while (tree_size < n) tree_size <<= 1;

        p.assign(tree_size + 1, 1);
        pwSum.assign(tree_size + 1, 0);
        for (int i = 1; i <= tree_size; i++) {
            p[i] = (p[i - 1] * Base) % MOD;
            pwSum[i] = (pwSum[i - 1] + p[i - 1]) % MOD;
        }

        SegData.assign(tree_size << 1, Node());
        Build(s, Default);
    }

    // Range Set: replaces all characters in half-open [l, r) with `val`
    void update(int l, int r, char val) {
        if (l >= r) return;
        update_internal(l, r, val, Default);
    }

    // Forward rolling hash for half-open [l, r)
    ll get_h(int l, int r) {
        if (l >= r) return 0;
        return query(l, r, Default).h;
    }

    // Reversed rolling hash for half-open [l, r)
    ll get_rev_h(int l, int r) {
        if (l >= r) return 0;
        return query(l, r, Default).rev_h;
    }

private:
    void apply_update(Node &node, ll val, int _len) {
        node.len = _len;
        node.h = (val * pwSum[_len]) % MOD;
        node.rev_h = node.h;
        node.lazy = val;
        node.is_lazy = true;
    }

    void Build(const string &s, int ni, int lx, int rx) {
        if (lx + 1 == rx) {
            if (lx < (int)s.size()) {
                apply_update(SegData[ni], s[lx], 1);
                SegData[ni].clear_lazy();
            }
            return;
        }
        Build(s, Left);
        Build(s, Right);
        SegData[ni] = merge(SegData[L], SegData[R]);
    }

    void propagate(int ni, int lx, int rx) {
        if (!SegData[ni].is_lazy || lx + 1 == rx) return;
        apply_update(SegData[L], SegData[ni].lazy, mid - lx);
        apply_update(SegData[R], SegData[ni].lazy, rx - mid);
        SegData[ni].clear_lazy();
    }

    Node merge(const Node &l, const Node &r) {
        if (!l.len) return r;
        if (!r.len) return l;

        Node ret;
        ret.len = l.len + r.len;
        ret.h = ((l.h * p[r.len]) % MOD + r.h) % MOD;
        ret.rev_h = ((r.rev_h * p[l.len]) % MOD + l.rev_h) % MOD;
        return ret;
    }

    void update_internal(int l, int r, ll val, int ni, int lx, int rx) {
        propagate(ni, lx, rx);
        if (rx <= l || r <= lx) return;
        if (l <= lx && rx <= r) {
            apply_update(SegData[ni], val, rx - lx);
            return;
        }
        update_internal(l, r, val, Left);
        update_internal(l, r, val, Right);
        SegData[ni] = merge(SegData[L], SegData[R]);
    }

    Node query(int l, int r, int ni, int lx, int rx) {
        propagate(ni, lx, rx);
        if (rx <= l || r <= lx) return Node();
        if (l <= lx && rx <= r) return SegData[ni];
        return merge(query(l, r, Left), query(l, r, Right));
    }

#undef L
#undef R
#undef mid
#undef Default
#undef Left
#undef Right
};

void solve() {
    int n, q, qq;
    cin >> n >> q >> qq;
    q += qq;
    string s;
    cin >> s;

    s = '#' + s; // 1-based indexing pad
    HashSegTree sg(n + 1, s);

    while (q--) {
        int t, l, r;
        cin >> t >> l >> r;
        if (t == 2) {
            int d;
            cin >> d;
            // S[l..r] has period `d` iff prefix and suffix of len (r - l + 1 - d) match
            if (sg.get_h(l, r - d + 1) == sg.get_h(l + d, r + 1))
                cout << "YES\n";
            else
                cout << "NO\n";
        } else {
            char c;
            cin >> c;
            sg.update(l, r + 1, c);
        }
    }
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}
