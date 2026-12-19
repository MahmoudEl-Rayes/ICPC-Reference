// ============================================================================
// Game Theory: Red-Black (Partisan) Hackenbush on Trees (Surreal Numbers)
// ============================================================================
// When to use:
//   - Partisan Hackenbush on a rooted tree (ground = root 1) with two edge colors:
//       - Color 0 (Black / Blue / Left): only Left player may cut.
//       - Color 1 (White / Red / Right): only Right player may cut.
//     Disconnected subtrees fall away; normal play (no moves -> lose).
//
// Theory (Surreal Numbers / Dyadic Rationals):
//   - Game value `V` is a dyadic rational `a / 2^k`:
//       - `V > 0`: Left wins regardless of who starts.
//       - `V < 0`: Right wins regardless of who starts.
//       - `V == 0`: Second player to move wins.
//   - Independent branches at a vertex combine by ADDITION (`+`), not XOR.
//   - Ordinal Sum (Edge Attachment) for subtree value `V`:
//       - Black (Left, 0) edge: smallest int `p >= 1` with `V + p > 1`,
//         new value = `(V + p) / 2^(p - 1)`.
//       - White (Right, 1) edge: smallest int `p >= 1` with `V - p < -1`,
//         new value = `(V - p) / 2^(p - 1)`.
//
// Complexities (N = vertices):
//   - dfs (with Small-to-Large merging): O(N log^2 N)
//   - Space:                             O(N)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]`, rooted at `1`.
//   - Representation invariant: `V = val + sum_{k in frac} 2^(k + w)` where
//     every key satisfies `k + w < 0`, so `0 <= frac_sum < 1` and `val = floor(V)`.
//     Thus `V > 0` iff `val > 0 || (val == 0 && !frac.empty())`; `V < 0` iff
//     `val < 0`; `V == 0` iff `val == 0 && frac.empty()`.
//   - Empty tree (`n == 0`) or single root (`n == 1`) has `V = 0` (Second wins).
//   - Uses `ll` for `val`, `w`, and `frac` keys (`1LL << ...`) to prevent 32-bit
//     shift or integer overflow.
//   - Reset `id[1..n]`, `g[1..n]`, `vis[1..n]`, `a[1..n]` between test cases.
// ============================================================================

const int N = 300009; // UPDATE: max number of vertices + 9

// Problem: Represent and manipulate arbitrarily deep dyadic rationals
//          `V = val + sum_{k in frac} 2^(k + w)` (`val = floor(V)`).
// Idea: Store sparse binary fractional bits in `map<ll, int> frac` shifted by
//       `w`. Dividing by `2^x` shifts out `x` low bits of `val` into `frac`
//       and decrements `w` by `x` in O(x log N) (amortized O(N log N) total
//       over the entire tree via potential `sum |val|`).
// Traps: `operator+=` takes `const surreal &x` to avoid copying maps. Requires
//        C++20 two's-complement arithmetic right shift (`val >>= 1` = floor/2).
// Complexity: Amortized O(N log^2 N) across the tree with Small-to-Large.
struct surreal {
    ll val, w;           // val = floor(V), w = exponent shift for frac keys
    map<ll, int> frac;   // sparse 1-bits of fractional part (all k + w < 0)

    void clear() {
        frac.clear();
        val = w = 0;
    }

    surreal() {
        clear();
    }

    // Add bit 2^x (in local coordinates) with binary carry propagation
    void add(ll x) {
        frac[x]++;
        auto it = frac.find(x);
        while (it != frac.end() && it->second != 1) {
            if (it->second > 1) {
                frac[it->first + 1] += it->second >> 1;
                it->second &= 1;
            }
            auto it1 = it;
            ++it;
            if (!it1->second) frac.erase(it1);
        }
    }

    // Divide surreal number by 2^x (preserving floor invariant for val < 0)
    void divide(ll x) {
        if (x <= 0) return;
        for (ll i = 0; i < x; ++i) {
            if (!val) break;
            if (val & 1) add(i - w);
            val >>= 1;
        }
        w -= x;
    }

    // Add another surreal number `x` into `*this` and normalize carries >= 1
    void operator+=(const surreal &x) {
        val += x.val;
        for (auto it2 = x.frac.begin(); it2 != x.frac.end(); ++it2) {
            if (it2->second) add(it2->first + x.w - w);
        }
        while (!frac.empty() && frac.rbegin()->first + w >= 0) {
            if (frac.rbegin()->second) {
                val += (1LL << (frac.rbegin()->first + w));
            }
            frac.erase(--frac.end());
        }
    }

    // Attach subtree via a BLACK (Left, +1, color 0) edge: 1 : V
    void solve0() {
        ll p = max(1LL, 1 - val);
        if (frac.empty() && p + val == 1) ++p;
        val += p;
        divide(p - 1);
    }

    // Attach subtree via a WHITE (Right, -1, color 1) edge: (-1) : V
    void solve1() {
        ll p = max(1LL, 1 + val);
        if (val - p == -1) ++p;
        val -= p;
        divide(p - 1);
    }

    // Return +1 if V > 0 (Left wins), -1 if V < 0 (Right wins), 0 if V == 0
    int sign() const {
        if (val > 0) return 1;
        if (val < 0) return -1;
        return frac.empty() ? 0 : 1;
    }
} a[N];

int id[N], vis[N];
vector<pair<int, int>> g[N]; // {neighbor, color (0 = Black/Left, 1 = White/Right)}

// Problem: Reset all global arrays for a new test case of `n` vertices.
// Idea: Restore `id[i] = i`, clear `g[i]` and `a[i]`, and zero `vis[i]`.
// Traps: Guards `n <= 0 || n >= N`.
// Complexity: Time O(N), Space O(1).
void reset_tree(int n) {
    for (int i = 1; i <= n; ++i) {
        id[i] = i;
        g[i].clear();
        vis[i] = 0;
        a[i].clear();
    }
}

// Problem: Compute the surreal game value of the partisan Hackenbush tree
//          rooted at `u` into `a[id[u]]`.
// Idea: Bottom-up DFS applying `solve0()`/`solve1()` along each tree edge and
//       merging child values into `a[id[u]]` via Small-to-Large map swapping.
// Traps: Disconnected components not reaching the root are ignored (they fall
//        off the ground and have value 0).
// Complexity: Time O(N log^2 N), Space O(N).
void dfs(int u) {
    vis[u] = 1;
    for (auto &x : g[u]) {
        int v = x.first, c = x.second;
        if (vis[v]) continue;

        dfs(v);

        if (c == 0) a[id[v]].solve0(); // Black (Left) edge
        else a[id[v]].solve1();        // White (Right) edge

        // Small-to-Large merging
        if (a[id[v]].frac.size() > a[id[u]].frac.size()) {
            swap(id[v], id[u]);
        }

        a[id[u]] += a[id[v]];
        a[id[v]].clear();
    }
}

int main() {
    // Example tree rooted at 1:
    //   1 --(Black 0)-- 2 --(White 1)-- 3   => branch value = +1/2
    //   1 --(White 1)-- 4 --(Black 0)-- 5   => branch value = -1/2
    //   Total game value = 1/2 + (-1/2) = 0 => Second player wins.
    int n = 5;
    reset_tree(n);
    vector<array<int, 3>> edges = {
        {1, 2, 0}, {2, 3, 1},
        {1, 4, 1}, {4, 5, 0}
    };
    for (auto &e : edges) {
        g[e[0]].emplace_back(e[1], e[2]);
        g[e[1]].emplace_back(e[0], e[2]);
    }

    dfs(1);
    int sgn = a[id[1]].sign();
    if (sgn > 0) cout << "Left Wins (V > 0)\n";
    else if (sgn < 0) cout << "Right Wins (V < 0)\n";
    else cout << "Second Player Wins (V = 0)\n";

    reset_tree(n);
    return 0;
}
