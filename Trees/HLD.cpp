// ============================================================================
// Heavy-Light Decomposition (HLD) - Global Arrays Edition
// ============================================================================
// When to use:
//   - Path updates/queries and Subtree updates/queries on a static tree
//     (weights on vertices OR edges) combined with a SegTree / BIT.
//   - Also answers LCA, Dist, K-th Ancestor, and Re-rooted LCA in O(log N)
//     with O(1) extra space (no N log N binary-lifting table).
//
// Complexities (N = vertices):
//   - Build (dfs_sz + dfs_hld): O(N)
//   - LCA / Dist / K-th Ancestor / Re-rooted LCA: O(log N), O(1) aux space
//   - Is-Ancestor: O(1)
//   - Path Update / Path Query: O(log^2 N) with SegTree/BIT (<= 2*floor(log2(N)) + 1 intervals)
//   - Subtree Update / Subtree Query: O(log N) with SegTree/BIT (1 interval)
//   - Space: O(N) global arrays (~9N ints) + O(N) DFS call stack
//
// Indexing & Interval Conventions:
//   - Nodes: 1-based [1 .. n] (node 0 is sentinel: sz[0] = 0, dep[0] = 0).
//   - 1-Based HLD Mode (default below):
//       in[node] = ++timer; out[node] = timer;
//       Flattened array is [1 .. n], inclusive [L, R].
//   - 0-Based HLD Mode (for 0-based Iterative SegTree / 0-based BIT):
//       in[node] = timer++; out[node] = timer - 1;
//       Flattened array is [0 .. n - 1], inclusive [L, R].
//       If your SegTree is half-open [L, R), pass (L, R + 1) to st.query / st.upd.
//
// How to Handle Edge Weights (Two Clean Options):
//   - Option 1 (In solve() without extra HLD arrays - Recommended):
//       Keep `pair<int, int> ed[N];` in solve(). Each edge (u, v) is stored at its
//       DEEPER node: `int node = (dep[u] > dep[v] ? u : v);`.
//       To update edge `id`: `st.upd(in[node], val);`
//   - Option 2 (Using edge_node[id] array):
//       After `hld.build()`, set `edge_node[id] = (dep[u] > dep[v] ? u : v);`
//       and call `st.upd(in[edge_node[id]], val);`.
// ============================================================================

const int N = 200005; // UPDATE: Set to 400005 if using Dummy Nodes (2*N - 1)

// UPDATE: Replace placeholder SegTree with your actual O(log N) SegTree / BIT
struct SegTree {
    int a[N];
    void upd(int l, int r, int val) {
        for (int i = l; i <= r; ++i) a[i] = val;
    }
    int query(int l, int r) const {
        int res = 0; // UPDATE: Neutral element (-INF for Max with negatives)
        for (int i = l; i <= r; ++i) res = max(res, a[i]);
        return res;
    }
} st;

vector<int> adj[N];
int sz[N], heavy[N], par[N], head[N], in[N], out[N], dep[N], node_at[N], edge_node[N];
// node_at[idx]  = original vertex u located at position `idx` in flattened array
// [in[u], out[u]] = inclusive subtree range of vertex u
// edge_node[id] = deeper endpoint of edge `id` (carries the weight of edge `id`)

// Problem: Decompose a rooted tree into heavy chains so every root-to-node
//          path crosses at most O(log N) chains, mapping paths and subtrees
//          to contiguous 1D intervals for SegTree/BIT queries and updates.
// Idea: `dfs_sz` computes subtree sizes and picks the largest child as `heavy[u]`.
//       `dfs_hld` visits `heavy[u]` first so each heavy chain gets consecutive
//       Euler indices `[in[head[u]] .. in[u]]` and each subtree gets `[in[u] .. out[u]]`.
// Traps: Always map values by `in[u]`, NEVER by `u`. In edge mode (`edge = true`),
//        the LCA is skipped (`u == v` performs 0 ops, leaf subtrees return neutral).
//        Ensure `n < N`; `clear(n)` and `build(root)` guard out-of-range bounds.
// Complexity: Build O(N), Path op O(log^2 N), Subtree op O(log N), Space O(N).
struct HLD {
    int timer;

    // Multi-testcase reset: ONLY adj[1..n] needs clearing!
    // sz, par, dep, heavy are overwritten at the start of dfs_sz.
    // head, in, out, node_at are overwritten in dfs_hld.
    // Sentinel node 0 always keeps sz[0] = 0 and dep[0] = 0.
    void clear(int n) {
        for (int i = 1; i <= n; ++i) adj[i].clear();
    }

    void dfs_sz(int node = 1, int p = 0) {
        sz[node] = 1, par[node] = p, dep[node] = dep[p] + 1;
        heavy[node] = 0; // Critical reset: compares sz[ch] against sz[0] == 0
        for (auto &ch : adj[node]) {
            if (ch != p) {
                dfs_sz(ch, node);
                sz[node] += sz[ch];
                if (sz[ch] > sz[heavy[node]]) heavy[node] = ch;
            }
        }
    }

    void dfs_hld(int node = 1, int h = 1) {
        head[node] = h;
        in[node] = ++timer; // UPDATE: For 0-based [0..n-1], use: in[node] = timer++;
        node_at[in[node]] = node;
        if (heavy[node]) dfs_hld(heavy[node], h);
        for (auto &ch : adj[node]) {
            if (ch != par[node] && ch != heavy[node]) dfs_hld(ch, ch);
        }
        out[node] = timer;  // UPDATE: For 0-based inclusive [L, R], use: out[node] = timer - 1;
    }

    void build(int root = 1) {
        timer = 0;
        sz[0] = 0, dep[0] = 0;
        dfs_sz(root, 0);
        dfs_hld(root, root);
    }

    // Helper: returns the deeper node that stores the weight of edge (u, v)
    int get_edge_node(int u, int v) const {
        return dep[u] > dep[v] ? u : v;
    }

    bool is_ancestor(int u, int v) const {
        return in[u] <= in[v] && in[v] <= out[u];
    }

    int lca(int u, int v) const {
        while (head[u] != head[v]) {
            if (dep[head[u]] < dep[head[v]]) swap(u, v);
            u = par[head[u]];
        }
        return dep[u] < dep[v] ? u : v;
    }

    int dist(int u, int v) const {
        return dep[u] + dep[v] - 2 * dep[lca(u, v)];
    }

    int kth_ancestor(int u, int k) const {
        if (k < 0 || k >= dep[u]) return 0; // dep[root] == 1, so valid ancestors have dep >= 1
        int target_dep = dep[u] - k;
        while (dep[head[u]] > target_dep) u = par[head[u]];
        return node_at[in[u] - (dep[u] - target_dep)];
    }

    int lca_reroot(int u, int v, int root) const {
        return lca(u, v) ^ lca(u, root) ^ lca(v, root);
    }

    void upd_node(int u, int val) {
        st.upd(in[u], in[u], val); // UPDATE: st.upd(in[u], val) if point-update DS
    }

    void upd_edge(int id, int val) {
        upd_node(edge_node[id], val); // Requires edge_node[id] = get_edge_node(u, v)
    }

    void upd_path(int u, int v, int val, bool edge = false) {
        while (head[u] != head[v]) {
            if (dep[head[u]] < dep[head[v]]) swap(u, v);
            st.upd(in[head[u]], in[u], val); // UPDATE: pass in[u] + 1 if half-open [L, R)
            u = par[head[u]];
        }
        if (dep[u] > dep[v]) swap(u, v);
        if (!edge || u != v) {
            st.upd(in[u] + edge, in[v], val); // UPDATE: pass in[v] + 1 if half-open [L, R)
        }
    }

    int query_path(int u, int v, bool edge = false) {
        int res = 0; // UPDATE: Neutral element (0 for Sum/XOR/GCD, -INF for Max, INF for Min)
        while (head[u] != head[v]) {
            if (dep[head[u]] < dep[head[v]]) swap(u, v);
            res = max(res, st.query(in[head[u]], in[u])); // UPDATE: op & [L, R + 1)
            u = par[head[u]];
        }
        if (dep[u] > dep[v]) swap(u, v);
        if (!edge || u != v) {
            res = max(res, st.query(in[u] + edge, in[v])); // UPDATE: op & [L, R + 1)
        }
        return res;
    }

    void upd_sub(int u, int val, bool edge = false) {
        if (!edge || in[u] < out[u]) {
            st.upd(in[u] + edge, out[u], val); // UPDATE: pass out[u] + 1 if half-open [L, R)
        }
    }

    int query_sub(int u, bool edge = false) {
        if (edge && in[u] == out[u]) return 0; // UPDATE: Neutral element
        return st.query(in[u] + edge, out[u]); // UPDATE: pass out[u] + 1 if half-open [L, R)
    }
} hld;

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5
    int n = 5;
    hld.clear(n);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }
    hld.build(1);

    // Vertex-weighted mode: map by in[u], NOT u
    int val[6] = {0, 10, 20, 30, 40, 50};
    for (int u = 1; u <= n; ++u) hld.upd_node(u, val[u]);

    cout << "LCA(4, 5): " << hld.lca(4, 5) << "\n";
    cout << "Dist(4, 3): " << hld.dist(4, 3) << "\n";
    cout << "2nd ancestor of 5: " << hld.kth_ancestor(5, 2) << "\n";
    cout << "Max on path 4-3 (nodes): " << hld.query_path(4, 3, false) << "\n";
    cout << "Max in subtree 2 (nodes): " << hld.query_sub(2, false) << "\n";

    // Edge-weighted mode: assign each edge to its deeper endpoint
    for (int i = 0; i < (int)edges.size(); ++i) {
        edge_node[i + 1] = hld.get_edge_node(edges[i].first, edges[i].second);
        hld.upd_edge(i + 1, (i + 1) * 7);
    }
    cout << "Max on path 4-3 (edges): " << hld.query_path(4, 3, true) << "\n";
    cout << "Max on path 4-4 (edges): " << hld.query_path(4, 4, true) << "\n";
    return 0;
}


/*
================================================================================
HEAVY-LIGHT DECOMPOSITION (HLD) -- ONSITE QUICK REFERENCE & VARIATIONS
================================================================================

SECTION 1: COMPLEXITY & TRIGGERS
--------------------------------------------------------------------------------
- Build: O(N) time, O(N) space (~10N ints; replaces O(N log N) Binary Lifting).
- LCA / Dist / k-th Ancestor: O(log N) worst-case, O(1) aux space.
  `is_anc`: O(1).
- Point / Subtree: O(log N) (1 segment; 2 segments if re-rooted).
- Path: O(log^2 N) (<= 2 * floor(log2 N) + 1 segments).
- Skip HLD when:
  * Subtree-only -> Euler Tour + BIT
  * Static offline subtree colors -> DSU on Tree
  * Static invertible path sum/XOR -> root prefix sums + LCA in O(1)
  * Static path max/min/gcd -> Binary Lifting
  * Path-length counts -> Centroid Decomposition
  * Dynamic link/cut edges -> Link-Cut Tree (LCT)

SECTION 2: CORE FORMULAS
--------------------------------------------------------------------------------
- Heavy Child: `heavy[u] = argmax_{v in ch(u)} sz[v]` (with `sz[0] = 0`).
  Light child property: `sz[v] <= floor(sz[u] / 2)`.
- Level Ancestor: Along any heavy chain with head `h`,
  `dep[x] - in[x] = const`, so the ancestor of `u` at depth `d` on the same
  chain is `node_at[in[u] - (dep[u] - d)]`.
- Re-Rooted LCA (Root = R):
  Let `a = lca(u, v)`, `b = lca(u, R)`, `c = lca(v, R)`.
  Then `LCA_R(u, v) = argmax_{x in {a, b, c}} dep[x] = a ^ b ^ c`.

SECTION 3: INDEXING & VERTEX VS. EDGE MODES
--------------------------------------------------------------------------------
- Indexing:
  * 1-based (`in[u] = ++timer`, `out[u] = timer`) -> `[1, N]` inclusive
    (pass `r + 1` and init size `N + 1` if SegTree is `[l, r)`).
  * 0-based (`in[u] = timer++`, `out[u] = timer`) -> `[0, N)` half-open.
  * Always map `base[in[u]] = val[u]`.
- Edge Storage: Push edge `(u, v, w)` to deeper endpoint (`edge_node[id] = v`
  in `dfs_sz`; root = ID).
- Mode A (Vertices only): `edge = 0` (LCA counted once).
- Mode B (Edges only): `edge = 1` (skips LCA via `in[u] + 1`; guards `u != v`).
- Mode C (Both Vertices & Edges -- Separate / Commutative):
  Two SegTrees `st_node` (`edge = 0`) & `st_edge` (`edge = 1`) on the same
  `in[]`; merge both results.
- Mode D (Both Vertices & Edges -- Non-Commutative):
  Split each 1-based edge `i in [1, N - 1]` into a dummy vertex `N + i`
  connected to `(u, v)`. Build HLD/SegTree of size `2N - 1` (`2N` if `[l, r)`)
  with `edge = 0`. Subtree queries still work!
- Mode E (Manual Split at LCA):
  Call `(u -> LCA)` with `edge = 0` and `(v -> LCA)` with `edge = 1` so LCA is
  not double-counted.

SECTION 4: VARIATIONS & EXACT SNIPPETS
--------------------------------------------------------------------------------
4.1 Offline Path/Subtree Add (1D Diff Array -- O(log N)/upd, O(N) final):
  void upd_diff(int u, int v, int val, bool edge = 0) {
      for (; head[u] != head[v]; u = par[head[u]]) {
          if (dep[head[u]] < dep[head[v]]) swap(u, v);
          diff[in[head[u]]] += val, diff[in[u] + 1] -= val;
      }
      if (dep[u] > dep[v]) swap(u, v);
      if (!edge || u != v)
          diff[in[u] + edge] += val, diff[in[v] + 1] -= val;
  } // Finish: for (int i = 1; i <= n; i++) diff[i] += diff[i - 1];
  // Subtree diff: if (!edge || in[u] < out[u])
  //     diff[in[u] + edge] += val, diff[out[u] + 1] -= val;

4.2 Online Re-Rooted Subtree (Jamie & Tree -- Root = R, 1-based [L, R]):
  void upd_reroot_sub(int u, int R, int val) {
      if (u == R) st.upd(1, n, val);
      else if (!is_anc(u, R)) st.upd(in[u], out[u], val);
      else {
          int c = kth_anc(R, dep[R] - dep[u] - 1);
          if (in[c] > 1) st.upd(1, in[c] - 1, val);
          if (out[c] < n) st.upd(out[c] + 1, n, val);
      }
  }
  int query_reroot_sub(int u, int R) {
      if (u == R) return st.query(1, n);
      if (!is_anc(u, R)) return st.query(in[u], out[u]);
      int c = kth_anc(R, dep[R] - dep[u] - 1), res = 0; // ID
      if (in[c] > 1) res = max(res, st.query(1, in[c] - 1));
      if (out[c] < n) res = max(res, st.query(out[c] + 1, n));
      return res;
  }

4.3 Directed Non-Commutative Path (u -> v) via `sw` + ALL 4 Node Structs:
  // Query path in exact direction u -> v.
  // SegTree stores chains going DOWN (head -> u); `.rev()` flips to UP.
  Node query_dir(int u, int v, bool edge = 0) {
      Node res_u = ID, res_v = ID;
      bool sw = 0;
      while (head[u] != head[v]) {
          if (dep[head[u]] < dep[head[v]]) swap(u, v), sw ^= 1;
          Node seg = st.query(in[head[u]], in[u]);
          if (!sw) res_u = merge(res_u, seg.rev());
          else     res_v = merge(seg, res_v);
          u = par[head[u]];
      }
      if (dep[u] > dep[v]) swap(u, v), sw ^= 1;
      if (!edge || u != v) {
          Node seg = st.query(in[u] + edge, in[v]);
          if (!sw) res_v = merge(seg, res_v);
          else     res_u = merge(res_u, seg.rev());
      }
      return merge(res_u, res_v);
  }

  // Struct 1: HashNode (Path Hashing & Palindrome Check)
  // Palindrome iff `q.h1 == q.h2`. Precompute `pw[i] = BASE^i % MOD`.
  // Leaf for char `c`: `{c, c, 1}`. Identity: `{0, 0, 0}`.
  struct HashNode {
      ll h1 = 0, h2 = 0;
      int len = 0;
      HashNode rev() const { return {h2, h1, len}; }
  };
  HashNode merge(const HashNode &a, const HashNode &b) {
      return {
          (a.h1 * pw[b.len] + b.h1) % MOD,
          (b.h2 * pw[a.len] + a.h2) % MOD,
          a.len + b.len
      };
  }

  // Struct 2: KadNode (Kadane Max Subarray Sum on Directed Path)
  // Leaf (non-empty): `{v, v, v, v, 1}` (or `max(0LL, v)` if empty allowed).
  // Identity: `{0, 0, 0, 0, 0}` (`len == 0` guard handles negative values).
  struct KadNode {
      ll sum = 0, pref = 0, suff = 0, ans = 0;
      int len = 0;
      KadNode rev() const { return {sum, suff, pref, ans, len}; }
  };
  KadNode merge(const KadNode &a, const KadNode &b) {
      if (!a.len) return b;
      if (!b.len) return a;
      return {
          a.sum + b.sum,
          max(a.pref, a.sum + b.pref),
          max(b.suff, b.sum + a.suff),
          max({a.ans, b.ans, a.suff + b.pref}),
          a.len + b.len
      };
  }

  // Struct 3: MatNode (Matrix / Linear Function Composition f(x) = a*x + b)
  // Apply `f` then `g`: `g(f(x)) = (f.a * g.a)*x + (g.a * f.b + g.b)`.
  // Works identically when `Lin` is replaced by any K x K matrix `Mat`.
  // Leaf for `f`: `{f, f}`. Identity: `{{1, 0}, {1, 0}}`.
  struct Lin {
      ll a = 1, b = 0;
      Lin operator*(const Lin &g) const {
          return {a * g.a % MOD, (g.a * b + g.b) % MOD};
      }
  };
  struct MatNode {
      Lin fwd, bwd;
      MatNode rev() const { return {bwd, fwd}; }
  };
  MatNode merge(const MatNode &a, const MatNode &b) {
      return {a.fwd * b.fwd, b.bwd * a.bwd};
  }

  // Struct 4: RBSNode (Regular Bracket Sequence on Path)
  // `'(' = +1, ')' = -1`. Valid RBS iff `q.sum == 0 && q.min_pref >= 0`.
  // Leaf: `{v, min(0, v), min(0, v)}`. Identity: `{0, 0, 0}`.
  struct RBSNode {
      int sum = 0, min_pref = 0, min_suff = 0;
      RBSNode rev() const { return {sum, min_suff, min_pref}; }
  };
  RBSNode merge(const RBSNode &a, const RBSNode &b) {
      return {
          a.sum + b.sum,
          min(a.min_pref, a.sum + b.min_pref),
          min(b.min_suff, b.sum + a.min_suff)
      };
  }

4.4 Ordered Segments (Positional AP / String Assign / Path Walk):
  // Decompose u -> v into ordered 1D segments: `up` (rev = 1) then reversed
  // `dn` (rev = 0). At most 2 * floor(log2 N) + 1 <= 45 segments.
  struct Seg { int l, r; bool rev; };
  int get_ordered_segs(int u, int v, Seg out[45], bool edge = 0) {
      Seg up[22], dn[22];
      int cu = 0, cd = 0;
      while (head[u] != head[v]) {
          if (dep[head[u]] > dep[head[v]]) {
              up[cu++] = {in[head[u]], in[u], 1};
              u = par[head[u]];
          } else {
              dn[cd++] = {in[head[v]], in[v], 0};
              v = par[head[v]];
          }
      }
      if (dep[u] > dep[v]) {
          if (!edge || u != v) up[cu++] = {in[v] + edge, in[u], 1};
      } else {
          if (!edge || u != v) dn[cd++] = {in[u] + edge, in[v], 0};
      }
      int k = 0;
      for (int i = 0; i < cu; i++) out[k++] = up[i];
      for (int i = cd - 1; i >= 0; i--) out[k++] = dn[i];
      return k;
  }

  // App A: AP Update `A + i*D` (i = 0, 1, ...) along u -> v:
  void apply_ap(int v, int tl, int tr, ll a, ll d) {
      ll len = tr - tl + 1;
      sum[v] += len * a + len * (len - 1) / 2 * d;
      lzA[v] += a; lzD[v] += d;
  }
  void push_ap(int v, int tl, int tr) {
      if (!lzA[v] && !lzD[v]) return;
      int tm = (tl + tr) / 2;
      apply_ap(v * 2, tl, tm, lzA[v], lzD[v]);
      apply_ap(v * 2 + 1, tm + 1, tr, lzA[v] + 1LL * (tm - tl + 1) * lzD[v], lzD[v]);
      lzA[v] = lzD[v] = 0;
  }
  void st_upd_ap(int v, int tl, int tr, int l, int r, ll a, ll d) {
      if (r < tl || tr < l) return;
      if (l <= tl && tr <= r) {
          apply_ap(v, tl, tr, a + 1LL * (tl - l) * d, d);
          return;
      }
      push_ap(v, tl, tr);
      int tm = (tl + tr) / 2;
      st_upd_ap(v * 2, tl, tm, l, r, a, d);
      st_upd_ap(v * 2 + 1, tm + 1, tr, l, r, a, d);
      sum[v] = sum[v * 2] + sum[v * 2 + 1];
  }
  void upd_ap_path(int u, int v, ll A, ll D, bool edge = 0) {
      Seg segs[45];
      int k = get_ordered_segs(u, v, segs, edge);
      for (int i = 0; i < k; i++) {
          int len = segs[i].r - segs[i].l + 1;
          if (!segs[i].rev) st_upd_ap(1, 1, n, segs[i].l, segs[i].r, A, D);
          else st_upd_ap(1, 1, n, segs[i].l, segs[i].r, A + 1LL * (len - 1) * D, -D);
          A += 1LL * len * D;
      }
  }

  // App B: Assign String `S` along u -> v (lazy tag: has_lz, lz_idx, lz_rev):
  // `lz_rev == 0`: [tl..tr] gets S[idx .. idx + len - 1] left-to-right.
  // `lz_rev == 1`: [tl..tr] gets S[idx .. idx + len - 1] right-to-left.
  // CRITICAL: Left child gets `idx + r_len` (NOT `l_len`) when `rev == 1`!
  void push_str(int v, int tl, int tr) {
      if (!has_lz[v]) return;
      int tm = (tl + tr) / 2;
      int l_len = tm - tl + 1, r_len = tr - tm;
      int idx = lz_idx[v];
      bool rev = lz_rev[v];
      if (!rev) {
          apply_str(v * 2, tl, tm, idx, 0);
          apply_str(v * 2 + 1, tm + 1, tr, idx + l_len, 0);
      } else {
          apply_str(v * 2, tl, tm, idx + r_len, 1);
          apply_str(v * 2 + 1, tm + 1, tr, idx, 1);
      }
      has_lz[v] = 0;
  }
  // Range assign on [l, r]: at covered node [tl, tr], pass
  // `!rev ? idx + (tl - l) : idx + (r - tr)` to `apply_str`.
  // Driver over `segs[0..k-1]`: advance `pos += segs[i].r - segs[i].l + 1`.

  // App C: First node >= X on u -> v in O(log^2 N) (SegTree stores range max):
  int find_first(int v, int tl, int tr, int l, int r, int x, bool rev) {
      if (r < tl || tr < l || mx[v] < x) return -1;
      if (tl == tr) return node_at[tl];
      int tm = (tl + tr) / 2, res = -1;
      if (!rev) {
          res = find_first(v * 2, tl, tm, l, r, x, rev);
          if (res == -1) res = find_first(v * 2 + 1, tm + 1, tr, l, r, x, rev);
      } else {
          res = find_first(v * 2 + 1, tm + 1, tr, l, r, x, rev);
          if (res == -1) res = find_first(v * 2, tl, tm, l, r, x, rev);
      }
      return res;
  }
  int first_ge_on_path(int u, int v, int x, bool edge = 0) {
      Seg segs[45];
      int k = get_ordered_segs(u, v, segs, edge);
      for (int i = 0; i < k; i++) {
          int ans = find_first(1, 1, n, segs[i].l, segs[i].r, x, segs[i].rev);
          if (ans != -1) return ans;
      }
      return -1;
  }

4.5 Star-Graph Neighbors & Dynamic Tree DP (DDP):
  - Star Neighbors:
    Store light-children sum in `light[u]` (with `val[0] = 0`).
    * Point update `u` by `delta`:
      `val[u] += delta;`
      `if (par[u] && u != heavy[par[u]]) light[par[u]] += delta;`  // O(1)
    * Query sum of all neighbors of `u`:
      `ans = light[u] + val[par[u]] + val[heavy[u]];`              // O(1)

  - DDP (Max Weight Independent Set):
    Compress light children of `u`:
      `g[u][0] = sum_{v light} max(dp[v][0], dp[v][1])`
      `g[u][1] = w[u] + sum_{v light} dp[v][0]`
    into (max, +) matrix:
      `M[u] = [[g[u][0], g[u][0]],`
      `        [g[u][1], -INF   ]]`
    Track `tail[h]` = bottom node of heavy chain headed by `h`.
    Chain DP for head `h` is product `P = st.query(in[h], in[tail[h]])`
    (with `dp[h][0] = P[0][0]`, `dp[h][1] = P[1][0]`).
    Point update `w[u] = new_w` climbs `u = par[head[u]]` in O(log^2 N):
      void upd_ddp(int u, ll new_w) {
          g[u][1] += new_w - w[u];
          w[u] = new_w;
          while (u) {
              int h = head[u];
              Mat old_p = st.query(in[h], in[tail[h]]);
              st.upd(in[u], make_mat(g[u][0], g[u][1]));
              Mat new_p = st.query(in[h], in[tail[h]]);
              u = par[h];
              if (!u) break;
              g[u][0] += max(new_p[0][0], new_p[1][0]) - max(old_p[0][0], old_p[1][0]);
              g[u][1] += new_p[0][0] - old_p[0][0];
          }
      } // Root answer: Mat r = st.query(in[1], in[tail[1]]); max(r[0][0], r[1][0]);

SECTION 5: ONSITE TRAPS CHECKLIST
--------------------------------------------------------------------------------
1. O(N^2) Star TLE: Never use `adj[u].erase(find(..., p))` in `dfs_sz`.
2. Multi-Test Reset: Keep `sz[0] = dep[0] = 0`, reset `timer = 0`,
   `heavy[u] = 0`, clear `adj`.
3. Index Mapping: Always update/build SegTree at `in[u]`, never `u`.
4. Empty Edge (`u == v`): Guard with `if (!edge || u != v)` and
   `in[u] < out[u]`.
5. Two Swaps in `query_dir`: Toggle `sw ^= 1` in BOTH swaps; final seg is
   `!sw -> res_v`.
6. Reversed String Push: Use `idx + right_len` (NOT `left_len`) for left child
   when `rev == 1`.
7. Dummy Edge Loop: Loop `i in [1, N - 1]` so `N + i` does not collide with
   vertex `N` (`i = 0`).
8. `kth_anc` Bound: Since `dep[root] = 1`, out-of-tree guard is
   `if (k >= dep[u]) return 0;`.
*/
// ==========================================================================
// [EXTRA] 5 ADD-ONS FOR COMPLETE HLD COVERAGE
// ==========================================================================

// 1. K-th Vertex on Path (u -> v) & Re-Rooted K-th Ancestor -- O(log N)
// 0-indexed: k = 0 -> u, k = dist(u, v) -> v; returns 0 if out of range.
int kth_on_path(int u, int v, int k) const {
    int w = lca(u, v), du = dep[u] - dep[w], dv = dep[v] - dep[w];
    if (k < 0 || k > du + dv) return 0;
    return k <= du ? kth_ancestor(u, k) : kth_ancestor(v, du + dv - k);
}
int kth_anc_reroot(int u, int k, int R) const {
    return kth_on_path(u, R, k);
}

// 2. Forest Support (Multi-Component Graphs)
// CRITICAL: In `clear(n)`, ALSO reset `fill(dep, dep + n + 1, 0);`!
void build_forest(int n) {
    timer = 0;
    sz[0] = 0, dep[0] = 0;
    for (int i = 1; i <= n; ++i)
        if (!dep[i]) dfs_sz(i, 0), dfs_hld(i, i);
}

// 3. Online Re-Rooted Subtree in EDGE Mode (Root = R, 1-based [1, n])
// Root 1 has no parent edge, so valid edge indices are [2, n] (NOT [1, n]!).
// When `is_anc(u, R)`, edge `(u, c)` sits at `in[c]` and is excluded cleanly.
void upd_reroot_sub_edge(int u, int R, int val) {
    if (u == R) {
        if (n >= 2) st.upd(2, n, val);
    } else if (!is_anc(u, R)) {
        if (in[u] < out[u]) st.upd(in[u] + 1, out[u], val);
    } else {
        int c = kth_anc(R, dep[R] - dep[u] - 1);
        if (in[c] > 2) st.upd(2, in[c] - 1, val);
        if (out[c] < n) st.upd(out[c] + 1, n, val);
    }
}
int query_reroot_sub_edge(int u, int R) {
    if (u == R) return n >= 2 ? st.query(2, n) : 0; // ID
    if (!is_anc(u, R)) return in[u] < out[u] ? st.query(in[u] + 1, out[u]) : 0;
    int c = kth_anc(R, dep[R] - dep[u] - 1), res = 0; // ID
    if (in[c] > 2) res = max(res, st.query(2, in[c] - 1));
    if (out[c] < n) res = max(res, st.query(out[c] + 1, n));
    return res;
}

// 4. DDP Initialization (`tail[h]` + Initial Bottom-Up `g[][]` / `dp[][]`)
// Inside `dfs_hld(node, h)`:
//   if (heavy[node]) dfs_hld(heavy[node], h);
//   else tail[h] = node; // bottom vertex of heavy chain headed by `h`
void dfs_ddp_init(int u, int p) {
    g[u][0] = 0; g[u][1] = w[u];
    for (int v : adj[u]) if (v != p) {
        dfs_ddp_init(v, u);
        if (v != heavy[u]) {
            g[u][0] += max(dp[v][0], dp[v][1]);
            g[u][1] += dp[v][0];
        }
    }
    int hc = heavy[u];
    dp[u][0] = g[u][0] + (hc ? max(dp[hc][0], dp[hc][1]) : 0);
    dp[u][1] = g[u][1] + (hc ? dp[hc][0] : 0);
    base_mat[in[u]] = make_mat(g[u][0], g[u][1]); // build SegTree on base_mat
}

// 5. TRAP #9 -- Matrix Multiplication Order in `MatNode` (4.3):
//   - Row-vector / `Lin` (apply `a` then `b` via `a * b`):
//       merge(a, b) = {a.fwd * b.fwd, b.bwd * a.bwd};
//   - Column-vector `M_b * (M_a * x)` (apply `a` first, then `b`):
//       merge(a, b) = {b.fwd * a.fwd, a.bwd * b.bwd};
//   Always verify on a 2-node path `u -> v` before submitting!