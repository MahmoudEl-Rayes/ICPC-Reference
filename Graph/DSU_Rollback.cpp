// ============================================================================
// Rollback DSU (Bipartite + Snapshots) & FIFO Sliding-Window DSUQueue
// ============================================================================
// When to use:
//   - Offline Dynamic Connectivity (Segment Tree / D&C over time intervals):
//     take `snap = dsu.snapshot()`, merge node edges, recurse, `rollback_to(snap)`.
//   - Two-pointer / Sliding-Window connectivity & bipartiteness over an edge
//     array (e.g. CF 1386C): use `DSUQueue` with `push(u, v)` and `pop()`.
//
// Complexities (N = vertices, Q = total queue operations):
//   - RollbackDSU::find / merge:       O(log N) worst-case (NO path compression)
//   - RollbackDSU::rollback(steps):    O(steps)
//   - RollbackDSU::rollback_to(snap):  O(history.size() - snap)
//   - DSUQueue::push / pop:            O(log N * log Q) amortized
//   - Space:                           O(N + active_history)
//
// Indexing & Traps:
//   - NEVER add path compression to RollbackDSU: union-by-size alone keeps tree
//     height <= log2(N) while allowing O(1) exact undo per merge.
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes; do NOT mix 0 and n.
//   - Self-loop merge(u, u) creates an odd cycle of length 1 (bipartite = false)
//     and pushes a history entry so rollback cleanly restores bipartite.
// ============================================================================

// Problem: Maintain undirected connectivity, component count, global
//          bipartiteness, and 2-coloring parity with O(1) LIFO rollback.
// Idea: Use union-by-size without path compression so find() walks <= log2(N)
//       edges accumulating XOR parity `w[u]`. Push `{u, old_w, old_sz_v, old_bip}`
//       on every merge (or `{-1, -1, -1, old_bip}` on same-component edges)
//       to undo exact mutations in reverse order.
// Traps: `dsu.bipartite` tracks GLOBAL bipartiteness (all components).
// Complexity: Time O(log N) per find/merge, O(1) per undo step, Space O(N + M).
struct RollbackDSU {
    int comps;
    bool bipartite;
    vector<int> parent, sz, w;     // w[u] = parity bit relative to parent
    vector<array<int, 4>> history; // {u, old_w_u, old_sz_v, old_bipartite}

    RollbackDSU(int n = 0) { init(n); }

    void init(int n) {
        comps = n;
        bipartite = true;
        parent.resize(n + 1);
        sz.assign(n + 1, 1);
        w.assign(n + 1, 0);
        history.clear();
        for (int i = 0; i <= n; i++) parent[i] = i;
    }

    // Returns {root, parity relative to root} in O(log N) without path compression
    pair<int, int> find(int u) const {
        int parity = 0;
        while (parent[u] != u) {
            parity ^= w[u];
            u = parent[u];
        }
        return {u, parity};
    }

    int get_root(int u) const { return find(u).first; }
    int get_size(int u) const { return sz[get_root(u)]; }
    bool same(int u, int v) const { return get_root(u) == get_root(v); }

    // Check if u and v are in the same component with the same 2-coloring parity
    bool is_same_parity(int u, int v) const {
        pair<int, int> pu = find(u), pv = find(v);
        return (pu.first == pv.first) && (pu.second == pv.second);
    }

    // Merges u and v with an edge of parity 1 (opposite colors).
    // Returns true if two components merged, false if already connected.
    bool merge(int u, int v) {
        auto [root_u, par_u] = find(u);
        auto [root_v, par_v] = find(v);
        int old_bipartite = bipartite;

        // Required parity for root_u -> root_v so u and v get opposite colors
        int edge_weight = par_u ^ par_v ^ 1;

        if (root_u == root_v) {
            if (edge_weight) bipartite = false; // Odd cycle detected
            history.push_back({-1, -1, -1, old_bipartite});
            return false;
        }

        // Union by Size (attach smaller tree under larger tree)
        if (sz[root_u] > sz[root_v]) {
            swap(root_u, root_v);
        }

        history.push_back({root_u, w[root_u], sz[root_v], old_bipartite});
        parent[root_u] = root_v;
        w[root_u] = edge_weight;
        sz[root_v] += sz[root_u];
        comps--;
        return true;
    }

    int snapshot() const { return (int)history.size(); }

    void rollback(int steps = 1) {
        while (steps-- > 0 && !history.empty()) {
            auto [u, old_w, old_sz_v, old_bip] = history.back();
            history.pop_back();
            bipartite = (old_bip != 0);
            if (u == -1) continue; // Redundant / same-component edge

            int v = parent[u];
            sz[v] = old_sz_v;
            w[u] = old_w;
            parent[u] = u;
            comps++;
        }
    }

    void rollback_to(int snap) {
        while ((int)history.size() > max(0, snap)) {
            rollback(1);
        }
    }
};

// Problem: Support FIFO edge insertions (push) and oldest-edge deletions (pop)
//          over a RollbackDSU for sliding-window connectivity & bipartiteness.
// Idea: Queue-like undo on a single rollback stack. Tag each edge on `ops` as
//       type 0 (front/A, oldest near top) or type 1 (back/B, newest near top).
//       On pop(): if no type-0 edges exist, rollback all and reverse ops into
//       type 0; if top is type 1, pop until |bufA| == |bufB| (or cntA == 0),
//       re-apply bufB below bufA so the oldest type-0 edge lands on top, then
//       rollback 1.
// Traps: Never mutate `dsu` directly while using `DSUQueue` (`ops.size()` must
//        match `dsu.history.size()`). Empty pop returns false.
// Complexity: Amortized O(log N * log Q) per push/pop, Space O(N + Q).
struct DSUQueue {
    struct Op {
        int u, v, type; // 0 = front (A, reverse order), 1 = back (B, push order)
    };
    RollbackDSU dsu;
    vector<Op> ops;
    int cntA;

    DSUQueue(int n = 0) { init(n); }

    void init(int n) {
        dsu.init(n);
        ops.clear();
        cntA = 0;
    }

    void push(int u, int v) {
        dsu.merge(u, v);
        ops.push_back({u, v, 1});
    }

    bool pop() {
        if (ops.empty()) return false;
        if (cntA == 0) {
            dsu.rollback_to(0);
            reverse(ops.begin(), ops.end());
            for (int i = 0; i < (int)ops.size(); i++) {
                ops[i].type = 0;
                dsu.merge(ops[i].u, ops[i].v);
            }
            cntA = (int)ops.size();
        } else if (ops.back().type == 1) {
            vector<Op> bufA, bufB;
            while (cntA > 0 && (bufA.empty() || bufA.size() < bufB.size())) {
                Op cur = ops.back();
                ops.pop_back();
                dsu.rollback(1);
                if (cur.type == 0) {
                    bufA.push_back(cur);
                    cntA--;
                } else {
                    bufB.push_back(cur);
                }
            }
            for (int i = (int)bufB.size() - 1; i >= 0; i--) {
                dsu.merge(bufB[i].u, bufB[i].v);
                ops.push_back(bufB[i]);
            }
            for (int i = (int)bufA.size() - 1; i >= 0; i--) {
                dsu.merge(bufA[i].u, bufA[i].v);
                ops.push_back(bufA[i]);
                cntA++;
            }
        }
        dsu.rollback(1);
        ops.pop_back();
        cntA--;
        return true;
    }

    bool bipartite() const { return dsu.bipartite; }
    int comps() const { return dsu.comps; }
    int size() const { return (int)ops.size(); }
};

int main() {
    // Example 1: Rollback DSU with Snapshots & Bipartite Check
    RollbackDSU dsu(4);
    dsu.merge(1, 2);
    int snap1 = dsu.snapshot();

    dsu.merge(2, 3);
    dsu.merge(3, 1); // Odd cycle 1-2-3-1
    cout << "Bipartite with triangle: " << (dsu.bipartite ? "YES" : "NO") << "\n";
    cout << "Components: " << dsu.comps << "\n";

    dsu.rollback_to(snap1);
    cout << "Bipartite after rollback: " << (dsu.bipartite ? "YES" : "NO") << "\n";
    cout << "Components after rollback: " << dsu.comps << "\n";

    // Example 2: Sliding-Window FIFO DSUQueue
    DSUQueue q(4);
    q.push(1, 2);
    q.push(2, 3);
    q.push(3, 4);
    cout << "Queue bipartite (path): " << (q.bipartite() ? "YES" : "NO") << "\n";

    q.push(4, 1); // Even cycle 1-2-3-4-1
    cout << "Queue bipartite (even cycle): " << (q.bipartite() ? "YES" : "NO") << "\n";

    q.pop(); // Remove oldest edge (1, 2)
    cout << "Components after FIFO pop: " << q.comps() << ", size: " << q.size() << "\n";
    return 0;
}
