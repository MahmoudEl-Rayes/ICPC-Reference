// ============================================================================
// 2-Satisfiability (2-SAT) Solver via Tarjan's SCC
// ============================================================================
// When to use:
//   - Assign boolean values to N variables `x_1 .. x_n` satisfying a set of
//     2-literal clauses: OR, XOR, XNOR/EQUIV, IMPLIES, NAND, FORCE TRUE/FALSE.
//   - For "at most one of k literals is true", avoid O(k^2) pairwise NANDs:
//     introduce prefix auxiliary variables `p_i` (`x_i => p_i`, `p_i => p_{i+1}`,
//     `p_i => !x_{i+1}`) in O(k) clauses.
//
// Complexities (N = variables, M = implication edges):
//   - Clause builders: O(1) each
//   - solve:           O(N + M)
//   - Space:           O(N + M)
//
// Indexing & Traps:
//   - 1-BASED variable indexing `[1..n]`:
//     - Node `i` in `[1..n]` represents `x_i = TRUE`.
//     - Node `i + n` (`Not(i)`) represents `x_i = FALSE`.
//   - All clause builders accept BOTH positive literals `i` and negated
//     literals `Not(i)` seamlessly (`Not(Not(x)) == x`).
//   - Returns `true` for `n == 0` (vacuously satisfiable).
//   - `solve()` resets all Tarjan arrays (including `in_st`), so it is safe to
//     call `solve()` multiple times even after adding more clauses.
// ============================================================================

// Problem: Decide whether a 2-CNF boolean formula on `n` variables is
//          satisfiable, and construct a valid truth assignment if one exists.
// Idea: Build the implication graph on `2n` literals where `(a OR b)` adds
//       `!a -> b` and `!b -> a`. Run Tarjan's SCC: unsatisfiable iff some `i`
//       and `Not(i)` share an SCC. Otherwise, since Tarjan assigns smaller
//       `compId` to sinks (reverse topological order), setting
//       `ans[i] = (compId[i] < compId[Not(i)])` yields a valid assignment.
// Traps: Passing variable IDs outside `[1..2*n]` is ignored by `add_edge`.
//        Do not mix 0-based variable indices into this 1-based solver.
// Complexity: Time O(N + M), Space O(N + M).
struct TwoSat {
    int n;
    vector<vector<int>> adj;
    vector<int> dfn, low, compId, st;
    vector<bool> in_st;
    int timer = 0, comp_cnt = 0;

    // Initialize for n boolean variables (1-based: 1..n)
    TwoSat(int _n = 0) { init(_n); }

    void init(int _n) {
        n = _n;
        int sz = 2 * n + 2;
        adj.assign(sz, {});
        dfn.assign(sz, 0);
        low.assign(sz, 0);
        compId.assign(sz, 0);
        in_st.assign(sz, false);
        st.clear();
        timer = comp_cnt = 0;
    }

    // Returns the negated literal ID: x -> Not(x), Not(x) -> x
    inline int Not(int x) const {
        return x > n ? x - n : x + n;
    }

    // Direct implication edge: u => v
    inline void add_edge(int u, int v) {
        adj[u].push_back(v);
    }

    // --- Logical Clause Builders (accept both x and Not(x)) ---

    // (a OR b): !a => b and !b => a
    void add_or(int a, int b) {
        add_edge(Not(a), b);
        add_edge(Not(b), a);
    }

    // (a XOR b): (a OR b) AND (!a OR !b)
    void add_xor(int a, int b) {
        add_or(a, b);
        add_or(Not(a), Not(b));
    }

    // (a XNOR b) / (a == b): (a => b) AND (b => a)
    void add_equiv(int a, int b) {
        add_implies(a, b);
        add_implies(b, a);
    }

    // (a => b): (!a OR b)
    void add_implies(int a, int b) {
        add_or(Not(a), b);
    }

    // (a NAND b): (!a OR !b)
    void add_nand(int a, int b) {
        add_or(Not(a), Not(b));
    }

    // Force literal a to be TRUE: !a => a
    void force_true(int a) {
        add_edge(Not(a), a);
    }

    // Force literal a to be FALSE: a => !a
    void force_false(int a) {
        add_edge(a, Not(a));
    }

    // --- Tarjan's SCC Engine ---
    void dfs(int u) {
        dfn[u] = low[u] = ++timer;
        st.push_back(u);
        in_st[u] = true;

        for (int v : adj[u]) {
            if (!dfn[v]) {
                dfs(v);
                low[u] = min(low[u], low[v]);
            } else if (in_st[v]) {
                low[u] = min(low[u], dfn[v]);
            }
        }

        if (low[u] == dfn[u]) {
            ++comp_cnt;
            while (true) {
                int v = st.back();
                st.pop_back();
                in_st[v] = false;
                compId[v] = comp_cnt;
                if (u == v) break;
            }
        }
    }

    // Returns true if satisfiable and populates 1-based `ans[1..n]`
    bool solve(vector<bool> &ans) {
        timer = comp_cnt = 0;
        fill(dfn.begin(), dfn.end(), 0);
        fill(low.begin(), low.end(), 0);
        fill(compId.begin(), compId.end(), 0);
        fill(in_st.begin(), in_st.end(), false);
        st.clear();

        for (int i = 1; i <= 2 * n; ++i) {
            if (!dfn[i]) dfs(i);
        }

        ans.assign(n + 1, false);
        for (int i = 1; i <= n; ++i) {
            if (compId[i] == compId[Not(i)]) {
                return false; // Contradiction: x_i and !x_i in the same SCC
            }
            // Smaller compId means closer to a sink (reverse topological order)
            ans[i] = compId[i] < compId[Not(i)];
        }
        return true;
    }
};

int main() {
    // 3 variables (x_1, x_2, x_3):
    // (x_1 OR x_2), (x_2 => x_3), force x_1 = FALSE -> expected: 0, 1, 1
    TwoSat ts(3);
    ts.add_or(1, 2);
    ts.add_implies(2, 3);
    ts.force_false(1);

    vector<bool> res;
    if (ts.solve(res)) {
        cout << "Satisfiable:";
        for (int i = 1; i <= 3; i++) {
            cout << " x_" << i << "=" << (res[i] ? 1 : 0);
        }
        cout << "\n";
    } else {
        cout << "Unsatisfiable\n";
    }
    return 0;
}
