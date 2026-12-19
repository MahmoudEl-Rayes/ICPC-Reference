// ============================================================================
// Game Theory: Games on Arbitrary Directed Graphs (Retrograde Analysis BFS)
// ============================================================================
//
// ============================================================================
// 1. PROBLEM, SETUP & WHY DAG DP / SPRAGUE-GRUNDY FAILS
// ============================================================================
// - Setup:
//     * 2-player impartial (or turn-encoded partisan) game on ANY directed
//       graph G = (V, E) with 1-BASED vertices [1..n].
//     * Cycles, self-loops (u -> u), and parallel edges (multiple u -> v) are
//       ALL allowed. Players take turns moving a token along a directed edge.
//     * Classifies EVERY vertex u in O(V + E) into one of 3 outcomes (from the
//       perspective of the player ABOUT TO MOVE from u):
//         - `state[u] ==  1` : WIN  (current player forces a win)
//         - `state[u] == -1` : LOSE (opponent forces a win)
//         - `state[u] ==  0` : DRAW (optimal play cycles forever)
//     * Simultaneously computes exact optimal game length `dist[u]` (moves
//       until a terminal state under optimal play; `-1` for Draw vertices).
// - Why Standard DAG DP / Sprague-Grundy Fails:
//     * Cycles cause infinite recursion in top-down DFS / topological DP.
//     * Cycles introduce a 3rd outcome (Draw), which normal mex / SG on DAGs
//       cannot represent.
//
// ============================================================================
// 2. ALGORITHM: KAHN-LIKE REVERSE PROPAGATION ON `radj[]`
// ============================================================================
// - Base / Terminal States (`dist[v] = 0`):
//     * Normal Play (`misere = false`): sink (`outdeg[v] == 0`) -> LOSE (`-1`).
//     * Misere Play (`misere = true`):  sink (`outdeg[v] == 0`) -> WIN  (` 1`).
//     * Custom Terminal States (e.g., capture / escape / goal states):
//       Pre-mark `state[v] = 1` or `state[v] = -1` BEFORE calling
//       `solve_retrograde(n)`, and do NOT add outgoing edges from `v`!
//       (Any pre-marked vertex is pushed to the BFS queue at `dist[v] = 0`.)
// - Reverse Propagation (pop decided vertex `v`, iterate `u` in `radj[v]`):
//     * Skip `u` if already decided (`state[u] != 0`).
//     * Case 1: `state[v] == -1` (v is Losing):
//       `u` has a move to a Losing state, so `u` IMMEDIATELY becomes Winning:
//           `state[u] = 1; dist[u] = dist[v] + 1; q.push(u);`
//     * Case 2: `state[v] == 1` (v is Winning):
//       `u` loses one safe exit -> decrement `outdeg[u]`.
//       ONLY when `--outdeg[u] == 0` do ALL outgoing edges from `u` lead to
//       Winning states, so `u` becomes Losing:
//           `state[u] = -1; dist[u] = dist[v] + 1; q.push(u);`
//     * Remaining vertices with `state[u] == 0` after BFS finishes are DRAW:
//       every undecided vertex has no edge to any Losing vertex and still has
//       >= 1 edge to another undecided vertex, so neither player can force a
//       win and both can stay inside the Draw set forever.
//
// ============================================================================
// 3. WHY ITERATIVE BFS STRICTLY BEATS RECURSIVE DFS (CP-ALGORITHMS)
// ============================================================================
// 1) Zero Stack Overflow: Safe on deep state graphs (`N = 2e5` or large grids).
// 2) Exact Remoteness `dist[u]` FOR FREE on Cyclic Graphs:
//    All terminals start at `dist = 0`, and every newly decided vertex gets
//    `dist[v] + 1`, so the FIFO queue pops vertices in non-decreasing `dist`:
//      * A Winning vertex `u` is decided by its FIRST Losing child `v` popped:
//            `dist[u] = 1 + min({ dist[v] : u -> v, state[v] == -1 })`
//        (Winner wins in MINIMUM moves.)
//      * A Losing vertex `u` is decided by its LAST Winning child `v` popped
//        (when `--outdeg[u]` reaches 0):
//            `dist[u] = 1 + max({ dist[v] : u -> v, state[v] == 1 })`
//        (Loser delays defeat for MAXIMUM moves.)
//
// ============================================================================
// 4. OPTIMAL MOVE RECONSTRUCTION (FROM CURRENT VERTEX `u`)
// ============================================================================
// Inspect all forward outgoing edges `u -> v`:
//   * If `state[u] ==  1` (Win):  pick `v` with `state[v] == -1` MINIMIZING `dist[v]`.
//   * If `state[u] == -1` (Lose): pick `v` with `state[v] ==  1` MAXIMIZING `dist[v]`.
//   * If `state[u] ==  0` (Draw): pick any `v` with `state[v] == 0` (stays Draw).
//
// ============================================================================
// 5. COMPLEXITY & WHEN GRAPH GAMES ACTUALLY BECOME HARD
// ============================================================================
// - Explicit state graph (revisiting vertices allowed): STRICTLY LINEAR
//   `O(V + E)` time and `O(V + E)` space - polynomial (in P, NOT NP-hard!).
// - Becomes PSPACE-complete if revisiting vertices is FORBIDDEN (Generalized
//   Geography: state requires a visited bitmask -> `O(N * 2^N)` states).
// - Becomes exponential `O(V^K)` in state count if `K` interacting tokens
//   move simultaneously on the same graph (product state space).
//
// ============================================================================
// 6. CLASSIC STATE-MODELING BLUEPRINT: "POLICEMAN & THIEF" ON A GRID
// ============================================================================
// - Setup: `R x C` grid with walls `'*'`, exit `'E'`. Policeman (P) moves
//   8-directionally, Thief (T) moves 4-directionally; optional skip-turn move.
//   Policeman wins if `P == T`; Thief wins if `T == Exit` (and `P != T`).
// - State Encoding: Vertex = 3-tuple `(P, T, P_turn)` -> `2 * (R * C)^2` states
//   (`P_turn = 1` means Policeman to move; `P_turn = 0` means Thief to move).
// - Turn-Dependent Terminal Classification (ALWAYS from player-to-move view!):
//     * `P_turn == 1` (Policeman to move):
//         - `P == T`    -> WIN  (`state =  1`)
//         - `T == Exit` -> LOSE (`state = -1`)
//     * `P_turn == 0` (Thief to move):
//         - `P == T`    -> LOSE (`state = -1`)
//         - `T == Exit` -> WIN  (`state =  1`)
//   Do NOT add outgoing edges from any terminal state (`P == T` or `T == Exit`).
// - CRITICAL BUG WARNING (cp-algorithms skip-turn reversal typo):
//     * A forward skip-turn edge goes `(P, T, turn) -> (P, T, !turn)`.
//     * Therefore its REVERSED edge MUST be added as:
//           `add_edge(id(P, T, turn), id(P, T, !turn))`
//       i.e. `radj[P][T][!turn].push_back({P, T, turn})` - NEVER put `!turn`
//       inside `radj[P][T][turn]`!
// - Explicit vs On-the-Fly Graph Trade-off:
//     * Explicit `radj[]` (this template): cleaner, faster to code, zero edge
//       reversal bugs when `V <= 1e6`.
//     * On-the-fly predecessor generation: saves memory when `V > 1e6` (e.g.,
//       large grid `(P, T, turn)` states), computing `outdeg` analytically and
//       generating predecessor cells inside the BFS loop without storing `radj`.
//
// ============================================================================
// 7. TRAPS & EDGE CASES
// ============================================================================
// - ALWAYS set `state[u]` BEFORE pushing `u` into the queue so no vertex is
//   ever pushed twice.
// - Parallel edges `(u -> v)` and self-loops `(u -> u)` work automatically:
//   `add_edge(u, v)` increments `outdeg[u]` once per edge and pushes `u` into
//   `radj[v]`, while `if (state[u] != 0) continue;` prevents double-deciding
//   `u` and prevents a self-loop from falsely decrementing `u` after decision.
//   (A vertex with a self-loop and only Winning exits keeps `outdeg >= 1` and
//   correctly remains Draw `0`!)
// - Remember to call `init_retrograde(n)` between test cases!
// ============================================================================

const int MAXN = 200005; // UPDATE: max number of game states + 5

vector<int> radj[MAXN];
int outdeg[MAXN], state[MAXN], dist[MAXN];

// Problem: Reset global retrograde graph arrays for 1-based vertices `[1..n]`.
// Idea: Clear reversed adjacency lists, zero `outdeg` & `state`, set `dist = -1`.
// Traps: Must be called before adding edges or pre-marking custom terminals.
// Complexity: Time O(N), Space O(1).
void init_retrograde(int n) {
    for (int i = 1; i <= n; i++) {
        radj[i].clear();
        outdeg[i] = 0;
        state[i] = 0;
        dist[i] = -1;
    }
}

// Problem: Add directed game move `u -> v` to the reversed graph.
// Idea: Store `u` in `radj[v]` for backward BFS and increment `outdeg[u]`.
// Traps: Do NOT add outgoing edges from pre-marked custom terminal states `u`.
//        Parallel edges and self-loops are handled automatically.
// Complexity: Time O(1) amortized, Space O(1).
void add_edge(int u, int v) {
    radj[v].push_back(u);
    outdeg[u]++;
}

// Problem: Classify all 1-based states `[1..n]` as Win (`1`), Lose (`-1`), or
//          Draw (`0`) and compute exact optimal move count `dist[u]`.
// Idea: Multi-source iterative BFS over `radj[]` starting from pre-marked
//       custom terminals and sink vertices (`outdeg[v] == 0`, `dist = 0`).
//       Losing `v` immediately turns undecided predecessor `u` into Winning;
//       Winning `v` decrements `outdeg[u]`, turning `u` Losing once `outdeg == 0`.
// Traps: Pre-mark custom terminals (`state[v] = 1` or `-1`) with no outgoing
//        edges BEFORE calling. Mutates `outdeg[]` in place.
// Complexity: Time O(V + E), Space O(V + E).
void solve_retrograde(int n, bool misere = false) {
    queue<int> q;
    for (int v = 1; v <= n; v++) {
        if (state[v] != 0) {
            dist[v] = 0;
            q.push(v);
        } else if (outdeg[v] == 0) {
            state[v] = misere ? 1 : -1;
            dist[v] = 0;
            q.push(v);
        }
    }
    while (!q.empty()) {
        int v = q.front();
        q.pop();
        for (int u : radj[v]) {
            if (state[u] != 0) continue;
            if (state[v] == -1) {
                state[u] = 1;
                dist[u] = dist[v] + 1;
                q.push(u);
            } else if (--outdeg[u] == 0) {
                state[u] = -1;
                dist[u] = dist[v] + 1;
                q.push(u);
            }
        }
    }
}
