// ============================================================================
// Min-Cost Max-Flow (MCMF - Successive Shortest Path with Johnson Potentials)
// ============================================================================
// When to use:
//   - Send maximum flow (or exact `goal` units of flow) from `s` to `t` with
//     minimum total cost (`sum(flow_e * cost_e)`).
//   - Handles negative initial edge costs (as long as there is NO reachable
//     positive-capacity negative-cost cycle).
//   - Max-Cost Max-Flow (Max Profit): negate edge costs (`-cost`), run
//     `solve(s, t)`, and negate the returned cost (`-res.second`). Requires no
//     positive-profit cycles in the original graph.
//   - For arbitrary min-cost flow (stop when augmenting becomes unprofitable),
//     break out of the while loop in `solve()` once `d[t] >= 0`.
//
// Complexities (V = vertices, E = edges, F = total pushed flow):
//   - Initial Bellman-Ford (only if neg == true): O(V * E)
//   - solve():                                    O(F * E log V)
//   - get_min_cut / get_edge_flows / reset_flows: O(V + E)
//   - Space:                                      O(V + E + mxid)
//
// Indexing & Traps:
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes (`sz = n + 10`,
//     all internal loops start at 0 so node 0 is never skipped).
//   - Edge `id` MUST be dense (e.g., 1..M) or `-1`; passing sparse huge IDs
//     (e.g., 1e9) causes MLE in `flow_through.assign(mxid + 10, 0)`.
//   - Negative cycles: detected cleanly during the initial Bellman-Ford pass
//     (`has_neg_cycle = true`, returns `{0, 0}`) instead of looping infinitely.
//   - `undirected` (`directed = false`) with `cost < 0` and `cap > 0` forms an
//     immediate negative 2-cycle (`u -> v -> u`); only use undirected edges
//     with non-negative costs.
//   - Keep `max_flow * max_path_cost` within signed 64-bit `ll`.
// ============================================================================

const ll inf = 1e18; // UPDATE: Must exceed max path cost

// Problem: Compute Minimum-Cost Maximum-Flow (or Min-Cost `goal`-Flow) from
//          `s` to `t`, with flow recovery by edge ID and Min-Cut extraction.
// Idea: If any edge has negative cost, run one Bellman-Ford pass from `s` to
//       initialize node potentials `potential[i]` (and detect reachable
//       negative cycles). Then repeatedly run Dijkstra on reduced non-negative
//       weights `cost + potential[u] - potential[v]`, update potentials, and
//       augment along the shortest path up to `goal - flow`.
// Traps: All loops MUST start at 0 so 0-based nodes / super-source 0 work.
//        `s == t` or `goal <= 0` returns `{0, 0}`.
// Complexity: Time O(V * E + F * E log V); Space O(V + E + mxid).
struct MCMF {
    struct edge {
        int u, v;
        ll cap, cost;
        int id;
        edge(int _u, int _v, ll _cap, ll _cost, int _id) {
            u = _u;
            v = _v;
            cap = _cap;
            cost = _cost;
            id = _id;
        }
    };

    int sz, s, t, mxid;
    ll flow, cost;
    vector<vector<int>> g;
    vector<edge> e;
    vector<ll> d, potential, flow_through;
    vector<int> par;
    bool neg, has_neg_cycle;

    MCMF() : sz(0), s(-1), t(-1), mxid(0), flow(0), cost(0),
             neg(false), has_neg_cycle(false) {}

    MCMF(int _n) {
        sz = _n + 10;
        s = -1;
        t = -1;
        flow = 0;
        cost = 0;
        g.assign(sz, vector<int>());
        neg = false;
        has_neg_cycle = false;
        mxid = 0;
    }

    void add_edge(int u, int v, ll cap, ll cost, int id = -1, bool directed = true) {
        if (cost < 0) neg = true;
        g[u].push_back((int)e.size());
        e.push_back(edge(u, v, cap, cost, id));
        g[v].push_back((int)e.size());
        e.push_back(edge(v, u, 0, -cost, -1));
        mxid = max(mxid, id);
        if (!directed) add_edge(v, u, cap, cost, id, true);
    }

    bool dijkstra() {
        par.assign(sz, -1);
        d.assign(sz, inf);
        priority_queue<pair<ll, int>, vector<pair<ll, int>>, greater<pair<ll, int>>> q;
        d[s] = 0;
        q.push({0, s});

        while (!q.empty()) {
            int u = q.top().second;
            ll nw = q.top().first;
            q.pop();

            if (nw != d[u]) continue;

            for (int i = 0; i < (int)g[u].size(); i++) {
                int id = g[u][i];
                int v = e[id].v;
                ll cap = e[id].cap;
                if (cap <= 0) continue;
                // Reduced cost adjusted with potentials (>= 0 when no negative cycle)
                ll w = e[id].cost + potential[u] - potential[v];
                if (d[u] + w < d[v]) {
                    d[v] = d[u] + w;
                    par[v] = id;
                    q.push({d[v], v});
                }
            }
        }

        for (int i = 0; i < sz; i++) {
            if (d[i] < inf) d[i] += (potential[i] - potential[s]);
        }
        for (int i = 0; i < sz; i++) {
            if (d[i] < inf) potential[i] = d[i];
        }
        return d[t] != inf;
    }

    ll send_flow(int v, ll cur) {
        if (par[v] == -1) return cur;
        int id = par[v];
        int u = e[id].u;
        ll w = e[id].cost;
        ll f = send_flow(u, min(cur, e[id].cap));
        cost += f * w;
        e[id].cap -= f;
        e[id ^ 1].cap += f;
        return f;
    }

    pair<ll, ll> solve(int _s, int _t, ll goal = inf) {
        s = _s;
        t = _t;
        flow = 0;
        cost = 0;
        has_neg_cycle = false;
        flow_through.assign(mxid + 10, 0);

        if (s == t || goal <= 0) return make_pair(0LL, 0LL);

        potential.assign(sz, 0);

        if (neg) {
            d.assign(sz, inf);
            d[s] = 0;
            bool relax = true;
            for (int i = 0; i < sz && relax; i++) {
                relax = false;
                for (int u = 0; u < sz; u++) {
                    if (d[u] == inf) continue;
                    for (int k = 0; k < (int)g[u].size(); k++) {
                        int id = g[u][k];
                        int v = e[id].v;
                        ll cap = e[id].cap, w = e[id].cost;
                        if (cap <= 0) continue;
                        if (d[u] + w < d[v]) {
                            d[v] = max(-inf, d[u] + w);
                            relax = true;
                        }
                    }
                }
                // sz-th iteration still relaxing => reachable negative cycle
                if (i == sz - 1 && relax) {
                    has_neg_cycle = true;
                    return make_pair(0LL, 0LL);
                }
            }
            for (int i = 0; i < sz; i++) {
                if (d[i] < inf) potential[i] = d[i];
            }
        }

        while (flow < goal && dijkstra()) {
            flow += send_flow(t, goal - flow);
        }

        for (int u = 0; u < sz; u++) {
            for (int id : g[u]) {
                if (e[id].id >= 0) flow_through[e[id].id] += e[id ^ 1].cap;
            }
        }
        return make_pair(flow, cost);
    }

    // Returns the edge IDs (for edges with id != -1) crossing the Minimum Cut
    vector<int> get_min_cut() {
        vector<int> cut_edges;
        if (s == t) return cut_edges;

        vector<bool> vis(sz, false);
        queue<int> q;
        q.push(s);
        vis[s] = true;
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int id : g[u]) {
                if (e[id].cap > 0 && !vis[e[id].v]) {
                    vis[e[id].v] = true;
                    q.push(e[id].v);
                }
            }
        }
        for (int i = 0; i < (int)e.size(); i += 2) {
            int u = e[i].u;
            int v = e[i].v;
            if (vis[u] && !vis[v] && e[i].cap + e[i ^ 1].cap > 0) {
                if (e[i].id != -1) {
                    cut_edges.push_back(e[i].id);
                }
            }
        }
        return cut_edges;
    }

    // Returns a list of {edge_id, flow_amount} for all edges that pushed flow
    vector<pair<int, ll>> get_edge_flows() {
        vector<pair<int, ll>> active_flows;
        for (int i = 0; i <= mxid; ++i) {
            if (flow_through[i] > 0) {
                active_flows.push_back({i, flow_through[i]});
            }
        }
        return active_flows;
    }

    // Clears all flow, returning the graph to its original state for a fresh solve
    void reset_flows() {
        flow = 0;
        cost = 0;
        has_neg_cycle = false;
        for (int i = 0; i < (int)e.size(); i += 2) {
            e[i].cap += e[i ^ 1].cap;
            e[i ^ 1].cap = 0;
        }
        flow_through.assign(mxid + 10, 0);
    }
};

int main() {
    // 0-based network (nodes 0..3): source = 0, sink = 3
    MCMF mcmf(4);
    mcmf.add_edge(0, 1, 2, 1, 1);
    mcmf.add_edge(0, 2, 2, 5, 2);
    mcmf.add_edge(1, 2, 1, -2, 3); // Negative cost edge (no negative cycle)
    mcmf.add_edge(1, 3, 1, 4, 4);
    mcmf.add_edge(2, 3, 3, 1, 5);

    auto [max_flow, min_cost] = mcmf.solve(0, 3);
    cout << "Max Flow: " << max_flow << ", Min Cost: " << min_cost << "\n";

    cout << "Active Edge Flows:\n";
    for (auto [id, fl] : mcmf.get_edge_flows()) {
        cout << "  Edge " << id << ": flow = " << fl << "\n";
    }

    cout << "Min Cut Edge IDs:";
    for (int id : mcmf.get_min_cut()) cout << " " << id;
    cout << "\n";
    return 0;
}
