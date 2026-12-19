#include <iostream>
#include <vector>
#include <algorithm>

using namespace std;

struct Edge {
    int a, b, cost;
};

int n, m;
vector<Edge> edges;
const int INF = 1000000000;

void solve()
{
    // d array defaults to 0. This acts as if there is a "super source"
    // connected to all vertices with 0-weight edges, allowing it to
    // find disconnected negative cycles.
    vector<int> d(n), p(n, -1);
    int x;

    // Phase 1: Relax edges n times
    for (int i = 0; i < n; ++i)
    {
        x = -1;
        for (Edge e: edges)
        {
            if (d[e.a] + e.cost < d[e.b])
            {
                d[e.b] = d[e.a] + e.cost;
                p[e.b] = e.a;
                x = e.b;
            }
        }
    }

    // Phase 2: Check for cycles and reconstruct
    if (x == -1)
        cout << "No negative cycle found.";
    else
    {
        // Step back n times to guarantee we are actually inside the cycle
        // rather than just on a path leading to it.
        for (int i = 0; i < n; ++i)
            x = p[x];

        vector<int> cycle;
        for (int v = x;; v = p[v])
        {
            cycle.push_back(v);
            if (v == x && cycle.size() > 1)
                break;
        }

        reverse(cycle.begin(), cycle.end());

        cout << "Negative cycle: ";
        for (int v: cycle)
            cout << v << ' ';
        cout << endl;
    }
}
