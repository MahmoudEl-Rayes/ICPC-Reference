// Divide-and-conquer helper for closestPair
pair<T, pair<int, int>> closestPairHelper(int l, int r, vector<pair<pt, int>> &p) {
    if (r - l <= 3) {
        T best_d = -1;
        pair<int, int> best_idx = {-1, -1};
        for (int i = l; i < r; ++i) {
            for (int j = i + 1; j < r; ++j) {
                T d = sq(p[i].first - p[j].first);
                if (best_d < 0 || d < best_d) {
                    best_d = d;
                    best_idx = {p[i].second, p[j].second};
                }
            }
        }
        return {best_d, best_idx};
    }

    int mid = l + (r - l) / 2;
    T mid_x = p[mid].first.x;

    auto res = closestPairHelper(l, mid, p);
    auto right_res = closestPairHelper(mid, r, p);
    if (right_res.first < res.first) res = right_res;

    T &best_d = res.first;
    vector<pair<pt, int>> strip;
    for (int i = l; i < r; ++i) {
        T dx = p[i].first.x - mid_x;
        if (dx * dx < best_d) strip.push_back(p[i]);
    }

    sort(strip.begin(), strip.end(), [](const pair<pt, int> &a, const pair<pt, int> &b) {
        return a.first.y < b.first.y;
    });

    for (size_t i = 0; i < strip.size(); ++i) {
        for (size_t j = i + 1; j < strip.size(); ++j) {
            T dy = strip[j].first.y - strip[i].first.y;
            if (dy * dy >= best_d) break;
            T d = sq(strip[i].first - strip[j].first);
            if (d < best_d) res = {d, {strip[i].second, strip[j].second}};
        }
    }
    return res;
}

// Returns {min_squared_dist, {idx1, idx2}} in O(N log^2 N) time, O(N) space. Requires n >= 2.
pair<T, pair<int, int>> closestPair(const vector<pt> &pts) {
    int n = pts.size();
    assert(n >= 2);
    vector<pair<pt, int>> p(n);
    for (int i = 0; i < n; ++i) p[i] = {pts[i], i};

    sort(p.begin(), p.end(), [](const pair<pt, int> &a, const pair<pt, int> &b) {
        return a.first.x != b.first.x ? a.first.x < b.first.x : a.first.y < b.first.y;
    });

    return closestPairHelper(0, n, p);
}