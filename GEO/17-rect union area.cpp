// Area of union of axis-aligned rectangles [x1, x2] x [y1, y2] in O(N log N) time, O(N) space.
// Safe for negative coordinates up to +/- 1e9 and avoids 'x'/'y' macro collisions.
struct Rect {
    long long x1, y1, x2, y2;
};

long long rectUnionArea(const vector<Rect> &rects) {
    struct Event {
        long long cx;
        int y1, y2, type;
        bool operator<(const Event &o) const { return cx < o.cx; }
    };

    vector<long long> ys;
    ys.reserve(rects.size() * 2);
    for (const auto &r : rects) {
        if (r.x1 < r.x2 && r.y1 < r.y2) {
            ys.push_back(r.y1);
            ys.push_back(r.y2);
        }
    }
    sort(ys.begin(), ys.end());
    ys.erase(unique(ys.begin(), ys.end()), ys.end());
    int m = (int)ys.size() - 1; // number of elementary y-intervals
    if (m <= 0) return 0;

    vector<Event> events;
    events.reserve(rects.size() * 2);
    for (const auto &r : rects) {
        if (r.x1 < r.x2 && r.y1 < r.y2) {
            int l = lower_bound(ys.begin(), ys.end(), r.y1) - ys.begin();
            int h = lower_bound(ys.begin(), ys.end(), r.y2) - ys.begin() - 1;
            events.push_back({r.x1, l, h, 1});
            events.push_back({r.x2, l, h, -1});
        }
    }
    sort(events.begin(), events.end());

    vector<int> cnt(4 * m, 0);
    vector<long long> len(4 * m, 0);

    auto update = [&](auto &self, int node, int l, int r, int ql, int qr, int val) -> void {
        if (ql > r || qr < l) return;
        if (ql <= l && r <= qr) {
            cnt[node] += val;
        } else {
            int mid = (l + r) / 2;
            self(self, node * 2, l, mid, ql, qr, val);
            self(self, node * 2 + 1, mid + 1, r, ql, qr, val);
        }
        if (cnt[node] > 0) len[node] = ys[r + 1] - ys[l];
        else len[node] = (l == r) ? 0 : len[node * 2] + len[node * 2 + 1];
    };

    long long area = 0, last_x = events[0].cx;
    for (const auto &e : events) {
        area += (e.cx - last_x) * len[1];
        last_x = e.cx;
        update(update, 1, 0, m - 1, e.y1, e.y2, e.type);
    }
    return area;
}