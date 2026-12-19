// Implicit Treap (Dynamic Sequence with Lazy Math, Reversal, Cut/Paste & Inverse Rank)
// Randomized BST indexed by position supporting O(log N) insert/erase anywhere, range reverse,
// cut/paste (move_to_front/back, cyclic_shift), range add/set, range sum/min/max, and value->index lookup.
// Use ONLY when structural array changes are required (for pure range math, use Segment Tree).
//
// Indexing & Bounds:
// - Strictly 0-based indices [0, n - 1]; all range methods take INCLUSIVE [L, R] (internally [L, R + 1)).
// - Values and aggregates use ll (long long); INF = 4e18.
//
// Complexity:
// - ins, del, reverse, move_to_front, move_to_back, cyclic_shift, add, set, qSum/qMin/qMax, getIndexByValue:
//   O(log N) expected.
// - Space: O(N).
//
// Usage:
//   Treap tr;
//   tr.ins(0, 100); tr.ins(1, 200); tr.ins(2, 300); // [100, 200, 300]
//   tr.reverse(0, 2);                               // [300, 200, 100]
//   tr.cyclic_shift(0, 2, 1);                       // Right shift by 1 -> [100, 300, 200]
//   int idx = tr.getIndexByValue(200);              // Returns 2 (returns -1 if absent)
//   tr.add(0, 1, 5); ll s = tr.qSum(0, 2);          // Range math (do NOT mix with getIndexByValue)
//
// Traps & Tips:
// - getIndexByValue(v) requires UNIQUE values and NO add()/set() calls (they mutate values without updating mp).
//   reverse(), cyclic_shift(), move_to_front/back(), ins(), del() are all 100% safe with getIndexByValue().
// - qMin(L, R) / qMax(L, R) require L <= R (an empty range returns 0, not INF / -INF).
// - cyclic_shift(L, R, k) shifts RIGHT by k and expects k >= 0 and L <= R (for left shift, pass len - k).
// - Uses rand() for priorities (15-bit on MinGW); for N > 10^5 on Windows, prefer mt19937 for priorities.
// - Pruning to save typing: drop Node::p + mp + getIndexByValue() if no value->index lookup;
//   drop sum/mn/mx/add/mul if no range math; drop move_to_front/back/cyclic_shift if only reverse is needed.
// - Memory: nodes are heap-allocated via new; del() frees removed nodes, but ~Treap() does not free the rest.
#include <bits/stdc++.h>
using namespace std;

using ll = long long;
const ll INF = 4e18;

struct Node {
    ll v, sum, mn, mx, add = 0, mul = 1;
    int sz = 1, pr = rand();
    bool rev = 0;
    Node *l = 0, *r = 0, *p = 0; // *p is OPTIONAL (Inverse Rank)
    Node(ll x) : v(x), sum(x), mn(x), mx(x) {}
};

int sz(Node *t) { return t ? t->sz : 0; }
ll sum(Node *t) { return t ? t->sum : 0; }
ll mn(Node *t) { return t ? t->mn : INF; }
ll mx(Node *t) { return t ? t->mx : -INF; }

void push(Node *t) {
    if (!t) return;
    if (t->rev) {
        swap(t->l, t->r);
        if (t->l) t->l->rev ^= 1;
        if (t->r) t->r->rev ^= 1;
        t->rev = 0;
    }
    if (t->mul != 1 || t->add != 0) {
        auto app = [&](Node *u, ll m, ll a) {
            if (!u) return;
            u->v = u->v * m + a;
            u->sum = u->sum * m + a * u->sz;
            u->mn = u->mn * m + a;
            u->mx = u->mx * m + a;
            u->mul *= m;
            u->add = u->add * m + a;
        };
        app(t->l, t->mul, t->add);
        app(t->r, t->mul, t->add);
        t->mul = 1;
        t->add = 0;
    }
}

void pull(Node *t) {
    if (!t) return;
    t->sz = 1;
    t->sum = t->v;
    t->mn = t->v;
    t->mx = t->v;
    if (t->l) {
        t->l->p = t; // OPTIONAL (Inverse Rank)
        t->sz += t->l->sz;
        t->sum += t->l->sum;
        t->mn = min(t->mn, t->l->mn);
        t->mx = max(t->mx, t->l->mx);
    }
    if (t->r) {
        t->r->p = t; // OPTIONAL (Inverse Rank)
        t->sz += t->r->sz;
        t->sum += t->r->sum;
        t->mn = min(t->mn, t->r->mn);
        t->mx = max(t->mx, t->r->mx);
    }
}

void split(Node *t, Node *&l, Node *&r, int k) {
    if (!t) return void(l = r = 0);
    push(t);
    if (sz(t->l) < k)
        split(t->r, t->r, r, k - sz(t->l) - 1), l = t;
    else
        split(t->l, l, t->l, k), r = t;
    pull(t);
    if (l) l->p = 0; // OPTIONAL (Inverse Rank)
    if (r) r->p = 0; // OPTIONAL (Inverse Rank)
}

void merge(Node *&t, Node *l, Node *r) {
    push(l);
    push(r);
    if (!l || !r)
        t = l ? l : r;
    else if (l->pr > r->pr)
        merge(l->r, l->r, r), t = l;
    else
        merge(r->l, l, r->l), t = r;
    pull(t);
    if (t) t->p = 0; // OPTIONAL (Inverse Rank)
}

struct Treap {
    Node *root = 0;
    unordered_map<ll, Node*> mp; // OPTIONAL: Tracks unique values for Inverse Rank

    // --- CORE STRUCTURE ---
    void ins(int i, ll v) {
        Node *l, *r;
        split(root, l, r, i);
        Node *u = new Node(v);
        mp[v] = u; // OPTIONAL (Inverse Rank)
        merge(root, l, u);
        merge(root, root, r);
    }

    void del(int i) {
        Node *l, *m, *r;
        split(root, l, r, i);
        split(r, m, r, 1);
        if (m) {
            mp.erase(m->v); // OPTIONAL (Inverse Rank)
            delete m;
        }
        merge(root, l, r);
    }

    // --- SEARCH --- [OPTIONAL: O(log N) Inverse Rank via Parent Pointers]
    int getIndexByValue(ll v) {
        if (!mp.count(v)) return -1;
        Node* u = mp[v];

        // Collect ancestors up to root and push lazy tags top-down
        vector<Node*> path;
        for (Node* cur = u; cur; cur = cur->p) path.push_back(cur);
        for (int i = (int)path.size() - 1; i >= 0; i--) push(path[i]);

        // Compute 0-based index while climbing up
        int idx = sz(u->l);
        for (Node* cur = u; cur->p; cur = cur->p) {
            if (cur->p->r == cur) idx += sz(cur->p->l) + 1;
        }
        return idx;
    }

    // --- STRUCTURAL HELPERS [OPTIONAL] ---
    void reverse(int L, int R) { upd(L, R + 1, [&](Node* t){ t->rev ^= 1; }); }

    void move_to_front(int L, int R) {
        Node *A, *B, *C;
        split(root, A, C, R + 1);
        split(A, A, B, L);
        merge(root, B, A);
        merge(root, root, C);
    }

    void move_to_back(int L, int R) {
        Node *A, *B, *C;
        split(root, A, C, R + 1);
        split(A, A, B, L);
        merge(root, A, C);
        merge(root, root, B);
    }

    void cyclic_shift(int L, int R, int k) {
        int len = R - L + 1;
        k %= len;
        if (k == 0) return;

        Node *A, *B, *C, *D;
        split(root, A, D, R + 1);
        split(A, A, C, R - k + 1);
        split(A, A, B, L);

        merge(root, A, C);
        merge(root, root, B);
        merge(root, root, D);
    }

    // --- MATH UPDATES [OPTIONAL] ---
    void add(int L, int R, ll v) { upd(L, R + 1, [&](Node* t){ t->add += v; t->v += v; t->sum += v*t->sz; t->mn += v; t->mx += v; }); }
    void set(int L, int R, ll v) { upd(L, R + 1, [&](Node* t){ t->mul = 0; t->add = v; t->v = v; t->sum = v*t->sz; t->mn = v; t->mx = v; }); }

    // --- QUERIES [OPTIONAL] ---
    ll qSum(int L, int R) { return query(L, R + 1, [&](Node* t){ return sum(t); }); }
    ll qMin(int L, int R) { return query(L, R + 1, [&](Node* t){ return mn(t); }); }
    ll qMax(int L, int R) { return query(L, R + 1, [&](Node* t){ return mx(t); }); }
    ll get(int i) { return qSum(i, i); }

    // Internal Helpers
    template<class F> void upd(int L, int R, F f) { Node *l, *m, *r; split(root, l, r, R); split(l, l, m, L); if(m) f(m); merge(root, l, m); merge(root, root, r); }
    template<class F> ll query(int L, int R, F f) { Node *l, *m, *r; split(root, l, r, R); split(l, l, m, L); ll res = m ? f(m) : 0; merge(root, l, m); merge(root, root, r); return res; }
};