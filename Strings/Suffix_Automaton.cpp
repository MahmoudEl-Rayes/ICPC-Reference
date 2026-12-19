// ============================================================================
// Suffix Automaton (SAM) - Clean User Template (Arbitrary Alphabet via map)
// ============================================================================
// When to use:
//   - Online SAM over arbitrary ASCII / large alphabets (uses map<char, int>).
//   - Fast to type onsite for substring existence, occurrence frequency, and
//     distinct substring counting. For tight TL on 'a'..'z' (N >= 5e5), use
//     array-based transitions in Suffix_Automaton_not_me.cpp.
//
// Notes & Traps:
//   - Pass n >= max(1, (int)s.size()) (or n + 1) so 2 * n covers all <= 2N - 1
//     states (for N = 1, 2 * 1 = 2 states: root 0 and state 1).
//   - Call calc() ONCE after all insert() calls before querying freq(s).
//   - Clones have cnt[clone] = 0 so endpos sizes are never double-counted.
//   - Distinct substrings = sum_{i=1..sz-1} (st[i].len - st[st[i].link].len).
//
// Complexity: Build O(N log sigma), calc() O(N), freq(P) O(|P| log sigma),
//             Space O(N).
// ============================================================================

#include <bits/stdc++.h>
using namespace std;
#define ll long long

struct SAM {
    struct state {
        map<char, int> nxt;
        int len = 0;
        int link = 0;
    };
    int sz = 0;
    int last = 0;
    vector<state> st;
    vector<ll> cnt;
    SAM(int n) {
        sz = 1;
        st.assign(2 * n, {});
        cnt.assign(2 * n, {});
        st[0].link = -1;
        last = 0;
    }
    void insert(char c) {
        int cur(sz++);
        int p(last);
        st[cur].len = st[p].len + 1;
        cnt[cur] = 1;
        while (~p && !st[p].nxt.count(c)) {
            st[p].nxt[c] = cur,
            p = st[p].link;
        }
        if (p == -1) {
            st[cur].link = 0;
        } else {
            int q(st[p].nxt[c]);
            if (st[p].len + 1 == st[q].len) {
                st[cur].link = q;
            } else {
                int clone(sz++);
                st[clone].len = st[p].len + 1;
                st[clone].link = st[q].link;
                st[clone].nxt = st[q].nxt;
                cnt[clone] = 0;
                while (~p && st[p].nxt[c] == q) {
                    st[p].nxt[c] = clone;
                    p = st[p].link;
                }
                st[q].link = st[cur].link = clone;
            }
        }
        last = cur;
    }
    void calc() {
        vector<int> ord(sz);
        vector<int> c(sz + 1);
        for (int i(1); i < sz; ++i) ++c[st[i].len];
        for (int i(1); i < sz; ++i) c[i] += c[i - 1];
        for (int i(1); i < sz; ++i) ord[--c[st[i].len]] = i;
        for (int i(sz - 2); ~i; --i) {
            int u(ord[i]);
            if (~st[u].link) cnt[st[u].link] += cnt[u];
        }
    }
    ll freq(string &s) {
        int u(0);
        for (auto &i : s) {
            if (!st[u].nxt.count(i)) return 0;
            u = st[u].nxt[i];
        }
        return cnt[u];
    }
};
