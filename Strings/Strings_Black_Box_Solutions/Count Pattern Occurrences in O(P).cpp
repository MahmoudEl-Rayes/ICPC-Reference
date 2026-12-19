// Suffix Automaton: Count Pattern Occurrences in O(|P|) (endpos size)
//
// Problem:
// Given a text T of length N and Q queries with pattern P, output how many
// times P appears in T as a contiguous substring.
//
// Idea:
// 1. Physical Occurrences: Each newly extended state cur represents a physical
//    prefix of T, so mark cnt[cur] = 1.
// 2. Clones: Cloned states only split transitions and do not create new
//    endpoints, so cnt[clone] = 0.
// 3. Propagation: Suffix links form a tree; push cnt up from leaves to root by
//    processing states in descending order of len using O(N) bucket sort
//    (avoids O(N log N) std::set overhead).
//
// Complexity:
// - Time: O(|T|) build and propagate, O(|P|) per query.
// - Space: O(|T| * sigma)

struct SuffixAutomaton {
    struct Node {
        int len, link;
        int cnt; // Number of occurrences (size of endpos set)
        int next[26]; // Optimized to array for strict Time Limits

        Node() {
            len = 0; link = -1; cnt = 0;
            memset(next, 0, sizeof next);
        }
    };

    vector<Node> st;
    int sz, last;

    SuffixAutomaton(const string& s) {
        st.assign(s.length() * 2 + 5, Node());
        sz = 1;
        last = 0;

        for (int i = 0; i < s.length(); i++) {
            sa_extend(s[i] - 'a'); // Assuming lowercase English letters
        }

        // MUST be called exactly once after the entire text is built
        build_counts();
    }

    void sa_extend(int c) {
        int cur = sz++;
        st[cur].len = st[last].len + 1;

        // 1. A physical prefix is added. Mark its count as 1.
        st[cur].cnt = 1;

        int p = last;
        while (p != -1 && !st[p].next[c]) {
            st[p].next[c] = cur;
            p = st[p].link;
        }
        if (p == -1) {
            st[cur].link = 0;
        } else {
            int q = st[p].next[c];
            if (st[p].len + 1 == st[q].len) {
                st[cur].link = q;
            } else {
                int clone = sz++;
                st[clone].len = st[p].len + 1;
                for(int i=0; i<26; i++) st[clone].next[i] = st[q].next[i];
                st[clone].link = st[q].link;

                // 2. Clones represent no new physical endpoints.
                st[clone].cnt = 0;

                while (p != -1 && st[p].next[c] == q) {
                    st[p].next[c] = clone;
                    p = st[p].link;
                }
                st[q].link = st[cur].link = clone;
            }
        }
        last = cur;
    }

    // 3. Propagate the counts bottom-up in the link tree in O(N)
    void build_counts() {
        int max_len = 0;
        for (int i = 0; i < sz; i++) {
            max_len = max(max_len, st[i].len);
        }

        // O(N) Bucket Sort by length
        vector<vector<int>> buckets(max_len + 1);
        for (int i = 1; i < sz; i++) {
            buckets[st[i].len].push_back(i);
        }

        // Process from longest to shortest
        for (int l = max_len; l >= 1; l--) {
            for (int u : buckets[l]) {
                if (st[u].link != -1) {
                    // Push occurrences up to the suffix link parent
                    st[st[u].link].cnt += st[u].cnt;
                }
            }
        }
    }

    // Returns the exact number of times P occurs in the text.
    int get_occurrences_count(const string& P) {
        int vtx = 0;
        for (char c : P) {
            int ch = c - 'a';
            if (!st[vtx].next[ch]) {
                return 0; // Pattern does not exist
            }
            vtx = st[vtx].next[ch];
        }
        return st[vtx].cnt;
    }
};

// Usage Example:

void solve() {
    string text = "abacabadabacaba";

    // 1. O(N) Build Phase
    SuffixAutomaton sam(text);

    // 2. O(|P|) Query Phase
    cout << sam.get_occurrences_count("aba") << '\n';  // Outputs: 4
    cout << sam.get_occurrences_count("bac") << '\n';  // Outputs: 2
    cout << sam.get_occurrences_count("z") << '\n';    // Outputs: 0
}
