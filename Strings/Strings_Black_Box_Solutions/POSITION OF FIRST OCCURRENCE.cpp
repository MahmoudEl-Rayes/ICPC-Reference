// Suffix Automaton: Position of First Occurrence (fpos)
//
// Problem:
// Given a text T of length N and Q queries with pattern P, find the 0-based
// starting index of the first occurrence of P in T (-1 if absent).
//
// Idea:
// 1. Standard state cur: added at character index i, so fpos[cur] = i.
// 2. Cloned state clone: suffix of q, so first occurrence matches q:
//    fpos[clone] = fpos[q].
// 3. Query P: walk the automaton to state v; first start index is
//    fpos[v] - |P| + 1. Always check for missing transitions before stepping.
//
// Complexity:
// - Time: O(|T|) build, O(|P|) per query.
// - Space: O(|T| * sigma)

    struct SuffixAutomaton {
        struct Node {
            int len, link, fpos;
            map<char, int> next; // Using map for generic alphabet, use array[26] for speed
        };

        vector<Node> st;
        int sz, last;

        SuffixAutomaton(const string& s) {
            st.assign(s.length() * 2 + 5, Node());
            st[0].len = 0;
            st[0].link = -1;
            sz = 1;
            last = 0;

            for (int i = 0; i < s.length(); i++) {
                sa_extend(s[i], i);
            }
        }

        void sa_extend(char c, int current_index) {
            int cur = sz++;
            st[cur].len = st[last].len + 1;

            // 1. Assign fpos to the newly created state
            st[cur].fpos = current_index;

            int p = last;
            while (p != -1 && !st[p].next.count(c)) {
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
                    st[clone].next = st[q].next;
                    st[clone].link = st[q].link;

                    // 2. The clone inherits the exact same first appearance as q
                    st[clone].fpos = st[q].fpos;

                    while (p != -1 && st[p].next[c] == q) {
                        st[p].next[c] = clone;
                        p = st[p].link;
                    }
                    st[q].link = st[cur].link = clone;
                }
            }
            last = cur;
        }

        // Returns 0-based starting index of the first occurrence of P, or -1 if absent.
        int get_first_occurrence(const string& P) {
            int vtx = 0;

            for (char c : P) {
                // Check for missing transition before stepping
                if (!st[vtx].next.count(c)) {
                    return -1;
                }
                vtx = st[vtx].next[c];
            }

            // Compute start index from end position
            return st[vtx].fpos - P.length() + 1;
        }
    };


void solve() {
    string text;
    cin >> text; // Example: "abacabadabacaba"

    // 1. BUILD PHASE (O(N))
    // Builds the automaton and computes fpos automatically.
    SuffixAutomaton sam(text);

    int q;
    cin >> q;

    // 2. QUERY PHASE (O(|P|) per query)
    while (q--) {
        string pattern;
        cin >> pattern;

        int start_idx = sam.get_first_occurrence(pattern);

        if (start_idx == -1) {
            cout << "Pattern not found in text.\n";
        } else {
            // Returns 0-based index; add 1 if 1-based indexing is required.
            cout << "First occurrence starts at index: " << start_idx << '\n';
        }
    }
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    solve();
    return 0;
}
