// Suffix Automaton: Longest Common Substring of Two Strings (LCS)
//
// Problem:
// Given two strings S and T, find their Longest Common Substring in linear time.
//
// Idea:
// 1. Build the Suffix Automaton on string S.
// 2. Stream string T through the automaton, maintaining current state v and
//    current match length l.
// 3. When no transition exists for T[i], follow suffix links v = st[v].link
//    and set l = st[v].len until a transition exists or root 0 is reached.
//
// Warnings:
// 1. Use a static array int next[26] for O(1) transitions (std::map adds O(log sigma)).
// 2. Works for 2 strings only; for K strings use link-tree propagation (LCS-K).
//
// Complexity:
// - Time: O(|S| + |T|)
// - Space: O(|S| * sigma)

    // Assuming this is a member function inside your SuffixAutomaton struct
    // initialized with string S.
    string get_longest_common_substring(const string& T) {
        int v = 0;             // Start at the root state
        int l = 0;             // Current match length
        int best_len = 0;      // Maximum match length found
        int best_pos = 0;      // Ending index of the best match in T

        for (int i = 0; i < T.length(); i++) {
            int c = T[i] - 'a'; // Assuming lowercase English letters

            // Fallback via suffix links until a valid transition is found
            while (v != 0 && !st[v].next[c]) {
                v = st[v].link;
                // Mathematically, the length drops to the max length of the fallback state
                l = st[v].len;
            }

            // If a transition exists, take it and increment the match length
            if (st[v].next[c]) {
                v = st[v].next[c];
                l++;
            }

            // Track the maximum length encountered
            if (l > best_len) {
                best_len = l;
                best_pos = i;
            }
        }

        // If no common substring exists (e.g., completely disjoint alphabets)
        if (best_len == 0) return "";

        // Extract the actual substring from T using the end position and length
        return T.substr(best_pos - best_len + 1, best_len);
    }
