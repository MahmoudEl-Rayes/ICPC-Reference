// Suffix Automaton: Longest Common Substring of K Strings (LCS-K)
//
// Problem:
// Given K strings, find the length of the Longest Common Substring appearing
// in all K strings (e.g., SPOJ LCS2).
//
// Idea (Link Tree Propagation):
// 1. Build the SAM on the first string S_1.
// 2. Initialize global_min[v] = st[v].len for every state v.
// 3. For each remaining string S_i:
//    a. Stream S_i through the SAM, recording max match length in curr_max[v].
//    b. Propagate in descending order of st[u].len up suffix links:
//       curr_max[parent] = max(curr_max[parent], min(st[parent].len, curr_max[u])).
//    c. Update global_min[v] = min(global_min[v], curr_max[v]).
// 4. Answer is max(global_min[v]) over all states v.
//
// Trap:
// Skipping link-tree propagation fails because streaming only updates visited
// states and leaves their suffix-link ancestors at 0.
//
// Complexity:
// - Time: O(sum |S_i|)
// - Space: O(|S_1| * sigma)

    int get_lcs_of_k_strings(const vector<string>& strings) {
        if (strings.empty()) return 0;
        if (strings.size() == 1) return strings[0].length();

        // Assumption: Suffix Automaton is ALREADY built on strings[0]
        int n_states = sz;

        // Initialize global minimums to the max possible length at each state
        vector<int> global_min(n_states, 0);
        for (int i = 0; i < n_states; i++) {
            global_min[i] = st[i].len;
        }

        // Precompute reverse topological order (Bucket Sort by length in O(N))
        // This is strictly required to propagate values up the link tree safely
        int max_len = 0;
        for (int i = 0; i < n_states; i++) max_len = max(max_len, st[i].len);

        vector<vector<int>> buckets(max_len + 1);
        for (int i = 1; i < n_states; i++) {
            buckets[st[i].len].push_back(i);
        }

        vector<int> topo_order;
        for (int l = max_len; l >= 1; l--) {
            for (int u : buckets[l]) topo_order.push_back(u);
        }

        // Process all subsequent strings
        for (int i = 1; i < strings.size(); i++) {
            vector<int> curr_max(n_states, 0);
            int v = 0;
            int l = 0;

            // 1. Stream the string to find local maximums
            for (char c : strings[i]) {
                int ch = c - 'a';

                while (v != 0 && !st[v].next[ch]) {
                    v = st[v].link;
                    l = st[v].len;
                }

                if (st[v].next[ch]) {
                    v = st[v].next[ch];
                    l++;
                }

                // Record the max match length reached at this specific node
                curr_max[v] = max(curr_max[v], l);
            }

            // 2. Propagate match lengths up the suffix link tree
            // If a state was reached, its suffix link parent was also implicitly reached.
            for (int u : topo_order) {
                int p = st[u].link;
                if (p != -1) {
                    // The parent's match length is capped by its own maximum physical length
                    curr_max[p] = max(curr_max[p], min(st[p].len, curr_max[u]));
                }
                // Update the global intersection of lengths
                global_min[u] = min(global_min[u], curr_max[u]);
            }
        }

        // The answer is the maximum valid length that survived across ALL strings
        int ans = 0;
        for (int i = 0; i < n_states; i++) {
            ans = max(ans, global_min[i]);
        }

        return ans;
    }
