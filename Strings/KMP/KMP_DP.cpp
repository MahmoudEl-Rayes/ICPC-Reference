// ============================================================================
// KMP Automaton & Dynamic Programming (String DP)
// ============================================================================
// Treats the KMP pattern matcher as a finite state machine, tracking the
// current matched prefix length of the pattern (`br` or border) as a DP state.
//
// --- KMP + DP CHEAT SHEET ---
// 1. Core DP State:
//    - Usually `dp[idx][br]` (or `dp[idx_s][idx_t][br]` for 2 strings).
//    - `idx`: current position in the text being built/traversed.
//    - `br`: how many characters of `pat` are matched so far.
//
// 2. O(1) State Transitions (The Golden Rule):
//    - Do NOT run the KMP while-loop directly inside the DP.
//    - Memoize transitions in `mem_border[br][char]` via `get_border` for O(1).
//
// 3. Handling Pattern Completion (`br == pat.size()`):
//    - AVOID pattern (e.g., Virus): return `-OO` immediately if `br == pat.size()`
//      (BEFORE checking end-of-string base cases).
//    - MAXIMIZE/COUNT pattern: when `next_br == pat.size()`, add 1 to answer
//      and fallback to `pi[next_br - 1]` to allow overlapping occurrences.
//
// Time Complexity:  O(N * Pattern_Size * Alphabet_Size)
// Space Complexity: O(N * Pattern_Size)
// ============================================================================

const int MAXN = 1005;
const int MAX_PAT = 105;
const int OO = 0x3f3f3f3f;

string pat, s, t; // pat: pattern/virus, s & t: target strings
vector<int> pi;

int mem_border[MAX_PAT][128]; // 128 for ASCII characters

// 1. Standard KMP Pi Array
vector<int> computePi(const string &P) {
    int n = P.size();
    vector<int> LPS(n, 0);
    for (int idx = 1, k = 0; idx < n; idx++) {
        while (k > 0 && P[idx] != P[k]) k = LPS[k - 1];
        k += (P[idx] == P[k]);
        LPS[idx] = k;
    }
    return LPS;
}

// 2. O(1) DP Transition: next matched length after appending `c` to length `br`
int get_border(int br, char c) {
    // If pattern is already fully matched and DP didn't prune it
    if (br == (int)pat.size()) return pat.size();

    int &ret = mem_border[br][(int)c];
    if (~ret) return ret;

    int curr = br;
    while (curr > 0 && c != pat[curr]) curr = pi[curr - 1];
    curr += (c == pat[curr]);

    return ret = curr;
}

// ============================================================================
// PROBLEM TYPE 1: Maximize Pattern Occurrences (Fill wildcards '?')
// ============================================================================
int dp_max[MAXN][MAX_PAT];

int solve_maximize(int idx = 0, int br = 0) {
    if (idx == (int)s.size()) return 0;

    int &ret = dp_max[idx][br];
    if (~ret) return ret;
    ret = 0;

    auto evaluate_char = [&](char c) {
        int next_br = get_border(br, c);
        int added_score = 0;

        // If pattern fully matched, count it and fallback using Pi array
        if (next_br == (int)pat.size()) {
            added_score = 1;
            next_br = pi[next_br - 1];
        }
        return added_score + solve_maximize(idx + 1, next_br);
    };

    if (s[idx] == '?') {
        for (char c = 'a'; c <= 'z'; ++c)
            ret = max(ret, evaluate_char(c));
    } else {
        ret = evaluate_char(s[idx]);
    }

    return ret;
}

// ============================================================================
// PROBLEM TYPE 2: Longest Common Subsequence (LCS) Avoiding a Virus
// ============================================================================
int dp_lcs[105][105][105];

int solve_lcs_avoid(int i = 0, int j = 0, int br = 0) {
    // Base Case 1: Virus detected -> Invalid path
    if (br == (int)pat.size()) return -OO;

    // Base Case 2: End of strings
    if (i == (int)s.size() || j == (int)t.size()) return 0;

    int &ret = dp_lcs[i][j][br];
    if (~ret) return ret;

    // Leave a character from either string
    ret = max(solve_lcs_avoid(i + 1, j, br), solve_lcs_avoid(i, j + 1, br));

    // Match characters and transition the automaton
    if (s[i] == t[j]) {
        int next_br = get_border(br, s[i]);
        ret = max(ret, solve_lcs_avoid(i + 1, j + 1, next_br) + 1);
    }

    return ret;
}

// ============================================================================
// SETUP (Call init(pat) before solving)
// ============================================================================
void init(string pattern_str) {
    pat = pattern_str;
    pi = computePi(pat);
    memset(mem_border, -1, sizeof mem_border);
    memset(dp_max, -1, sizeof dp_max);
    memset(dp_lcs, -1, sizeof dp_lcs);
}
