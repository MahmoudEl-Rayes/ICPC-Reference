// Offline KMP Automaton Table (DFA) + String DP
// Precomputes O(1) KMP state transitions aut[state][c] across the alphabet.
// Time: O(|pat| * ALPHABET) build, O(1) transition; Space: O(|pat| * ALPHABET).
// Preferred over lazy memoization for faster DP and Matrix Exponentiation.

const int MAX_PAT = 1005;
const int ALPHABET = 26; // 'a' to 'z'

// --- Global Variables ---
int pi_arr[MAX_PAT];
int aut[MAX_PAT][ALPHABET];
string pat;

// 1. Standard KMP Pi Array
void computePi(const string &P) {
    int n = P.size();
    pi_arr[0] = 0;
    for (int idx = 1, k = 0; idx < n; idx++) {
        while (k > 0 && P[idx] != P[k]) k = pi_arr[k - 1];
        k += (P[idx] == P[k]);
        pi_arr[idx] = k;
    }
}

// 2. Build Offline Automaton (DFA)
// aut[state][c] is the next border length after seeing ('a' + c).
void buildAutomaton(const string &P) {
    computePi(P);
    int n = P.size();

    // Loop through all possible states: 0 matched up to n matched
    for (int state = 0; state <= n; state++) {
        for (int c = 0; c < ALPHABET; c++) {

            // If we have a mismatch and we are not at the root
            if (state > 0 && ('a' + c) != P[state]) {
                // Fallback to the longest valid prefix border's transition
                aut[state][c] = aut[pi_arr[state - 1]][c];
            }
            else {
                // Either it's a match, or we are at state 0 and it's a mismatch
                aut[state][c] = state + (state < n && ('a' + c) == P[state]);
            }
        }
    }
}

// ========================================================================
// EXAMPLE: How to use it in DP (Maximize Pattern Occurrences)
// ========================================================================
const int MAXN = 10005;
int dp[MAXN][MAX_PAT];
string s;

int solve_dp(int idx = 0, int state = 0) {
    if (idx == (int)s.size()) return 0;

    int &ret = dp[idx][state];
    if (~ret) return ret;
    ret = 0;

    auto evaluate_char = [&](int c) {
        int next_state = aut[state][c];
        int added_score = 0;

        // If pattern fully matched, count it and fallback
        if (next_state == (int)pat.size()) {
            added_score = 1;
            next_state = pi_arr[next_state - 1];
        }
        return added_score + solve_dp(idx + 1, next_state);
    };

    if (s[idx] == '?') {
        for (int c = 0; c < ALPHABET; ++c)
            ret = max(ret, evaluate_char(c));
    } else {
        ret = evaluate_char(s[idx] - 'a');
    }

    return ret;
}

// ========================================================================
// SETUP (Call init(pat) before solving)
// ========================================================================
void init(string pattern_str) {
    pat = pattern_str;
    buildAutomaton(pat);
    memset(dp, -1, sizeof dp);
}
