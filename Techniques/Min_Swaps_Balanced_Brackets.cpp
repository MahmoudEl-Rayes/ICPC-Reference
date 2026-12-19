// ============================================================================
// Minimum Adjacent Swaps to Make a Balanced Bracket Sequence
// ============================================================================
// When to use:
//   - Given a bracket string (e.g., `(` and `)`, or `[` and `]`), find the
//     minimum number of ADJACENT character swaps to make it balanced.
//   - Returns `-1` if balancing is impossible (odd length, unequal counts of
//     open and close brackets, or any invalid character).
//   - Note (Different Problem -- Arbitrary Non-Adjacent Swaps):
//       If you may swap ANY two indices, the answer is `(max_imbalance + 1) / 2`
//       where `max_imbalance = max(0, max_prefix(close - open))`.
//
// Complexities (N = |chars|):
//   - swapCount: O(N) time, O(1) auxiliary space
//
// Indexing & Traps:
//   - Answer can reach `(N / 2) * (N / 2 + 1) / 2` (for `))...((`), which
//     overflows 32-bit `int` when `N >= 131072`; always use `ll`.
//   - Empty string `""` is balanced and returns `0`.
//   - Default bracket pair is `'('` and `')'`; pass `'['`, `']'` for square
//     brackets. Returns `-1` if `open_ch == close_ch`.
// ============================================================================

// Problem: Compute the minimum number of ADJACENT swaps needed to turn `chars`
//          into a balanced bracket sequence, or `-1` if impossible.
// Idea: Track counts of opening (`countLeft`) and closing (`countRight`)
//       brackets seen so far, and `imbalance = countRight - countLeft` whenever
//       unmatched closing brackets precede the current position. Each opening
//       bracket encountered while `imbalance > 0` must bubble left past those
//       `imbalance` excess closing brackets (`swaps += imbalance`, `imbalance--`).
// Traps: Must return `-1` for odd length, unequal open/close totals, unexpected
//        characters, or `open_ch == close_ch`. Use `ll` for `swaps` to prevent
//        32-bit overflow (up to ~N^2 / 8).
// Complexity: Time O(N), Space O(1).
ll swapCount(const string &chars, char open_ch = '(', char close_ch = ')') {
    int n = (int)chars.size();
    if (open_ch == close_ch || (n & 1)) return -1;

    int countLeft = 0, countRight = 0;
    ll swaps = 0;
    int imbalance = 0;

    for (int i = 0; i < n; i++) {
        if (chars[i] == open_ch) {
            countLeft++;
            if (imbalance > 0) {
                swaps += imbalance;
                imbalance--;
            }
        } else if (chars[i] == close_ch) {
            countRight++;
            imbalance = countRight - countLeft;
        } else {
            return -1;
        }
    }

    if (countLeft != countRight) return -1;
    return swaps;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    cout << "swapCount(\"))((\"): " << swapCount("))((") << "\n";            // 3
    cout << "swapCount(\"[]][][\", '[', ']'): " << swapCount("[]][][", '[', ']') << "\n"; // 2
    cout << "swapCount(\"(((\"): " << swapCount("(((") << "\n";              // -1
    cout << "swapCount(\"((\"): " << swapCount("((") << "\n";                // -1
    return 0;
}
