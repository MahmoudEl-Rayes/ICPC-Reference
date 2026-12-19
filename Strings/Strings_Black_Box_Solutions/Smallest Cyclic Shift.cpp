// Minimum Lexicographical Rotation (Smallest Cyclic Shift - Booth/Two-Pointer)
// Finds the 0-based starting index of the lexicographically smallest cyclic
// shift of string s.
//
// Complexity:
// - Time: O(N)
// - Space: O(1)

int min_cyclic_shift(const string& s) {
    int n = s.length();
    int i = 0, j = 1, k = 0;

    while (i < n && j < n && k < n) {
        // Compare characters with cyclic wrapping using modulo
        char a = s[(i + k) % n];
        char b = s[(j + k) % n];

        if (a == b) {
            k++;
        } else {
            // If the sequence starting at 'i' is larger, skip the whole block
            if (a > b) {
                i += k + 1;
            } else {
                j += k + 1;
            }

            // If pointers collide, push 'j' forward
            if (i == j) {
                j++;
            }
            k = 0; // Reset match length for the next comparison
        }
    }

    return min(i, j);
}

// Example Usage:
// string s = "aba";
// int best_start = min_cyclic_shift(s);
// cout << "Smallest shift starts at index: " << best_start << "\n";
// cout << "The string is: " << s.substr(best_start) + s.substr(0, best_start) << "\n";
