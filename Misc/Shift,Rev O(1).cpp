/*
 * ============================================================================
 * Virtual Array Operations in O(1) (Shift, Reverse, Range Queries mapping)
 * ============================================================================
 * This technique allows you to perform Shifts and Reverses on the Array in O(1)
 * by changing the State (offset & dir) instead of modifying the elements themselves.
 * It also includes how to map these updates with a Segment Tree to handle Range Queries.
 */

#include <iostream>
using namespace std;

// Basic variables to control the virtual array state
long long offset = 0;
long long dir = 1; // 1 = Right (Normal), -1 = Left (Reversed)

// Modulo function to avoid negative numbers issues in C++
long long mod(long long x, long long n) {
    return (x % n + n) % n;
}

/* ============================================================================
 * 1. O(1) Global Operations
 * ============================================================================ */

// 1. Shift Left by K
// The element that was at index K will come to the front
void shift_left(long long k, long long n) {
    offset = mod(offset + dir * k, n);
}

// 2. Shift Right by K
// We go backward by K steps
void shift_right(long long k, long long n) {
    offset = mod(offset - dir * k, n);
}

// 3. Reverse (0 to X) & (X+1 to N-1)
// The element that was at index X becomes the first, and the direction is reversed
void reverse_prefix_suffix(long long x, long long n) {
    offset = mod(offset + dir * x, n);
    dir = -dir;
}

// 4. Reverse All Array
// As if you are reversing from 0 to N-1
void reverse_all(long long n) {
    offset = mod(offset + dir * (n - 1), n);
    dir = -dir;
}


/* ============================================================================
 * 2. Queries Mapping
 * ============================================================================ */

// Dummy function for the Segment Tree for illustration only
void update_tree(long long l, long long r, long long value) {
    // Implement your Segment Tree update here
}

// Point Query: Get the real index in the original array
long long get_original_index(long long i, long long n) {
    return mod(offset + dir * i, n);
}

// Range Query: Map the virtual range to the Segment Tree
void range_query_segment_tree(long long L, long long R, long long n, long long value) {
    // 1. Calculate the real start and length
    long long len = R - L + 1;
    long long real_L = mod(offset + dir * L, n);

    // 2. Split the range (if necessary) and pass it to the Segment Tree
    if (dir == 1) {
        // Case: Direction is right
        // The range starts from real_L and moves right by len steps
        long long real_R = real_L + len - 1;

        if (real_R < n) {
            // Didn't exceed the end of the Array (One query)
            update_tree(real_L, real_R, value);
        } else {
            // The range wrapped around to the beginning (2 queries)
            update_tree(real_L, n - 1, value); // First part to the end
            update_tree(0, real_R % n, value); // Second part from the beginning
        }
    } else {
        // Case: Direction is left/reversed (dir == -1)
        // The range starts from real_L but moves left (backward) by len steps
        long long real_R = real_L - len + 1;

        if (real_R >= 0) {
            // Didn't pass zero (One query) - Note that real_R is the smaller one, so we put it as the start
            update_tree(real_R, real_L, value);
        } else {
            // The range wrapped around from behind (2 queries)
            update_tree(0, real_L, value);             // First part up to zero
            update_tree(n + real_R, n - 1, value);     // Second part wrapped from behind
        }
    }
}


/* ============================================================================
 * 3. 2N Trick (Array Duplication) Mapping
 * ============================================================================
 * By duplicating the array (size 2N), we avoid the wrap-around splitting logic 
 * for Range Queries. However, updates must be applied to both the original 
 * element and its "shadow" (mirror) copy.
 * ============================================================================ */

// Point Update (2N Trick): Update both the original and its shadow
void point_update_2n(long long i, long long value, long long n) {
    long long p = mod(offset + dir * i, n);
    
    // Update both locations in the 2N Segment Tree
    // update_tree(p, p, value);         // Original
    // update_tree(p + n, p + n, value); // Shadow
}

// Range Query (2N Trick): Single continuous segment query (No Splitting!)
long long range_query_2n(long long L, long long R, long long n) {
    long long len = R - L + 1;
    
    // If direction is right, start at L's physical position.
    // If direction is reversed, R is physically on the left, so start at R's position.
    long long P = (dir == 1) ? mod(offset + L, n) : mod(offset - R, n);
    
    // Single query on the 2N Segment Tree
    // return query_tree(P, P + len - 1); 
    return 0; // Dummy return
}

// Range Update (2N Trick): Update the main range and its shadow range
void range_update_2n(long long L, long long R, long long value, long long n) {
    long long len = R - L + 1;
    long long P = (dir == 1) ? mod(offset + L, n) : mod(offset - R, n);

    // 1. Update the main continuous range
    // update_tree(P, P + len - 1, value);

    // 2. Update the "shadow" range to keep the cyclic nature intact
    if (P + len - 1 < n) {
        // Shadow is entirely in the second half of the 2N array
        // update_tree(P + n, P + len - 1 + n, value);
    } else {
        // Shadow wraps around (split between the beginning and the end of the 2N array)
        // update_tree(0, (P + len - 1) % n, value);
        // update_tree(P + n, 2 * n - 1, value);
    }
}