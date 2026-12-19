// PBDS Ordered Set (Policy-Based Data Structure)
// Acts exactly like a `std::set` (stores unique elements in sorted order),
// but adds two highly powerful O(log N) operations: finding the k-th element,
// and finding the number of elements strictly less than a value.
//
// Time Complexities:
// - Insertion / Deletion: O(log N)
// - find_by_order(k): O(log N)
// - order_of_key(x): O(log N)
//
// Usage:
// ordered_set<int> os;
// os.insert(10);
// os.insert(20);
//
// // 1. find_by_order(k): Returns an iterator to the k-th smallest element (0-indexed)
// cout << *os.find_by_order(1) << "\n"; // Prints 20
//
// // 2. order_of_key(x): Returns the number of elements strictly smaller than x
// cout << os.order_of_key(15) << "\n"; // Prints 1 (only '10' is smaller)
//
// Note: MULTISET WORKAROUND:
// If you change `less<T>` to `less_equal<T>` to allow duplicates, the `.erase(val)`
// function will break (it won't find the element properly).
// The safest way to make an ordered multiset is to store pairs with a unique ID:
// `ordered_set<pair<int, int>>` and insert `{val, time_counter++}`.

#include <ext/pb_ds/assoc_container.hpp>
#include <ext/pb_ds/tree_policy.hpp>
using namespace __gnu_pbds;

template<class T>
using ordered_set = tree<T, null_type, less<T>, rb_tree_tag, tree_order_statistics_node_update>;