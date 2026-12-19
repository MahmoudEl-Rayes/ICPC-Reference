// ============================================================================
// Ternary Search (Unimodal Function Minimization on Integers & Doubles)
// ============================================================================
// When to use:
//   - Find the minimum (or maximum) of a UNIMODAL function `f(x)` on `[l, r]`
//     without computing derivatives.
//   - To MAXIMIZE instead of minimize: flip `<` to `>` in both `f(mid1) < f(mid2)`
//     and the integer scan `current_val < best_val` (and sentinel `-INF`).
//   - Faster integer alternative when `f` has NO flat plateaus anywhere:
//     binary search on `f(mid) <= f(mid + 1)` (`r = mid` else `l = mid + 1`),
//     which uses ~1/2 as many function evaluations.
//
// Complexities (W = r - l + 1):
//   - ternary_search_int:    O(log_(3/2)(W)) calls to `f_int`, O(1) space
//   - ternary_search_double: 200 iterations (~400 calls to `f_double`), O(1) space
//
// Indexing & Traps:
//   - FLAT PLATEAU TRAP: Ternary search fails if `f(x)` has a flat constant
//     segment of length >= 2 strictly AWAY from the optimum (since
//     `f(mid1) == f(mid2)` cannot tell which side holds the optimum). A flat
//     plateau AT the optimum itself is handled safely.
//   - Integer loop MUST stop at `r - l <= 2` (NOT `r - l <= 1`, where
//     `(r - l) / 3 == 0` causes an infinite loop!), then brute-force `[l, r]`.
//   - Double version uses a fixed 200 iterations (`(2/3)^200 ~ 6e-36`) instead
//     of `while (r - l > eps)`, which can infinite-loop when `eps < ULP(l)`.
//   - Both functions return `{best_x, best_val}` on valid range `l <= r`.
// ============================================================================

// UPDATE: replace with your problem's unimodal integer objective function
ll f_int(ll x) {
    return abs(x - 5);
}

// UPDATE: replace with your problem's unimodal continuous objective function
double f_double(double x) {
    return (x * x) - (4.0 * x) + 4.0;
}

// Problem: Minimize a unimodal integer function `f_int(x)` over `x` in `[l, r]`,
//          returning `{best_x, f_int(best_x)}`.
// Idea: Split `[l, r]` into thirds with `mid1 = l + (r - l) / 3` and
//       `mid2 = r - (r - l) / 3`. Discard the worse outer third while
//       `r - l > 2`, then scan the remaining <= 3 integer points directly.
// Traps: Requires `l <= r` and `r - l <= LLONG_MAX`. Do NOT use if `f_int` has
//        flat plateaus strictly away from the optimum.
// Complexity: Time O(log(r - l + 1)) evaluations of `f_int`, Space O(1).
pair<ll, ll> ternary_search_int(ll l, ll r) {
    while (r - l > 2) {
        ll mid1 = l + (r - l) / 3;
        ll mid2 = r - (r - l) / 3;
        if (f_int(mid1) < f_int(mid2)) {
            r = mid2;
        } else {
            l = mid1;
        }
    }

    ll best_x = l;
    ll best_val = f_int(l);
    for (ll i = l + 1; i <= r; i++) {
        ll current_val = f_int(i);
        if (current_val < best_val) {
            best_val = current_val;
            best_x = i;
        }
    }
    return {best_x, best_val};
}

// Problem: Minimize a unimodal continuous function `f_double(x)` over `[l, r]`,
//          returning `{best_x, f_double(best_x)}`.
// Idea: Shrink `[l, r]` by 1/3 each step for a fixed 200 iterations, then
//       evaluate at the midpoint `l + (r - l) / 2.0`.
// Traps: Fixed 200 iterations reaches `(2/3)^200 ~ 6e-36` width (full `double`
//        precision even on `[-1e18, 1e18]`) without epsilon stall loops.
// Complexity: Time O(200) evaluations of `f_double`, Space O(1).
pair<double, double> ternary_search_double(double l, double r) {
    for (int i = 0; i < 200; i++) {
        double mid1 = l + (r - l) / 3.0;
        double mid2 = r - (r - l) / 3.0;
        if (f_double(mid1) < f_double(mid2)) {
            r = mid2;
        } else {
            l = mid1;
        }
    }

    double best_x = l + (r - l) / 2.0;
    return {best_x, f_double(best_x)};
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    pair<ll, ll> ri = ternary_search_int(-1000, 1000);
    cout << "Int min at x=" << ri.first << ", val=" << ri.second << "\n"; // 5, 0

    pair<double, double> rd = ternary_search_double(-100.0, 100.0);
    cout << fixed << setprecision(6);
    cout << "Double min at x=" << rd.first << ", val=" << rd.second << "\n"; // 2.0, 0.0
    return 0;
}
