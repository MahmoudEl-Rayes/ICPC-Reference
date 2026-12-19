# ICPC Competitive Programming Reference

A comprehensive C++ **Team Reference Document (TRD)** and algorithm library for **ICPC** and competitive programming contests, containing 250+ implementations across 14 categories along with an automated LaTeX notebook builder (`Build.py`) and ready-to-print PDF editions.

---

## Contents

| Category | Files | Highlights |
| --- | :---: | --- |
| **Combinatorics** | 8 | `nCr` precomputation, Stars & Bars, Lucas & Generalized Lucas Theorem, Catalan, Derangements & Stirling numbers, Integer Partitions |
| **Data Structures** | 37 | Segment Trees (Iterative, Lazy, Dynamic, Persistent, Persistent Lazy, 2D, Rollback, XOR Basis, Li-Chao 2D), Sparse Table (1D, 2D, Disjoint), Merge Sort Tree (with Fractional Cascading), SQRT Decomposition, Mo's Algorithm (Standard, Hilbert, 3D with Updates, Rollback Mo with DSU), Ordered Set |
| **Data Structures (Black Boxes)** | 18 | Fenwick / BIT (1D, 2D, Range Update, Ordered Multiset, BIT of Dynamic SegTree), Link-Cut Tree (Light, Bridges, Ultimate), Treap, Wavelet Tree, BigInt, Monotonic Queue, XOR Segment Tree |
| **DP** | 13 | Convex Hull Trick (CHT), Li-Chao Tree (Standard & Rollback), SOS DP, Broken Profile DP, Bitset & Bounded Knapsack, Tree DP (Standard, Knapsack, Rerooting), Add/Remove DP |
| **Game Theory** | 6 | Coin Turning, Green & Red-Black Hackenbush (Trees & Graphs), Retrograde Analysis, plus a LaTeX reference sheet (`Game_Theory_Reference.tex`) |
| **Geometry (`GEO`)** | 25 | 2D/3D primitives, Lines, Segments, Polygons, Polygon Cut, Point-in-Polygon, Convex Hull, Rotating Calipers (Max Diameter), Closest Pair, Circles, Minimum Enclosing Circle, Rectangle Union Area, Voronoi, Spherical Distance, Manhattan/Chebyshev |
| **Graph** | 27 | DSU (Standard, Bipartite, Rollback, Persistent), Flows (Dinic, MCMF, Kuhn, Hopcroft-Karp, Hungarian), Shortest Paths (Bellman-Ford, Floyd-Warshall, Kth Shortest Path, Negative Cycle, Shortest Cycle), Tarjan SCC, Bridges & Articulation Points, Online Bridges, 2-SAT, Euler Path, Dominator Tree, Kruskal & Second MST |
| **Math** | 17 | FFT, NTT, FFT Mod, FWHT, Polynomial Composition, Bostan-Mori, Matrix Exponentiation (Fast, Min Path, Running Sum), Gaussian Elimination (Real, Mod, Mod 2), Lagrange Interpolation, Wildcard String Matching |
| **Misc** | 2 | Permutation Rank, O(1) Shift & Reverse |
| **Number Theory** | 22 | Linear & Fast Sieve (up to $10^9$), Min_25 Sieve, Prime Counting, Miller-Rabin, Pollard-Rho Factorization, Linear Diophantine Equations, Möbius, Euler's Totient ($\varphi$), Floor Sum, Discrete Root, Power Tower, Pell Equation, Stern-Brocot, Fibonacci Pisano & LCM |
| **Strings** | 41 | KMP (Standard, Automaton, DP), Z-Algorithm, Aho-Corasick, Hashing (1D, 2D, Anti-Collision, Lazy SegTree, Rooted/Unrooted Tree Isomorphism), Manacher & Palindromic Tree, Suffix Array & Suffix Automaton, Trie & Persistent Binary Trie, plus Black-Box Solutions |
| **Techniques** | 23 | XOR Basis (Standard, Advanced, Rank), Bitmasks (Base 3/4, Bitset Tricks, Gray Code, SQRT on Bits / MITM), CHT Deque, Li-Chao Tree, LIS Variants, Dynamic Range Mode, Dynamic MEX, Running Median, Ternary Search, N-D Prefix Sum |
| **Trees** | 12 | LCA (Binary Lifting & $O(1)$), Heavy-Light Decomposition (HLD), Centroid Decomposition, DSU on Tree (Small-to-Large & Euler Tour), Mo's on Trees & Subtrees, Virtual Tree, Permutation Tree |
| **Zobrist** | 4 | Zobrist Hashing, Polynomial Multiset Hashing, K-Appearance Hashing, Composite Deterministic Hashing |

---

## Included PDF Notebooks

- **[`Ultimate Version.pdf`](Ultimate%20Version.pdf)** — Complete printable C++ Team Reference Document.
- **[`matrial (2).pdf`](matrial%20(2).pdf)** — Dedicated **Math, Formulas & Rules Cheat Sheet** (20 pages) packed with high-value identities and theorems for quick lookup during contests.

### Highlights from `matrial (2).pdf`

| Section | Key Rules & Formulas Covered |
| --- | --- |
| **1. Algebra** | Geometric, Arithmetic, Power Sums ($\sum k$ to $\sum k^4$), AGP, `SumOverMod` & GCD Sum, Fibonacci Identities (Matrix, Cassini, Additive), Lagrange Interpolation & FFT Roots of Unity, Bitwise Identities & XOR Prefix, SegTree Function Composition (Linear, Möbius, Clamping) & Tropical Matrix Power |
| **2. Geometry** | 2D Polygons, Circles (Sector, Chord, Segment) & Ellipses, Triangle Area (Heron, Shoelace, 3D), Pythagorean Triples, Law of Cosines & Circle-in-Sector, Incircle/Circumcircle Radii, Law of Sines, Stewart, Euler Line, Ceva, Menelaus & Viviani, Regular Polygons, Cyclic & General Quadrilaterals (Ptolemy, Brahmagupta, Bretschneider), Pick's Theorem, Manhattan ↔ Chebyshev Distance, 3D Cross/Scalar Triple Product & Euler's Polyhedron ($V - E + F = 2$), Trig Identities & Complex 2D Rotation |
| **3. Combinatorics** | Binomial, Euler's $e$ & Multinomial Theorems, Circular Permutations, Stirling (1st & 2nd Kind) & Bell Numbers, Grid Paths & Non-Consecutive Combinations, Binomial Identities & Mod Prime $p$ Congruences, Ballot / Reflection Principle, Hockey-Stick, Vandermonde & Weighted Binomial Sums, Inclusion–Exclusion, Derangements & Partial Derangements, Stars & Bars, Burnside's Lemma, Catalan Numbers & $k$-Fold Catalan Convolution, Tree Counting (Cayley's Formula, Prüfer Codes & Matrix-Tree) |
| **4. Number Theory** | Divisors & Divisibility Rules (2–12), Euclidean GCD, Euler's Totient ($\phi$) & Fermat's Little Theorem, Extended GCD & Linear Diophantine Equations, Modular Inverse, Lucas' Theorem, Möbius Inversion & Explicit CRT, Generalized Euler, Legendre, Kummer, Wilson & Chicken McNugget Theorems, Harmonic Lemma, Zero-Sum Theorems (Erdős–Ginzburg–Ziv 1D & Kemnitz 2D), Floor Sum (Linear, Simultaneous $f,g,h$, Generalized Polynomial Power Floor Sum) |
| **5. Game Theory** | Nim, XOR Nim-Sum & Misère Play Nim, Sprague–Grundy Theorem, MEX & Composite Games, Classic Impartial Games (Subtraction, Staircase Nim, Wythoff's Game, Green Hackenbush on Trees / Colon Principle) |
| **6. Probability** | PMF from CDF, Linearity of Expectation & Tail-Sum Formula, Variance, Geometric Distribution, Coupon Collector & Bayes' Theorem, Binomial, Negative Binomial, Hypergeometric, Order Statistics of $\text{Uniform}(0,1)$ & Law of Total Expectation |

---

## Building the PDF Notebook

The script [`Build.py`](Build.py) automatically scans all algorithm directories, generates `notebook.tex`, and compiles `notebook.pdf` using `xelatex`.

### Requirements
- Python 3
- TeX distribution with `xelatex` (e.g., MiKTeX or TeX Live)

### Build Command
```bash
python Build.py
```

> **Note:** Update `BASE_DIR` in `Build.py` if you clone the repository to a different path.
