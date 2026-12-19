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

Pre-compiled PDF versions of the reference are included directly in the repository root:

- `Ultimate Version.pdf`
- `3.pdf`
- `matrial (2).pdf`
- `دخان من غير كفتة.pdf`
- `3دخان من غير كفتة.pdf`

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
