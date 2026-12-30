# Two corners cut: area 0.107474, with no centre

No mathematician has read this. It uses the words of `TILT.md`: c = 1/(2π), h the support function, α = sin(θ − φ)/sin θ, β = sin φ/sin θ.

**Theorem.** Take a parallelogram with sides 0.369406 and 0.319526 and an angle of 85°. Cut both of its 95° corners, by parallel lines. The first cut has legs 0.118893 on the long side and 0.158788 on the short side, the second 0.032635 and 0.043586. The shape holds a congruent copy of every closed curve of length 1. Its area is 0.1074735.

This is under the sister project's 0.107751, which needs 2.8 million cases. Here there are 6,750.

**What stood in the way.** In `TILT.md` a curve K is replaced by its mean with its half turn. With two cuts that fails: the first cut may stop K, and the second its half turn, and the mean may still fit. No other polygon with a second one-sided obstruction keeps that step.

**What replaces it: look at a turn x and its half turn x + 180° together.** Let h live on 360°, with no centre assumed. Put

  e(x) = h(x + sφ) + α h(x + 180°) + β h(x + sθ + 180°) and e′(x) = e(x + 180°).

The first cut stops K at x when e > t₁, and the second when e′ > t₂. At x + 180° they change places. The second cut is less deep, so t₂ ≥ t₁. So K is stopped at both exactly when one of these holds:

- W, H, V: K is too wide for the first strip (1/π), the second (w₂ = 0.3680), or the strip between the two cuts
- D: e > t₁ and e′ > t₁
- X: e > t₂
- Y: e′ > t₂

The proof is then one tree as in `TILT.md`: the mean of h over 144 places on 360°, convexity between neighbours, and branches at angles between the places. W cannot hold at the place where that width is least. Each branch also knows that the earlier ones on this list fail. In each leaf, `two.gz` has weights that show that the mean of h
is over c. Where no curve is left at all, the weights show that the conditions contradict each other.

## Checks

| Check | Result |
|---|---|
| `two.py two.gz` | Accepted in 2 s, without a solver |
| `two_second.py two.gz` | Accepted in 50 digits. Written apart from `two.py` |
| `two_faults.py` | 8 planted faults and 12 halved weights, all refused |
| Attack with the search's own fitter (`poly`), 260 starts and 250 rectangles | Least scale 1.00037. With the second cut 0.007 deeper it finds 0.9977 |

## Further

- The idea of the pair, and the first runs, came from a sub-agent (Fable). The checkers and the proof file were made afterwards, apart from its programs.
- **A deeper first cut: area 0.1072868.** `two_tree.py 72 34 20 .3680 .0011 0.025 380 6 out.gz` makes a tree of 19,930 leaves in about 70 s, and both checkers accept it. The first cut then has legs 0.120067 and 0.160357. The file is 11 MB, so it is not kept here.
- The two cuts need not be parallel: see the last section.
- **The method is not new in kind.** [Keller 2026](https://arxiv.org/abs/2609.21968) proves a cover for open arcs with support functions, weighted inequalities and a tree of about 12,700 leaves, checked in Lean (read in part). The mean over equal turns, and the pair of half turns, were not seen there.
- This is a list of cases, not a reason. Why these curves fit is still open.

## Any polygon, and area 0.107046

The pair of half turns works for any convex polygon. An obstruction is a smallest set of normals with a positive relation: a pair of parallel sides, or a triangle. A parallel pair stops K at x and at x + 180° alike. Otherwise one triangle stops K at x and one at x + 180°, so with t triangles there are t² cases. The argument needs one strip at least 1/π wide,
for the place where W cannot hold. `polygon.py` checks this for any polygon with its normals on the grid of angles, in 50 digits.

**Theorem.** The hexagon with these corners holds a congruent copy of every closed curve of length 1. Its area is 0.1070456.

  (0.159155, 0.051886) (0.000971, 0.184618) (−0.159155, 0.198627) (−0.159155, −0.118213) (−0.115917, −0.174561) (0.159155, −0.198627)

The corners are rounded here. The exact shape is the parallelogram of 85°, w₂ = 0.3680, with a cut at 50° that is 0.0020 less deep than the circle allows, and an opposite cut at 37.5°, 0.032 deep. `polygon_tree.py` prints it in the first line of its file. It has two parallel pairs and four triangles.

```bash
CAND=3 python3 polygon_tree.py 72 850 7 34 20 .3680 .0020 .032 15 big.gz     # 385 s with 7 processes, 50 MB, 72,811 leaves
python3 polygon.py big.gz
CAND=3 python3 polygon_tree.py 60 80 7 28 16 .3690 .0030 .028 12 small.gz && python3 polygon_faults.py small.gz     # 20 s, area 0.108252, 7,293 leaves
```

- The big file is not kept here because of its size. `polygon.py` accepted it on 2026-12-30.
- `polygon_faults.py` plants 11 faults and halves 10 weights in the small file. All are refused.
- The attack with the search's own fitter (`poly`, 390 starts) finds a least scale of 1.00037. With the second cut 0.008 deeper it finds 0.9934.
- There is one checker for this, not two. `two.py` and `two_second.py` do not cover cuts that are not parallel.
