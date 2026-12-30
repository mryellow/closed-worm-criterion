# A smaller cover again: tilted sides, area 0.107995

No mathematician has read this. It uses the words of `ARGUMENT.md` and `COVER.md`: c = 1/(2π), h the support function.

**Theorem.** Take a parallelogram with sides 0.369406 and 0.319526 and an angle of 85°. Cut one of its 95° corners, with legs 0.120067 on the long side and 0.160357 on the short side. The shape holds a congruent copy of every closed curve of length 1. Its area is 0.1079953.

| Shape, one corner cut | Area |
|---|---|
| Rectangle, cut at 45° (`ARGUMENT.md`) | 0.109855 |
| Rectangle, cut at 52.76° (`COVER.md`) | 0.108927 |
| **Parallelogram, 85° (here)** | **0.107995** |
| Pentagon of the sister project, 2.8 million cases | 0.107751 |

**Why a parallelogram.** The sides are still in parallel pairs, and there is one cut. So a curve with no copy may be replaced by its mean with its half turn, as in step 1 of `ARGUMENT.md`. A general pentagon loses this. The long diagonal of a parallelogram holds the segment with less area than a rectangle's.

**The conditions.** The strips are 1/π and w₂ = 0.3680 wide. Let their normals be at 0 and θ = 85°, and the cut's normal at φ = 50°. The cut is 0.0011 less deep than the circle allows. Put α = sin(θ − φ)/sin θ and β = sin φ/sin θ, so that the cut's normal is α times the first and β times the second.
Suppose that K, of length 1 and with a centre, has no copy. Then at each angle x and for each sign s (the mirror) one of these holds:

- W: h(x) > c
- H: h(x + sθ) > w₂/2
- T: α h(x) + β h(x + sθ) + h(x + sφ) > c(1 + α + β) + 0.0011

**The proof is one tree, for long and short curves together.** Take 72 places, 2.5° apart. If W holds at all of them, their mean is over c. Otherwise W fails at the lowest one, so T or H holds there for each sign. Then branch: at a chosen angle and sign, T, H or W holds.

- The chosen angle may lie between the places, on steps of 2.5°/16. Thin curves need this, because they fit only in a narrow range of angles.
- Such an angle is tied to its neighbours by convexity: for u < v < w, h(v) sin(w − u) ≤ h(u) sin(w − v) + h(w) sin(v − u).

In each of the 8,292 leaves, `tilt.gz` has weights for these inequalities. They show that the mean of h over the 72 places is over c. This holds for the places x, x + 2.5°, ... for each x, so the mean of h is over c. By Cauchy it is c. That is a contradiction. ∎

## Checks

| Check | Result |
|---|---|
| `tilt.py tilt.gz` | Accepted in about a second. It uses no solver. Double precision with a margin of 1e-9, not exact fractions |
| `tilt_second.py tilt.gz` | Accepted in 50 digits, with the same least mean. Written apart from `tilt.py`, with its own sine, so rounding is not a weak point |
| `tilt_faults.py` | 9 planted faults and 12 halved weights, all refused. One is a cut 0.0001 deeper |
| Attack with the search's own fitter (`poly`), 260 starts and 250 rectangles | Least scale 1.00037 |
| The same attack on a cut 0.0021 deeper, and on a strip 0.003 narrower | Finds curves at 0.9959 and 0.9958 |

## The limit of this family (floating point, not a proof)

- **Without a cut**, `PARALLELOGRAM.md` has the exact answer down to 85.67°: a rectangle decides w₂. The segment decides down to 89.128°. An earlier version of this file said that a thin rectangle takes over as soon as the sides tilt. That was wrong, and came from a grid of angles that was too coarse.
- A wider first strip does not help. At 1.01/π the area is larger by 0.0005.
- With less allowance the tree gives back curves with no copy. At 85° and 50° that is at an area of about 0.1079. So one straight cut on a parallelogram does not reach the sister project's 0.10775.
- **The best angles found** are near 86.25° and 50.625° (96 places). There `tilt_tree.py 96 46 27 .3706 .00125` gives a tree of 11,004 leaves for the area 0.107943, and `tilt.py` accepts it. The file is not kept, as the gain is only 0.00005. With w₂ = 0.3704 and 0.00118 a curve of length 0.99999 is left.
- **A general pentagon** with sides near the sister project's was tried with the same kind of tree and no centre. It closed at 0.1134 with 2,587 leaves, and did not finish in a minute at 0.1122. The number of leaves grows too fast to reach 0.108.
