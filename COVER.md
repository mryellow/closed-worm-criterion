# A smaller cover: one corner cut at 52.76°, area 0.108927

No mathematician has read this. It uses the words of `ARGUMENT.md` and `EVEN.md`: c = 1/(2π), a = 1/π, b = √(1/4 − 1/π²), h the support function.

**Theorem.** Cut one corner of a × b with legs 0.190613 on the short side and 0.144900 on the long side. The shape holds a congruent copy of every closed curve of length 1. Its area is 0.1089268.

`TILT.md` has a smaller one, 0.107995, with tilted sides. At 45° the best area is 0.109855. The best published cover found is 0.110230. The sister project has a smaller one, 0.107751, by millions of cases.

**The cut.** Its normal is at p = 90° · 17/29 = 52.7586° from the short side. As the circle is not enough at this angle (`ANGLES.md`), the cut is z = 0.00207 less deep than the circle allows. So T now reads

  T: cos p · g(x) + sin p · g(x + 90°) + g(x ± p) > t = c(1 + cos p + sin p) + z, for both signs.

Suppose that K, of length 1, has no copy. As before K may have a centre, and W, H or T holds at each angle.

## Part 1: no width of K is over b

Then W or T holds at each x. Take the 58 places x, x + 180°/58, ... A turn of 90° is 29 places and a turn of p is 17. The mean of T alone is not enough here: a deep ripple would pass. **What is new is that K is convex.** For each angle y

  h(x + y) + h(x − y) ≥ 2 cos y · h(x),

because the two unit vectors add to 2 cos y times the middle one. So a ripple cannot be both deep and narrow. If W holds at all places the mean over them is over c. Otherwise let place 0 be the lowest, so T holds there. Then branch: at a chosen place, T or W holds. In each of the
386 leaves, `cover.txt` has weights for the inequalities so far. They add to Σ vᵢh(i) ≥ r with r > 58c · max vᵢ. As h ≥ 0, the mean over the places is over c.

This holds for each x, so the mean of h is over c. By Cauchy it is c. That is a contradiction.

## Part 2: some width of K is over b

Take D, A, B, A', B' as in `EVEN.md`. The diagonal and case 1 do not depend on the cut, so A + B > 39.54°. T holds at −A, −A', B' and B. Put s = A' + B', u = A − A', v = B − B'.

- **s ≥ 52°:** the height b and T at both −A' and B'. One free angle, 8 sets of weights.
- **u or v ≥ 21°:** the height b and T at B', the width a and T at B, and T half way. One free angle, 10 sets.
- **Neither:** all four positions at once. Three free angles, 1,145 cubes. On a grid at 52.5° the least length was 1.018, so there is room. The cubes are only there to cover the angles between.

In each the lemma gives |K| > 1. ∎

## Checks

| Check | Result |
|---|---|
| `cover.py cover.txt` | Accepted in 2 s. Double precision with a margin of 1e-9, not exact fractions |
| `cover_faults.py` | 12 planted faults, all refused. One is a cut 0.0001 deeper |
| Attack with the search's own fitter, 510 starts (`slope`) | Least scale 1.00037. With z = 0 it finds a curve at 0.9959 |
| Step 1 on the same 510 curves | Holds to 1e-15. `slope` itself shows −1.4e-5, as it merges corners of the mean before it measures |

## Which curves decide

For each p, a local search looked for the curve that needs the largest z (floating point, not kept here). Near 52° it is close to a **regular decagon** with bevelled corners: 54° is 90° · 3/5, where a ripple of period 36° fits. From about 52.6° on another curve is worse, with two mirror lines, arcs and straight parts.
Where the two meet, the area is about 0.10889. So at 1/π wide and one straight cut there is little left to gain below 0.108927.
