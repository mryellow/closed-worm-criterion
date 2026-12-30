# Tilted sides: when can the circle decide?

No mathematician has read this. It uses the words of `ANGLES.md` and `TILT.md`: c = 1/(2π), a = 1/π, h the support function. Only the first theorem is a proof. The rest is numerical.

**The question.** `ANGLES.md` finds every cut angle at which the circle and the segment can decide, for square sides. `TILT.md` and `TWO.md` get smaller shapes with tilted sides, by long lists of cases. Is there a tilted shape with a short exact condition too?

**The shapes.** One strip is a wide. The other has its normal at θ from the first. One corner is cut, with the normal of the cut at φ, 0 < φ < θ, as deep as the circle allows. Put A = φ, B = θ − φ and C = 180° − θ, so A + B + C = 180°. For curves near the circle the second strip has room to spare, as b > a.

## A ripple for tilted sides

**Theorem.** Put d = sin B/(sin A + sin C) = sin(B/2)/cos((A − C)/2). Let q be a whole number, and let e be the greater distance of qA/90° and qC/90° from the nearest odd number. **If 2e < 1 − d, some closed curve of length 1, as near to the circle as we like, has no copy in this shape.**

*Proof.* Let h = c(1 + εF). No copy of K fits if at each x either F(x) > 0, or

  sin B · F(x) + sin A · F(x ± θ) + sin C · F(x ± φ) > 0 for both signs.

Take the F of `ANGLES.md`, of u = qx/90° with period 2, but with this d: a little over d from 1 to 2, −1 from e to 1 − e, small and positive in between. F has period 180° in x. A turn of φ = A adds an odd number and at most e more or less to u. So does a turn of θ, as θ = 180° − C and 180° is
a whole number of periods. So where F = −1, both other values are over d, and the sum is over 0. The mean of F is near (d − (1 − 2e))/2 < 0. The rest is as in `ANGLES.md`. ∎

For θ = 90° this is the theorem there.

**The rule is not complete.** With tilted sides there are other ripples, that take more than two levels. `pairs.py` looks for the best ripple on n equally spaced places by a mixed integer program. Up to n = 15 there are 222 pairs, up to the order of A and C. In 56 of them no ripple beats the circle. The rule marks none of these 56. But of the other 166 it finds only 94.

## The pairs that are left, by numbers

Up to n = 15 and with sides from 80° to 100°, these are all. The area is for the least b that holds every rectangle of perimeter 1.

| Side θ | Cut φ | Area |
|---|---|---|
| **90°** | **45°** | **0.10986** |
| 80° | 20° | 0.1111, but a rounded curve breaks it |
| 81.82° | 16.36° | 0.1120, but a rounded curve breaks it |
| 83.08° | 13.85° | 0.1128, but a rounded curve breaks it |
| 84° | 12° | 0.1136, but a rounded curve breaks it |
| 90° | 22.5° | 0.1149 |
| the others | | over 0.117 |

"Breaks it" means that `poly` finds a curve of length 1 at scale under 1 (0.9983, 0.9993, 0.9995 and 0.9999). These sides are below 85.67°, where `PARALLELOGRAM.md` stops too, for the same reason.

**So near sides of 85° and cuts of 50°, where the small shapes are, there is a ripple at every pair tried** (up to n = 20). There the cut must be less deep than the circle allows, and the circle does not decide. That is why those proofs are lists. Of the shapes with a short exact condition of this kind, the 45° cut has the least area found.

A pair outside 80° to 100° comes close: sides of 120° and a cut of 40°, area 0.10982. But `poly` finds a curve at scale 0.9975.

## Steep cuts: no

For a cut angle over 70.2° on square sides, the cut goes past the next corner, and the shape is a trapezoid with two right angles. The circle has room to spare there, so small ripples do no harm. **But rectangles do not fit.** With b = 0.385589, `poly` gives the scale 0.945 at 70.5°, 0.963 at 75°, 0.981 at 80° and 0.998 at 86°. In each case a rectangle does it, or a curve near one. If the
shape is made larger until that curve fits, the area is 0.117 or more. So this way leads to nothing small.
