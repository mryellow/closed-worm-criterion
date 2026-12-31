# One proof for any polygon with two parallel sides: areas 0.1065942 and 0.1064208

No mathematician has read this. The fact M is by a sub-agent (Fable), in `SHIFTS.md`. The rest is by a second model. Angles are in degrees. c = 1/(2π).

## The result

**The shape** is a hexagon, the points p with n(u) · p ≤ b for six directions u:

| Direction u | b |
|---|---|
| 0° | 0.3183099 |
| 180° | 0 |
| 87.5° | 0.374236 |
| 267.5° | 0 |
| 50° | 0.381147 |
| 217.5° | -0.043 |

The first two sides are parallel, and exactly 1/π apart. The two cut corners are **not** parallel.

**Theorem.** This hexagon holds a congruent copy of every closed curve of length 1. Its area is **0.1065942**.

Corners: (0.318310, 0.230458), (0.154581, 0.367843), (0, 0.374593), (0, 0.070635), (0.056079, −0.002448), (0.318310, −0.013898).

The least before it was 0.106901 (`SECOND_DIP.md`). A second hexagon, further down, brings it to **0.1064208** by the same proof.

**What is new is the method.** The earlier proofs were made for one family of shapes, and each had its own steps by hand. This one takes any convex polygon with two parallel sides that are A ≥ 1/π apart. There are no steps by hand for short dips, long dips, curves of constant width, or rectangles. They are cases like the others.

## When a curve fits

Let h be the support function of K, and w(x) = h(x) + h(x + 180°) its width. Turn K by x, with the sign g (g = − is the mirror image) and the half turn e = 0 or 1. Its reach in the direction of the side k is then H_k = h(x + 180°·e + g·u_k).

K can be moved into the polygon when some p has n_k · p ≤ b_k − H_k for all k. By Farkas and Carathéodory that is so exactly when Σ l_k H_k ≤ Σ l_k b_k for each **circuit**: a smallest set of sides with l_k > 0 and Σ l_k n_k = 0. In the plane a circuit has two parallel sides, or three sides whose directions go round the origin.

- The circuit of the two parallel sides says w(x) ≤ A.
- This hexagon has 5 others. One is its second pair of parallel sides, and four have three sides.

So if K has no copy, then at each turn x with w(x) ≤ A, for each sign and each half turn, at least one of these circuits is broken. "The kind" of a place (x, g, e) is the first one that is broken, in a fixed order. The ones before it are not broken, and these are facts too.

## The proof

Let K have length 1 and no copy. (A shorter K is made larger first.) A **dip** is a stretch of turns where w < A, with w = A at both ends. Put f = w/2 − A/2.

**1. Choose a dip.** Take any numbers c_j > 0 and shifts t_j. For a dip D let L_D be the integral of |f| over it, and

  M_D = ∫_D Σ c_j [f⁺(x + t_j) + f⁺(x − t_j)] dx.

**Some dip has M_D ≤ 2 Σ c_j · L_D.** The mean of w is 1/π ≤ A, so the mean of f is at most 0, and the integral of f⁺ is at most Σ L_D. Each shift keeps lengths and the dips do not overlap. So Σ M_D ≤ 2 Σ c_j · Σ L_D, and one term is no more than its share. ∎

Here the shifts are 87.5°, 50°, 37.5°. The fact is used in its linear form, as in `SHIFTS.md`, with 16 parts.

**2. If there is no dip.** Then w ≥ A at all turns, or w ≤ A at all turns.

- If w ≥ A, the mean gives w = A = 1/π: constant width. Every fact used for a dip of any length s is then true for K, so K is in the cases below.
- If w ≤ A at all turns, there is one more tree, N. (For A = 1/π this is constant width again.)

**3. The four ends.** Let the dip be [0, s], with s from 0° to 180°. At the ends w = A, so all four places (0, +, e) and (s, −, e) have a kind. The mirror image x → s − x changes the end and the sign. K → −K changes the half turn. Between them they carry each of the four places to each other one. So we may say that the kind at (0, +, 0) is the first of the four in the order. The other three then have no earlier kind.

**4. The cases.** The range from 0° to 180° is cut into 428 ranges of s, and each has a tree. A branch asks one place:

- in the dip, x = (j/256)·s: one case for each circuit
- outside it, x = s + (j/512)·(180° − s): one case for w(x) ≥ A, then one for each circuit.

In each leaf there are weights for the facts: w(0) = w(s) = A, w ≤ A at 15 turns of the dip, the fact M, and the facts of the case. The lemma of `TWODIPS.md` then gives |K| > 1. That is a contradiction. ∎

There are 231,476 leaves, at most 6,442 in one range.

## What is proved, and how

| Step | Kind |
|---|---|
| The circuits, the fact M, steps 1 to 3, the lemma | By hand |
| The list of circuits of the polygon | Computer: all sets of two and three sides. The second check finds them in another way |
| The leaves | Computer, **rigorous between points**: each range of s is split into cells until the exact greatest Φ at the middle, plus the most it can change in the cell, gives a length over 1 + 10⁻⁶. Plain double precision, no interval arithmetic |
| The branches and the weights | Proposed by linear programs (`strip_make.py`). Not trusted: `strip.py` decides |

## Curves of constant width, a warning for the search

With a strip of exactly 1/π, **every curve of constant width 1/π must fit at every turn.** If one is blocked at a turn, give it a very small dip there. It is then too wide for the strip at all other turns, and it has no copy.

An attack with random curves does not find this. A search with 10,000 bad curves gave hexagons of area 0.1059 that no test curve broke. The proof broke them at once: at a dip of length 0 it ended with such a curve.

## Tests

| Test | Result |
|---|---|
| `strip.py` | Accepted. 1,835,596 cells, least length 1.000001 |
| `strip_second.py`, written apart from it: other code for the circuits, the facts and the bound, at points of s | Agrees at 694,410 points, least length 1.0000017 |
| `strip_faults.py`: errors planted in the file, each must be refused | 671 planted, all refused |
| Curves walked through the trees: each finds its case, and each fact there is measured on the curve | 1,500 curves, 1,643 dips, 6,572 leaves met (at most 100 different ones in a run of 500). No fact fails by more than 2.2·10⁻¹⁶ |
| Attack: least scale at which a curve of length 1 does not fit | 1.00006 on the kept curves (the circle polygon), 1.0007 from the attack. All 37,258 kept bad curves fit |
| `strip_width.py`: curves of constant width, by linear programs | None is blocked |

The attack and the walk are numerical. They can find an error, but they prove nothing.

## A second hexagon, by the same proof: area 0.1064208

**This is the least area so far.** It has passed the same checks as the first one.

| Direction u | b |
|---|---|
| 0° | 0.3183099 |
| 180° | 0 |
| 229.026° | -0.312339 |
| 271.166° | -0.27053 |
| 27.904° | 0.545505 |
| 83.866° | 0.661555 |

Only the first two sides are parallel, exactly 1/π apart. There are 6 other circuits, each with three sides. The shifts of the fact M are 27.9°, 49.03°, 83.87° and 88.83°. The proof is in `strip2.xz`.

Corners: (0.318310, 0.564549), (0.280909, 0.635175), (0, 0.665364), (0, 0.413690), (0.161000, 0.273863), (0.318310, 0.277065).

| Test | Result |
|---|---|
| `strip.py` | Accepted. 426 ranges, 599,687 leaves (at most 5,011 in one range), 4,709,357 cells, least length 1.000001 |
| `strip_second.py` | Agrees at 1,799,033 points, least length 1.0000017 |
| `strip_faults.py` | 677 planted, all refused |
| Curves walked through the trees | 1,600 curves, 1,745 dips, 6,914 leaves met (at most 52 different ones in a run of 200). No fact fails by more than 2.8·10⁻¹⁶ |
| Attack | 1.00006 on the kept curves (the circle polygon), 1.0004 from the attack. All 37,858 kept bad curves fit |
| `strip_width.py` | None is blocked |

A search gave a hexagon of 0.106233 near this one. No kept curve and no attack broke it. But for dips near 23.6° the linear program found lengths of only 1.00002, so its proof has almost no room. It was stopped. It is not proved.

## Weak points

- No mathematician has read it.
- The arithmetic is plain double precision. The margin in a leaf is 10⁻⁶, far over the rounding, but that is not an interval proof.
- The proof is a long list of cases, not one reason. It shows that this hexagon is a cover. It does not show why, and it does not show that no smaller shape is one.
- The hexagon was found by a search. Nothing here says that it is the best hexagon.

## To run it

    python3 strip.py strip.xz          # the proof: about 44 minutes of one core, shared by all cores
    python3 strip_second.py strip.xz   # the second check
    python3 strip_faults.py strip.xz   # planted errors
    python3 strip_width.py strip.xz    # constant width; also needs scipy

The same commands take `strip2.xz`. The proof is then about 3 hours of one core.

All of them need numpy. `strip_make.py` (needs scipy) makes the trees and `strip_short.py` makes their weights short. They need no trust.

