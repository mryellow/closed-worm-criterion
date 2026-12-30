# Where the cut blocks with no room, the curve is a circle arc

No mathematician has read this. One step is a proof by hand: the law below. The rest is numerical, from a linear program (`arcs.py`). It was found by Fable in one session. No second model has checked it. It uses the words of `DIPS.md`: a = 1/π, b = √(1/4 − 1/π²), c = 1/(2π), h the half width of K (its support function), f = h − c, p the angle of the cut, C = cos p, S = sin p, z the allowance of the cut, t = c(1 + C + S) + z. Angles are in degrees.

**The question.** `DIPS.md` and the notes after it follow one dip of the width. They get z from tables of weights. Is there one more observation that gives z by calculation?

**The answer in short.** There is one for the curve with one long dip. It does not give z yet. Where T holds with no room to spare over a stretch of turns, the radius of curvature of K is fixed by the cut. The worst curves that the linear program finds are made of circle arcs of radius t/C and t/S, corners, and a few short straight sides. So the curve that decides is in a family with a few numbers. The numbers are not found in closed form yet.

## Why it must be an observation about the worst curve

For a list of facts at fixed turns, the lemma of `ARGUMENT.md` loses nothing. A curve with a centre is a sum of segments, and every fact is linear in the lengths of the segments. So the best weights give the length of the shortest curve with those facts. That is the duality of linear programs. The tests of `TDIPS.md` agree: the least gap between a row and the shortest curve is 0.0002.

So a new linear fact that is true of every curve is in the lemma already. The tables lose in two other places:

- They ask the facts at some turns only. A curve can pass at a turn where nothing is asked. In `SHIFTS.md` that turn was outside the dip, in a second dip (`SECOND_DIP.md`).
- They do not know which reason blocks at which turn.

An observation about the curve that decides can help with both.

## The law (by hand)

Let ρ = h″ + h. This is the radius of curvature of K at the point where the normal is x. It is a measure, and it is never negative. On a circle arc it is the radius. On a corner it is 0 for a stretch of normals. A straight side is a point mass, as large as the side is long.

**The law.** Let K have a centre. Let T with the sign g hold with equality at every turn x of an open stretch J: C f(x) + S f(x + 90) + f(x + gp) = z. Then on J

  **C ρ(x) + S ρ(x + 90) + ρ(x + gp) = t.**

*Proof.* On J, C h(x) + S h(x + 90) + h(x + gp) = t. Apply d²/dx² + 1 to both sides. The left side becomes the sum of the three ρ. The right side is a constant, and it stays t. ∎

**What follows on J,** as no ρ is negative:

1. ρ(x) ≤ t/C, ρ(x + 90) ≤ t/S and ρ(x + gp) ≤ t.
2. K has no straight side with its normal in J, in J + 90 or in J + gp. A side can be at an end of one of these stretches.
3. Where two of the three places are in corners, the third is on a circle arc. Its radius is t/C, t/S or t.

**In a picture.** T with equality says that K touches three lines at the same time: the cut, and the two sides opposite it. As K turns through J it stays in touch with all three. If two of the lines touch K at corners, each of those lines turns about a fixed point of K. An old fact: when two sides of a rigid triangle slide through two fixed points, the third side stays tangent to a fixed circle. That circle is the arc.

In symbols: for every x of J let the normals x + 90 and x + gp fall in the corners P₂ and P₃ of K. Then h(x + 90) = P₂ · e(x + 90) and h(x + gp) = P₃ · e(x + gp), so h(x) = t/C − (S/C) P₂ · e(x + 90) − (1/C) P₃ · e(x + gp). The last two terms are Q · e(x) for a fixed point Q, because e(x + 90) and e(x + gp) are e(x) turned by a fixed angle. So h(x) = t/C + Q · e(x), which is a circle of radius t/C about Q.

**The same step for every reason.** Each reason in `TDIPS.md`, `TWODIPS.md` and `SHIFTS.md` is a sum Σ aᵢ h(x + sᵢ) ≥ τ with fixed aᵢ and sᵢ. If it holds with equality on a stretch, then Σ aᵢ ρ(x + sᵢ) = τ there. For a trio that is α ρ(x) + β ρ(x + gθ) + ρ(x + gφ + 180) = t1, so the arcs have radius t1/α, t1/β or t1. For H and V it is ρ(y) + ρ(y + 180) = w2 or a3: K has constant width on that stretch. This is by hand. It is not tested by numbers here.

## The test (numerical)

`arcs.py` takes the shape of `DIPS.md`: a × b with one corner cut at p. K has a centre and is a sum of 720 segments, 0.25° apart. For a dip of a given length the program finds the greatest z for which some K of length 1 has

- T with both signs at every turn of the dip,
- f ≥ 0 at every turn off the dip,
- no width over b.

The program asks f ≥ 0 at every turn off the dip. So the curve has no second dip where it could fit, which was the trap of `SECOND_DIP.md`.

The turns are 0.25° apart. The dip length with the greatest z is found in steps of 0.5°. Then T and f of that curve are taken at 36,000 turns, 0.005° apart. "z of the curve" is the least T where f < 0. For every smaller z the curve has no copy, to the accuracy of the numbers.

| p | Best dip | z of the curve | z_low in `DIPS.md` | Proved in `DIPS.md` | Arc across the dip: radius, normals | Second arc: radius, normals |
|---|---|---|---|---|---|---|
| 53° | 58.5° | 0.00205 | | | 0.6384 = t/C, −10.5° to 10.5° | 0.4811 = t/S, 68.5° to 75.5° |
| 54° | 59.5° | 0.00315 | 0.0030 | 0.0066 | 0.6546 = t/C, −10.25° to 10.25° | 0.4756 = t/S, 69.25° to 75.25° |
| 55° | 60.5° | 0.00430 | 0.0040 | 0.0070 | 0.6717 = t/C, −9.75° to 9.75° | 0.4703 = t/S, 70.5° to 75.25° |
| 56° | 61.5° | 0.00555 | 0.0052 | 0.0069 | 0.6900 = t/C, −9.5° to 9.5° | 0.4654 = t/S, 72.25° to 75.25° |
| 57° | 62° | 0.00693 | 0.0065 | 0.0084 | 0.7095 = t/C, −9° to 9° | 0.4608 = t/S, 72.75° to 75.25° |
| 58° | 63° | 0.00836 | 0.0079 | | 0.7304 = t/C, −8.5° to 8.5° | 0.4564 = t/S, 74.75° to 75.5° |
| 59° | 63.5° | 0.00988 | | | 0.7527 = t/C, −8.25° to 8.25° | none |
| 60° | 64.5° | 0.01143 | 0.0110 | | 0.7766 = t/C, −7° to 7° | none |

Normals are from the middle of the dip. The second arc has a mirror image on the other side. In each row t is for the z that the program found on its grid. The radii are those of the output, and they agree with t/C and t/S in every place shown.

**What the curves show.**

- **Every arc has radius t/C or t/S, to four places.** From 53° to 60° the program's curves have no arc of any other radius.
- **The arc across the dip has radius t/C.** It is 14° to 21° wide. The radius is 0.64 to 0.78, and the circle of length 1 has radius 0.159. So K is nearly flat there, which is how it gets narrow.
- **From 53° to 58° there is a second arc, of radius t/S,** with its normal near 72° from the middle of the dip. It gets shorter as p grows: 7° at 53°, 3° at 56°, 0.75° at 58°. At 59° it is gone, and straight sides are left in its place.
- **T has no room on some stretches of the dip, not on all of it.** At 56° the dip is 61.5° long. T with + has no room from −18° to −14.5° and from −9.75° to 0°, measured from the middle of the dip. T with − has the mirror image. Elsewhere in the dip the lesser of the two T has room, up to 0.002.
- **From 53° to 59° each straight side is at an end of such a stretch,** turned by 0, by 90° or by p, to one step of the grid. A stretch can be a single turn here. This agrees with point 2 of the law. At 60° the two sides with normals ±77.25° are not at an end: T has room at the turns that belong to them. Point 2 forbids a side inside a stretch. It does not put every side at an end.
- **T with the inner sign has no room at the first turn of the dip,** at 59° and 60°, where this was looked at. These are the ends that carry most of the weight in the tables of `DIPS.md`.
- **From 55° on there is a short straight side in the middle of the dip.** There T with + gives way to T with −. At 53° and 54° both hold with no room over the middle, and there is no such side.
- **At 52° the curve is of another kind.** It has arcs of radius t/C, t/S and t, and an arc of the circle itself (radius c). T has no room on most of the dip. `DIPS.md` says that the worst curve has one dip from about 53° on, so 52° is outside the range of this note.

**The z of these curves is a little over the z_low of `DIPS.md`.** Both are lower estimates of the least z that a proof can have. At 56° the curve here needs 0.00555, where `DIPS.md` lists 0.0052 and proves 0.0069. On a grid of 0.5° the z of each curve is 0.0001 to 0.0002 less, so a finer grid may give a little more. The z on the grid itself falls as the grid gets finer: at 56° it is 0.00580 at 0.5° and 0.00574 at 0.25°. So the true value for one dip at 56° is probably between 0.00555 and 0.00574.

## The family that a closed form would be made of

Take p from 55° to 57°. By the mirror image the curve has three angles e₁ > e₂ > e₃ > 0 and four lengths:

| Piece | Normal, from the middle of the dip | Size |
|---|---|---|
| Arc of radius t/C | from −e₃ to e₃ | 2e₃ wide |
| Side | 0 | m₀ |
| Sides | ±e₃ | m₃ |
| Arcs of radius t/S | from 90 − e₁ to 90 − e₂, and the mirror image | e₁ − e₂ wide |
| Sides | ±(90 − e₂) | m₂ |
| Sides | ±(90 − e₁) | m₁ |

T with + has no room from −e₁ to −e₂ and from −e₃ to 0. K has a centre, so every choice of these seven numbers is a closed curve. Its length is 1 when, with the angles in radians,

  2e₃ · t/C + 2(e₁ − e₂) · t/S + m₀ + 2(m₁ + m₂ + m₃) = 1/2.

Then h is a sum of sines and cosines on each stretch. So z(p) is the greatest z for which some curve of this family has W or T at every turn. That is a problem in seven numbers, and no longer one in all curves. **It is not solved here.** At 56° the program gives about e₁ = 18°, e₂ = 14.5°, e₃ = 9.7°, m₀ = 0.008, m₁ = 0.054, m₂ = 0.021 and m₃ = 0.029. With these the left side of the line above is 0.5002.

**One number moves little.** e₂ is 14.5° at 54°, 55°, 56° and 57°. It is about 15° at 53° and 14.25° at 58°. The reason is not known. asin(1/4) is 14.48°, and that may be chance.

A grid cannot tell a short side from a short arc of small radius. Two masses on neighbouring normals may be one side between them. So the count of sides is a reading of the output and not a result.

## What this gives, and what it does not

**It gives now:**

- The form of the worst curve with one dip, from 53° to 60°.
- A test for any curve that is said to decide: where T has no room over a stretch, its arcs must have these radii and its sides must be at the ends.
- Point 1 of the law as a fact for proofs: on such a stretch K is nowhere flatter than radius t/C.

**It may give (guesses):**

- **z(p) by calculus,** from the family above. That would be the third curve of Open 1 in the README, for cuts from about 55° to 57°, and a second family beyond 58°.
- **Weights as a density.** The weights that prove z must be spread over the stretches with no room, as `DIPS.md` says. The law has a twin for them: for the best weights and the shortest curve, the function Φ of the lemma is equal to its greatest value at every direction where K has an arc. So Φ″ + Φ is constant there, and the total weight on h(n) is the same for every normal n of an arc. That is a condition on a density, in place of weights at a few turns. It is not worked out.

**It does not give:**

- A proof of any cover. No area here is new.
- Anything for short dips. They decide below about 53°, and there the curve is of another kind.
- Anything, so far, for two cuts. The worst curves known there are polygons: the thin rectangle of `PARALLELOGRAM.md` and the fat rectangle of `TWODIPS.md`. A polygon has ρ = 0 but for point masses. So by the law no reason holds with equality over a stretch, and the law says no more about it. Those curves came from a search over polygons, so a curve with arcs may have been missed.
- The one best curve. A linear program gives one best curve of perhaps many. The law holds in each of them. Which pieces are arcs, and how wide they are, may differ.

## Tests

| Test | Result |
|---|---|
| `arcs.py <p> .25 <lo> <hi>` for p = 53° to 60°, with dips from lo to hi | The table above. All 20 arcs have radius t/C or t/S, in each of the four places that the program prints |
| The same at 52° | Arcs of four radii: t/C, t/S, t and c. The z of the curve is 0.00127 |
| T and f of each curve at 36,000 turns | "z of the curve" in the table. No width is over b: the greatest h is 0.1826, and b/2 is 0.1928 |
| The law on the grid, at the middle of each three turns with no room | Off by about 10⁻⁹ of t or less. On the grid the law is algebra, so this tests the program and not the law |
| Each straight side against the ends of the stretches with no room | Within one step of the grid from 53° to 59°. At 60° the sides at ±77.25° are not at an end |
| The length from the seven numbers at 56° | 0.5002, against 1/2 |
| The same program on a grid of 0.5° | The same pieces, but for the second arc at 58°, which is too short for that grid. The z of each curve is 0.0001 to 0.0002 less |

One run of `arcs.py` on the grid of 0.25° takes about three minutes. The law itself has no test apart from its proof, which is two lines.

## Not done

- The seven numbers in closed form, or by a small program that does not use a grid.
- A check by a second model, and separate code.
- The weights for these curves, to see the density.
- The same program for tilted sides and for two cuts.
- Exact fractions. The curve is a polygon with 1,440 sides at most, so its z could be found exactly.
