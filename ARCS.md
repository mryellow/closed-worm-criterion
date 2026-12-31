# Where the cut blocks with no room, the curve is a circle arc

No mathematician has read this. Two parts are by hand: the law below, and the equations for the seven numbers. The rest is numerical: a linear program (`arcs.py`), and a program with no grid that solves the equations and checks the result (`seven.py`). It was found by Fable in one session. No second model has checked it. It uses the words of `DIPS.md`: a = 1/π, b = √(1/4 − 1/π²), c = 1/(2π), h the half width of K (its support function), f = h − c, p the angle of the cut, C = cos p, S = sin p, z the allowance of the cut, t = c(1 + C + S) + z. Angles are in degrees.

**The question.** `DIPS.md` and the notes after it follow one dip of the width. They get z from tables of weights. Is there one more observation that gives z by calculation?

**The answer in short.** Yes, for the curve with one long dip. Where T holds with no room to spare over a stretch of turns, the radius of curvature of K is fixed by the cut. The worst curves that the linear program finds are made of circle arcs of radius t/C and t/S, corners, and a few short straight sides. So the curve that decides is in a family with seven numbers. **For cuts from 54.81° to 59.15° the seven numbers are solved:** z(p) is the greatest value of a function of one unknown, and z(56°) = 0.00569320. That is the z that one curve with one dip forces. It is a lower limit for covers of this kind, and it is not a new cover.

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
- **From 55° on the grid shows a short straight side in the middle of the dip.** There T with + gives way to T with −. At 53° and 54° both hold with no room over the middle, and there is no such side. The grid is early here: by the solved numbers below the side begins at 56.33°.
- **At 52° the curve is of another kind.** It has arcs of radius t/C, t/S and t, and an arc of the circle itself (radius c). T has no room on most of the dip. `DIPS.md` says that the worst curve has one dip from about 53° on, so 52° is outside the range of this note.

**The z of these curves is a little over the z_low of `DIPS.md`.** Both are lower estimates of the least z that a proof can have. At 56° the curve here needs 0.00555, where `DIPS.md` lists 0.0052 and proves 0.0069. On a grid of 0.5° the z of each curve is 0.0001 to 0.0002 less, so a finer grid may give a little more. The z on the grid itself falls as the grid gets finer: at 56° it is 0.00580 at 0.5° and 0.00574 at 0.25°. So the true value for one dip at 56° is probably between 0.00555 and 0.00574.

## The seven numbers, solved

**The result.** For cuts from 54.81° to 59.15° the worst curve with one dip is in closed form but for two numbers: t, and the half length σ of the dip. One equation, the length, ties the two. So z(p) is the greatest value of a function of one unknown. `seven.py` finds it with no grid and no linear program, in plain Python.

| p | Form | z(p) | Dip 2σ | e₁ | e₂ | e₃ | m₀ | m₁ | m₂ | m₃ | Area with z(p) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 54.8085° | K | 0.00419067 | 60.6186° | 20.1296° | 14.5074° | 10.1751° | 0 | 0.041975 | 0.017826 | 0.025278 | 0.109079 |
| 55° | K | 0.00442401 | 60.7729° | 19.9462° | 14.5240° | 10.1137° | 0 | 0.042967 | 0.018109 | 0.025862 | 0.109102 |
| 55.5° | K | 0.00504812 | 61.1654° | 19.4627° | 14.5641° | 9.9522° | 0 | 0.045537 | 0.018837 | 0.027408 | 0.109167 |
| **56°** | K | **0.00569320** | 61.5432° | 18.9725° | 14.5999° | 9.7891° | 0 | 0.048085 | 0.019548 | 0.028981 | 0.109238 |
| 56.3276° | K, B | 0.00612698 | 61.7832° | 18.6475° | 14.6208° | 9.6814° | 0 | 0.049746 | 0.020004 | 0.030026 | 0.109288 |
| 56.5° | B | 0.00635906 | 61.9565° | 18.3397° | 14.6021° | 9.6056° | 0.001076 | 0.051271 | 0.020200 | 0.030519 | 0.109316 |
| 57° | B | 0.00704816 | 62.4252° | 17.4930° | 14.5541° | 9.3922° | 0.003836 | 0.055421 | 0.020766 | 0.031977 | 0.109399 |
| 57.5° | B | 0.00775936 | 62.8510° | 16.7051° | 14.5140° | 9.1872° | 0.006109 | 0.059219 | 0.021327 | 0.033476 | 0.109490 |
| 58° | B | 0.00849063 | 63.2414° | 15.9671° | 14.4808° | 8.9894° | 0.007944 | 0.062721 | 0.021883 | 0.035020 | 0.109586 |
| 58.5° | B | 0.00924013 | 63.6021° | 15.2721° | 14.4534° | 8.7980° | 0.009380 | 0.065971 | 0.022434 | 0.036608 | 0.109687 |
| 59° | B | 0.01000619 | 63.9375° | 14.6148° | 14.4312° | 8.6121° | 0.010444 | 0.069000 | 0.022979 | 0.038244 | 0.109794 |
| 59.1491° | B | 0.01023761 | 64.0332° | 14.4255° | 14.4255° | 8.5577° | 0.010693 | 0.069865 | 0.023141 | 0.038742 | 0.109827 |

**What z(p) means.** The curve of the row has length 1, and it has no copy in a × b with the corner cut at p when the allowance is under z(p). So no such shape with a smaller allowance is a cover. "Area with z(p)" is the area of the shape with exactly z(p). `DIPS.md` proves 0.109528 at 56°. **So at 56° the least area of a cover of this kind is between 0.109238 and 0.109528.**

It is not known that z(p) is enough. A curve with more than one dip may need more. `DIPS.md` guesses that from about 56.5° to 59° the one-dip value is the true one.

### The pieces

![The worst curve with one dip for a cut at 56°: its arcs, sides and corners, and the curve in the shape at the turns where three lines hold it at once](figures/arcs.svg)

*The curve of the row for 56°, and the shape with z(56°). On the left of the three, its pieces. In the middle and on the right, the curve at the middle turn of a stretch with no room, and in grey at the first and the last turn of the stretch. `figures.py` draws it and checks it.*

By the mirror image the curve has three angles e₁ > e₂ > e₃ > 0 and four lengths. R₁ = t/C and R₂ = t/S.

| Piece | Normal, from the middle of the dip | Size |
|---|---|---|
| Arc of radius R₁ | from −e₃ to e₃ | 2e₃ wide |
| Side | 0 | m₀ |
| Sides | ±e₃ | m₃ |
| Arcs of radius R₂ | from 90° − e₁ to 90° − e₂, and the mirror image | e₁ − e₂ wide |
| Sides | ±(90° − e₂) | m₂ |
| Sides | ±(90° − e₁) | m₁ |

T with + has no room from −e₁ to −e₂, from −e₃ to 0, and at the first turn −σ of the dip. The weights are there. K has a centre, so every choice of the seven numbers is a closed curve. Its length is 1 when, with the angles in radians,

  2e₃ R₁ + 2(e₁ − e₂) R₂ + m₀ + 2(m₁ + m₂ + m₃) = 1/2.

### The weights: the twin of the law

Write μ for the measure ρ on the normals of a half turn. Then h(v) = ½ ∫ |sin(v − n)| dμ(n), and μ has the mass 1/2 when the length is 1.

Fix the dip [−σ, σ]. Take a measure λ ≥ 0 on the turns of the dip for T with +, its mirror image for T with −, a weight ν₀ ≥ 0 at each end of the dip for f ≥ 0 there, and a number M. Put κ(y) = C |sin y| + S |cos y| + |sin(y + p)| and

  Ψ(n) = ∫ [κ(x − n) + κ(x + n)] dλ(x) + ν₀ (|sin(σ + n)| + |sin(σ − n)|).

**Lemma.** Let λ have the mass 1/2 and let Ψ(n) ≤ 2M for every n. Then every K with a centre and of length 1, with f ≥ 0 at the two ends of the dip and T ≥ z with both signs at the turns of the dip, has

  z ≤ M/2 − c(1 + C + S) − 2cν₀.

*Proof.* T with + at x is ½ ∫ κ(x − n) dμ(n) − t + z, and T with − at −x is ½ ∫ κ(x + n) dμ(n) − t + z. Add the facts with their weights: 0 ≤ ½ ∫ Ψ dμ − t − 2cν₀ ≤ M/2 − t − 2cν₀. ∎

This is the lemma of `ARGUMENT.md` with a density in place of weights at a few turns.

**The twin.** Ψ″ + Ψ = 2[C λ(n) + S λ(n + 90°) + λ(n − p)], plus the same at −n, away from ±σ. For the best weights Ψ = 2M wherever K has length. So over an arc of K the sum of the three densities is M. That gives **λ = M/C from −e₃ to 0 and λ = M/S from −e₁ to −e₂.** One point weight λ₀ is left, at the first turn −σ of the dip. The weights of the grid program have this shape: at 56° on the grid of 0.25° they are constant on the two stretches, in the ratio tan p, with one large weight at the first turn of the dip.

### The equations (by hand)

1. **T = z on the two stretches.** On each stretch T − z is a cos x + b sin x, so each gives two equations. Two differences of the four are t(sin e₂ − sin e₃) = C m₃ cos e₃ + S m₂ cos e₂ and t(cos e₃ − cos e₂) = C m₃ sin e₃ + S m₂ sin e₂. Together they say (t + iCm₃) e^{ie₃} = (t − iSm₂) e^{ie₂}. So

   **C m₃ = S m₂ = k and e₂ − e₃ = 2 atan(k/t).**

2. **The corner.** For normals v from e₃ to 90° − e₁, K has a corner P₃, and h(v) = A sin v + V cos v. So P₃ = (V, A), with the first axis along the normal 0. Here A = R₁ sin e₃ + m₀/2 + m₃ cos e₃ and V = R₂(sin e₁ − sin e₂) + m₁ cos e₁ + m₂ cos e₂. With these, the other two equations of step 1 are

   **(R₂ + i m₁) e^{ie₁} = 2(A + V cot p) + 2iV.**

   From this and step 1 follow V = R₂ sin e₂ − m₂ cos e₂ and **m₀ = 2(A − V tan p).**

3. **The first turn of the dip.** There f = 0 and T with + is z. The normals −σ, 90° − σ and p − σ all fall in corners of K, so both facts are linear in A and V:

   **A sin σ + V cos σ = c and S A cos σ + V cos(p − σ) = t/2.**

4. **The weights on the second arc.** Ψ − 2M is a cos n + b sin n there. The part with cos n gives

   **sin e₂ = tan p · sin e₃.**

   With δ = (e₂ − e₃)/2 and ē = (e₂ + e₃)/2, steps 1 and 4 are tan δ = tan ē · tan(p − 45°) and t sin ē = S V cos δ.

5. **So t and σ give all seven numbers.** Step 3 gives A and V. Step 4 gives ē and δ, so e₂, e₃, k, m₂ and m₃. Step 2 gives m₀, m₁ and e₁. The length then gives t for each σ.

6. **The other weights.** Ψ = 2M at the middle of the first arc, the part with sin n on the second arc, and the mass of λ give three linear equations for M, λ₀ and ν₀:

   - 2S cos σ · λ₀ + sin σ · ν₀ = M (1 − 2 sin e₁)
   - 2 cos(p − σ) · λ₀ + cos σ · ν₀ = M [2 sin(p − e₁)/S − cos e₂ − tan p (1 − cos e₃)]
   - λ₀ + M [e₃/C + (e₁ − e₂)/S] = 1/2

   For every σ the z of the lemma is then the z of the curve, to 10⁻¹⁶. So for its own dip the curve is the best, as long as all numbers and weights are 0 or over and Ψ ≤ 2M.

7. **The best dip.** Along the curves of step 5, dz/dσ = −2[ν₀ f′(x₀) + λ₀ T′(x₀)] at the dip end x₀ = −σ, with f′(x₀) = V sin σ − A cos σ and T′(x₀) = 2[S A sin σ − V sin(p − σ)]. The weights give the slope, as they do in any linear program. There are two cases:

   - **Form B, from 56.3276° to 59.1491°.** The slope is 0, and m₀ ≥ 0.
   - **Form K, from 54.8085° to 56.3276°.** At slope 0 the side m₀ would be under 0. The best curve has **m₀ = 0**, and z has a corner there as the dip changes. Then P₃ = (c / cos(p − σ)) · (C, S): the corner is on the line from the centre in the direction p, and **t = 2c [C + S² cos σ / cos(p − σ)].** One equation, the length, is left for σ. With no side in the middle, T with + has no room from 0 to e₃ either: the first arc rolls on the side for 2e₃ of turns. There is one more short stretch with no room, from e₂ to 90° − e₁ − p. It is there because C m₃ = S m₂. The weights are 0 on both.

**The ends of the range.** At 54.8085° the weight ν₀ falls to 0, and below that another form takes over. At 59.1491° e₁ = e₂: the second arc is gone, and above that the form is another again. Neither is worked out.

**Not one formula.** The length has the angles e₁, e₂ and e₃ themselves in it, and not only their sines. So z(p) is the root of one equation (form K) or of two (form B), and not a formula in p.

### What the grid had wrong

- **A gap at the ends of the dip.** `arcs.py` asked T at the end turns of the dip, and f ≥ 0 only from the next turn on. In that gap of one step nothing was asked. The program then acts as if the dip were about 0.3° longer. That is why "z on the grid" was too great and "z of the curve" too small. With f ≥ 0 asked at the end turns too (`arcs.py ... ends`) the two are equal, and they agree with the closed forms.
- **The side in the middle of the dip** was read as present from 55° on. It begins at 56.3276°.
- **The seven numbers at 56°** in the first version of this note (e₁ = 18°, m₀ = 0.008) were those of a dip of about 61.85°, and not of the best dip.

The radii, the law and the list of pieces were right.

### How far each part goes

| Claim | Kind |
|---|---|
| The curve of each row has length 1 and no copy for z under z(p) | `seven.py` builds μ and takes h, f and T from integrals, not from the closed forms, at 20,000 turns. Double precision. So z(p) is a lower limit for covers of this kind |
| The lemma, the twin, steps 1 to 7 | By hand, by Fable. Not checked by a second model |
| The curve is the best for its own dip | The lemma, with Ψ ≤ 2M at 20,000 normals. Numerical |
| Its dip is the best dip | Form B: slope 0, and the scan of `arcs.py` from 40° to 84° has one peak. Form K: the slope has the right sign on the side of longer dips. On the side of shorter dips the grid program gives less (table below). Numerical, at 55°, 56° and 57° only |
| No curve with more dips needs more | Proved at 56.7°, 57°, 57.5°, 58° and 58.5° (`ONEDIP.md`). Not known at other angles |

## What this gives, and what it does not

**It gives now:**

- The form of the worst curve with one dip, from 53° to 60°, and its numbers from 54.81° to 59.15°.
- **z(p) by calculus** in that range: the third curve of Open 1 in the README, as far as one dip goes.
- **A lower limit for covers.** No a × b with one corner cut at p is a cover with an allowance under z(p). At 56° the least area is between 0.109238 and 0.109528.
- **Weights as a density, in closed form,** for dips of this form: constant on the two stretches, with one point weight at the first turn of the dip. For those dips this takes the place of a row of table D of `DIPS.md`, and it has no room to spare. The range of dips is narrow: at 56° from 61.54° to 62.19°.
- A test for any curve that is said to decide: where T has no room over a stretch, its arcs must have these radii, and no side may be inside the stretch.
- Point 1 of the law as a fact for proofs: on such a stretch K is nowhere flatter than radius t/C.

**It may give (guesses):**

- The same for the forms below 54.81° and above 59.15°. The method is the same: the law gives the radii, the twin gives the densities, and the rest is a few equations.
- A better step 1b in `DIPS.md`. Its tables ask T at five turns of the dip. The weights here say where the facts are needed: on two stretches and at the first turn.

**It does not give:**

- A proof of any cover. No area here is new.
- Anything for short dips. They decide below about 53°, and there the curve is of another kind.
- That one dip is the worst. A curve with more dips may need more than z(p).
- Anything, so far, for two cuts. The worst curves known there are polygons: the thin rectangle of `PARALLELOGRAM.md` and the fat rectangle of `TWODIPS.md`. A polygon has ρ = 0 but for point masses. So by the law no reason holds with equality over a stretch, and the law says no more about it. Those curves came from a search over polygons, so a curve with arcs may have been missed.

## Tests

| Test | Result |
|---|---|
| `arcs.py <p> .25 <lo> <hi>` for p = 53° to 60°, with dips from lo to hi | The table above. All 20 arcs have radius t/C or t/S, in each of the four places that the program prints |
| The same at 52° | Arcs of four radii: t/C, t/S, t and c. The z of the curve is 0.00127 |
| T and f of each curve at 36,000 turns | "z of the curve" in the table. No width is over b: the greatest h is 0.1826, and b/2 is 0.1928 |
| The law on the grid, at the middle of each three turns with no room | Off by about 10⁻⁹ of t or less. On the grid the law is algebra, so this tests the program and not the law |
| Each straight side against the ends of the stretches with no room | Within one step of the grid from 53° to 59°. At 60° the sides at ±77.25° are not at an end |
| The same program on a grid of 0.5° | The same pieces, but for the second arc at 58°, which is too short for that grid. The z of each curve is 0.0001 to 0.0002 less |

| `seven.py`: the curve and the weights at 12 cut angles from 54.8085° to 59.1491°, built as measures, with h, f, T and Ψ from integrals | All 11 conditions hold, the worst by 3·10⁻¹⁵: length 1; weights add to 1; T ≥ z in the dip; f ≤ 0 in the dip; f ≥ 0 off it; no width over b; Ψ ≤ 2M; T = z where the weights are; Ψ = 2M where K has length; the two z agree; no number or weight under 0 |
| The 15 formulas of steps 1 to 4 and of form K, each one against the numbers of `seven.py` (not kept) | Hold to 3·10⁻¹⁶ at 55°, 56°, 57° and 58.5° |
| dz/dσ from the weights against a difference of z (not kept) | Agree to seven places at three points |
| The 12 equations before they were made short, solved by a library (scipy, not kept) | The same z, numbers and weights |
| `figures.py`: the curve of 56° as a polygon with about 2,850 corners, turned in the shape with z(56°) in steps of 0.02° | It is 1 long. The room is 0 to 6·10⁻⁹ from −e₃ to e₃, from e₂ to e₁, from −(90° − e₁ − p) to −e₂ and at the first turn of the dip. It is under 0 at every other turn |
| The weights of the grid program at 56°, grid 0.25° (not kept) | Constant on the two stretches, 1.4331 and 0.9667, in the ratio tan p. One weight of 0.19 at the first turn of the dip |

One run of `arcs.py` on the grid of 0.25° takes about three minutes, or one minute for one dip. `seven.py` takes 20 seconds. The law itself has no test apart from its proof, which is two lines.

**The grid program against the closed forms, at the same dip.** `arcs.py <p> .25 <dip> <dip> ends` against `seven.py <p> dip <dip>`. The closed forms hold for a range of dips at each p: from m₀ = 0 up to ν₀ = 0 or e₁ = e₂.

| p | Dip | Range of the form | z, grid program | z, closed forms |
|---|---|---|---|---|
| 56° | 62° | 61.54° to 62.19° | 0.005659 | 0.00565923 |
| 57° | 62.5° | 62.26° to 63.18° | 0.007047 | 0.00704735 |
| 57° | 63° | | 0.006997 | 0.00699733 |
| 58° | 63° | 62.93° to 63.86° | 0.008479 | 0.00848005 |
| 58° | 63.5° | | 0.008477 | 0.00847780 |
| 59° | 64° | 63.56° to 64.01° | 0.010005 | 0.01000529 |

The grid is a little under the closed forms each time, by at most 10⁻⁶. With the grid its curve can only be a polygon.

**Dips shorter than the form allows.** There the closed forms would need m₀ < 0, and the grid program finds much less:

| p | Dip | z, grid program | z at the dip with m₀ = 0 |
|---|---|---|---|
| 55° | 60.5° | 0.004275 | 0.00442401 at 60.77° |
| 56° | 61° | 0.005291 | 0.00569320 at 61.54° |
| 56° | 61.5° | 0.005661 | |
| 57° | 62° | 0.006811 | 0.00704429 at 62.26° |

So z falls fast on the side of shorter dips. This is the corner of z in form K. At 57° the best dip, 62.43°, is inside the range, and that is form B.

## Not done

- A check by a second model, and separate code for the equations.
- The forms below 54.81° and above 59.15°.
- A proof that no curve with more dips needs more than z(p). `ONEDIP.md` has it at five angles from 56.7° to 58.5°.
- A proof, and not a scan, that the dip of the table is the best dip.
- The same for tilted sides and for two cuts.
- Exact arithmetic. `seven.py` is in double precision.
