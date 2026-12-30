# The condition is exact at 90°/Q for every even Q

No mathematician has read this. It uses the words of `ARGUMENT.md` and `ANGLES.md`: c = 1/(2π), a = 1/π, b = √(1/4 − 1/π²), so a² + b² = 1/4. The cut's normal is at p from the short side.

**Theorem.** Let p = 90°/Q with Q even. Cut one corner of a × b at the angle p, as deep as the circle allows. The shape holds a congruent copy of every closed curve of length 1. So with this p, the shape for any depth of the cut holds all of them exactly when it holds the circle.

At every other angle under 70.2° this is false (`ANGLES.md`). **So for a cut angle under 70.2°, the circle and the segment decide exactly when the angle is 90° over an even number.**

**Set-up.** Suppose that K, of length 1, has no copy. As in `ARGUMENT.md`, K may be taken convex and with a centre, and at each angle x one of these holds. Write g(x) for the half width at x, and g(x + 90°) for the half height.

- W: g(x) > c
- H: g(x + 90°) > b/2
- T: cos p · g(x) + sin p · g(x + 90°) + g(x ± p) > c(1 + cos p + sin p), for both signs

**The diagonal.** A closed curve that touches all four sides of a box is at least twice its diagonal long. So g(x)² + g(x + 90°)² ≤ 1/16 = c² + (b/2)². So if the width is exactly a, the height is at most b, and if the height is exactly b, the width is at most a. At both, only T is left.

## Part 1: no width of K is over b

Then H never holds. Put f = g − c, and take the 2Q places x, x + p, x + 2p, ... A turn of 90° is Q places. Let N be the places where f ≤ 0. T holds there. Write C = cos p and S = sin p, so for i in N

  C fᵢ + S fᵢ₊Q + fᵢ₊₁ > 0 and C fᵢ + S fᵢ₊Q + fᵢ₋₁ > 0.

**Claim, for every even Q: the sum of f over the 2Q places is positive.** Then the mean of g is over c, as this holds for each x. By Cauchy it is c. That is a contradiction.

*Proof.* If N is empty this is clear. Otherwise add up the inequalities above with weights. Let place i in N have the amount μᵢ > 0 to give. It sends a part to i + 1, by the first inequality, and the rest to i − 1, by the second. Then

  Σ f = Σ (weights × inequalities) + Σ rⱼ fⱼ, with rⱼ = 1 − C μⱼ − S μⱼ₊Q − (what j receives).

So it is enough that rⱼ ≤ 0 on N and rⱼ ≥ 0 off N. Let every place of N have μ = 1/C. Then rⱼ ≤ 0 on N. A place off N may receive 1 if its opposite j + Q is off N too, and 1 − S/C if its opposite is in N. Call this its room.

- **A place of N with a neighbour in N** sends all to that neighbour. That does no harm.
- **The others stand in chains**, two places apart: t places of N with t + 1 places off N between and around them. Each sends to its two neighbours. Fill from the left, as much as there is room for. This fails only if some stretch of the chain, t places of N with their t + 1 neighbours, has more to give than room. (If the last one does not fit, go back to where the left side was last filled without
  a rest. From there on every place is full.) So let a stretch have t places. Put m = Q/2.
  - **t < m.** The room is at least (t + 1)(1 − S/C). It is enough for t/C when (t + 1)(1 − C + S) ≤ 1. And m(1 − C + S) ≤ 1: the function 1 − cos u + sin u is convex up to 45°, 0 at 0 and 1 at 45°, and p is 45°/m.
  - **t ≥ m.** Now the stretch holds opposite pairs of its places off N, as the opposite is Q = 2m places on, **which is an even number**. There are 2(t − m + 1) such places, each with room 1. The room is enough when D = 2C(t − m + 1) + (2m − t − 1)(C − S) − t ≥ 0. At t = m this is C + S − m(1 − C + S) ≥ C + S − 1 ≥ 0, and each step in t adds C + S − 1 ≥ 0.
- **If N is every second place**, the chain closes. Then all the opposites of N are in N. Take μ = 1/(C + S), and send half each way. Each place off N receives 1/(C + S) ≤ 1, and has room 1. ∎

For odd Q the opposite of a place in a chain is of the other kind, so the step t ≥ m fails. There the ripple of `ANGLES.md` breaks the claim. With the lowest f equal to −1 the sum is over 1 − m(1 − C + S), and that is the best constant. This proof is by a sub-agent (Fable), and was checked line by line by a second model.

*An earlier check.* For Q = 4, 6 and 8, `even/Q.txt` also has a list of weights for each N, up to turns and mirrors, and `even.py` accepts them. They are not needed now.

## Part 2: some width of K is over b

- **Q = 2:** `ARGUMENT.md`, step 3, by hand.
- **Q ≥ 4:** `LONG.md`, for every cut angle up to 22.5° at once, even or odd. The reason: where a cut at a small angle stops K, a weaker form of the same condition holds at every larger angle. So one short check, in which the cut angle does not occur, serves all of them.

Each gives |K| > 1, a contradiction. ∎

## An older proof of part 2, for Q = 2 to 14

It is not needed now, and is kept as a second check.

Let D be a point of K farthest from the centre, so |D| > b/2. Measure x so that D is upright at x = 0. By the diagonal, g(0) < c. Turn K each way from there:

- Let B > 0 be the first angle where the width is exactly a, and −A the first one the other way. As D lies in the box, sin B and sin A are under a/b, so A, B < 55.65°.
- At 0 the height is over b, and at B it is at most b. Let B' be the last angle up to B where it is exactly b, and −A' the same the other way.

So T holds at −A, −A', B' and B, and also between B' and B, where the width is under a and the height at most b. There are three cases, with s₀ = 20° for Q = 2, 10° for Q = 4 to 10, and 8° for Q = 12 and 14. Each uses the lemma of `ARGUMENT.md`.

**Case 1: A + B ≤ 44.35°.** `ARGUMENT.md`, step 3, proves by hand that |K| > 1 when A + B ≤ 44.359°. A simpler form, up to atan(a/b) = 39.54°, is this. Take the weights c · sin A / sin(A + B) for the width at B, c · sin B / sin(A + B) for the width at −A, and b/2 for D.

- The weighted sum is over c² · (sin A + sin B)/sin(A + B) + b²/4. The fraction is cos((A − B)/2)/cos((A + B)/2) ≥ 1. So the sum is over 1/16.
- With equal signs the first two vectors add to (c, 0), so the total has length √(c² + b²/4) = 1/4.
- With opposite signs they add to (c · sin(A − B), 2c · sin A · sin B)/sin(A + B). With b/2 added to the height, the total is at most 1/4 long exactly when tan(A + B) ≤ 2c/b = a/b.

So |K| > 4 · (1/16)/(1/4) = 1.

**Case 2: A' + B' ≥ s₀.** Use the height b and T at both −A' and B'. One angle is free, s = A' + B' < 111.3°.

**Case 3: neither.** Then (A − A') + (B − B') > 44.35° − s₀, so one side, say B, has s = B − B' over half of that. Use the height b and T at B', the width a and T at B, and T half way. Again one angle is free, up to 55.65°.

In cases 2 and 3 the lemma gives |K| > 1 for each s, with a few fixed sets of weights:

| p | Case 2 | Case 3 | Least length |
|---|---|---|---|
| 45° | 6 sets | 12 sets | 1.0005 |
| 22.5° | 4 | 4 | 1.0003 |
| 15° | 4 | 4 | 1.0003 |
| 11.25° | 4 | 6 | 1.0003 |
| 9° | 4 | 6 | 1.0002 |
| 7.5° | 12 | 6 | 1.0001 |
| 6.43° | 11 | 8 | 1.0002 |

Each is a contradiction. ∎

**What the check does.** `even.py` tests each set on steps of 0.05° in s, and adds the most that the sum can change within a step. It uses double precision and a margin of 1e-9, not exact fractions. `even_faults.py` plants eight faults, and all are refused.

**What is not by hand.** For Q ≥ 4 the last step of `LONG.md` is a list of 22 sets of weights, checked in double precision. The rest is by hand. At 45° everything is.
