# The condition is exact at 45°, 22.5°, 15° and 11.25°

No mathematician has read this. It uses the words of `ARGUMENT.md` and `ANGLES.md`: c = 1/(2π), a = 1/π, b = √(1/4 − 1/π²), so a² + b² = 1/4. The cut's normal is at p from the short side.

**Theorem.** Let p = 90°/Q with Q = 2, 4, 6 or 8. Cut one corner of a × b at the angle p, as deep as the circle allows. The shape holds a congruent copy of every closed curve of length 1. So with this p, the shape for any depth of the cut holds all of them exactly when it holds the circle.

At every other angle under 70.2° this is false, except perhaps at 90°/10, 90°/12 and so on (`ANGLES.md`).

**Set-up.** Suppose that K, of length 1, has no copy. As in `ARGUMENT.md`, K may be taken convex and with a centre, and at each angle x one of these holds. Write g(x) for the half width at x, and g(x + 90°) for the half height.

- W: g(x) > c
- H: g(x + 90°) > b/2
- T: cos p · g(x) + sin p · g(x + 90°) + g(x ± p) > c(1 + cos p + sin p), for both signs

**The diagonal.** A closed curve that touches all four sides of a box is at least twice its diagonal long. So g(x)² + g(x + 90°)² ≤ 1/16 = c² + (b/2)². So if the width is exactly a, the height is at most b, and if the height is exactly b, the width is at most a. At both, only T is left.

## Part 1: no width of K is over b

Then H never holds. Put f = g − c, and take the 2Q places x, x + p, x + 2p, ... A turn of 90° is Q places. Let N be the places where f ≤ 0. T holds there: cos p · fᵢ + sin p · fᵢ₊Q + fᵢ±₁ > 0. If N is empty the sum of f is positive. Otherwise `even/Q.txt` has weights w ≥ 0 for
each N, up to turns and mirrors, with

  Σ f = Σ w · (the sums in T) + Σ rᵢ fᵢ,  rᵢ < 0 on N and rᵢ > 0 off N.

So Σ f > 0 again. This holds for each x, so the mean of g is over c. By Cauchy it is c. That is a contradiction. For Q = 2 this is step 2 of `ARGUMENT.md`, by hand.

## Part 2: some width of K is over b

Let D be a point of K farthest from the centre, so |D| > b/2. Measure x so that D is upright at x = 0. By the diagonal, g(0) < c. Turn K each way from there:

- Let B > 0 be the first angle where the width is exactly a, and −A the first one the other way. As D lies in the box, sin B and sin A are under a/b, so A, B < 55.65°.
- At 0 the height is over b, and at B it is at most b. Let B' be the last angle up to B where it is exactly b, and −A' the same the other way.

So T holds at −A, −A', B' and B, and also between B' and B, where the width is under a and the height at most b. There are three cases, with s₀ = 20° for Q = 2 and 10° for the others. Each uses the lemma of `ARGUMENT.md`.

**Case 1: A + B ≤ atan(a/b) = 39.54°.** Take the weights c · sin A / sin(A + B) for the width at B, c · sin B / sin(A + B) for the width at −A, and b/2 for D.

- The weighted sum is over c² · (sin A + sin B)/sin(A + B) + b²/4. The fraction is cos((A − B)/2)/cos((A + B)/2) ≥ 1. So the sum is over 1/16.
- With equal signs the first two vectors add to (c, 0), so the total has length √(c² + b²/4) = 1/4.
- With opposite signs they add to (c · sin(A − B), 2c · sin A · sin B)/sin(A + B). With b/2 added to the height, the total is at most 1/4 long exactly when tan(A + B) ≤ 2c/b = a/b.

So |K| > 4 · (1/16)/(1/4) = 1.

**Case 2: A' + B' ≥ s₀.** Use the height b and T at both −A' and B'. One angle is free, s = A' + B' < 111.3°.

**Case 3: neither.** Then (A − A') + (B − B') > 39.54° − s₀, so one side, say B, has s = B − B' over half of that. Use the height b and T at B', the width a and T at B, and T half way. Again one angle is free, up to 55.65°.

In cases 2 and 3 the lemma gives |K| > 1 for each s, with a few fixed sets of weights:

| p | Case 2 | Case 3 | Least length |
|---|---|---|---|
| 45° | 6 sets | 12 sets | 1.0005 |
| 22.5° | 4 | 4 | 1.0003 |
| 15° | 4 | 4 | 1.0003 |
| 11.25° | 4 | 6 | 1.0003 |

Each is a contradiction. ∎

**What the check does.** `even.py` tests each set on steps of 0.05° in s, and adds the most that the sum can change within a step. It uses double precision and a margin of 1e-9, not exact fractions. `even_faults.py` plants eight faults, and all are refused.

At 45° this gives a second proof of step 3 of `ARGUMENT.md`, with no tree of cases.

**Open.** All even Q at once. For Q = 10 and 12 the least sums in `ANGLES.md` say that part 1 holds. Part 2 has only been tried on a grid at 5° and 2°, where nothing failed. Its slack goes to 0 with p, so small p needs a limit argument.
