# Two opposite corners cut at 45°: the circle, the segment and the square decide

No mathematician has read this. It was found and written by one model in one session. The second check is separate code by the same model. It uses the words of `ARGUMENT.md` and `TWODIPS.md`: a = 1/π, b = √(1/4 − 1/π²), c = 1/(2π), h the support function of K, w(x) = h(x) + h(x + 180°) its width. Angles are in degrees.

## The result

**The shapes.** Take a rectangle 1/π wide. Cut two opposite corners at 45°, with legs r ≥ s.

**Theorem 1.** With k = √(1/32 − 1/(4π²)), the rectangle a × b with the legs

  **r = b − c − k = 0.149494 and s = c − k = 0.082215**

holds a congruent copy of every closed curve of length 1. Its area is **0.1081828**.

![The shape of area 0.108183 with the circle, the segment and the square of side 1/4 inside it. The square touches both long sides and both cuts](figures/square.svg)

*The shape of Theorem 1 with the three curves that decide.*

**Theorem 2. That is the least area for these shapes.** Every such shape that holds the circle, the segment (gone over twice) and the square of side 1/4 has at least this area.

**Theorem 3.** With the first cut as deep as the circle allows, r = a + b − (2 + √2)c = 0.160510, the shape holds every closed curve of length 1 exactly when **s ≤ sin(x₁)/4 = 0.056175**, where 2 cos x₁ + sin x₁ = (4 + 2√2)/π, x₁ = 12.985°. The area is then 0.1082772. The square decides. This one has no tree of cases.

**So the third curve for two cuts at 45° is the square.** For one cut at 45° the circle and the segment are enough (`ARGUMENT.md`), with area 0.109855.

This is not the smallest cover here: `STRIP.md` has 0.1065942. It is the smallest with an exact condition.

## A third cut does not help

**Lemma.** If two cuts take off corners on both diagonals of a × b, the segment has no copy, however small the cuts are.

*Proof.* Two points of a × b that are 1/2 apart are the two ends of a diagonal, as a² + b² = 1/4. Each diagonal has lost an end. ∎

A third corner always does this, and so do two corners next to each other. The angle of the cuts does not matter. The rectangle can be made longer to hold the segment again, but by numbers that costs more than the cut takes away: with a smallest cut of 0.0095, 0.026 and 0.08 the least areas found are about 0.1094, 0.1110 and 0.1118. That part is a short search, not a proof.

## When a curve fits

Put t₁ = (a + b − r)/√2, t₂ = (a + b − s)/√2, a₃ = (a + b − r − s)/√2, and trio(x, g) = (h(x) + h(x + 90g))/√2 + h(x + 45g + 180). This is `TWODIPS.md` with θ = 90 and φ = 45. K at the turn x and with the sign g is stopped, as it is and turned by 180°, exactly when one of these holds:

- **W:** w(x) > a. **H:** w(x + 90) > b. **V:** w(x + 45g) > a₃.
- **T:** trio(x, g) and trio(x + 180, g) are both over t₁.
- **S:** one of them is over t₂.

## The idea: the mean of K and its quarter turn

Let u(x) = (w(x) + w(x + 90))/4 − c. This is h − c for the mean of K, −K and their turns by 90°. Its period is 90°. If K is 1 long, the mean of u is 0.

**Lemma 1.** Let K have no copy and no width over b. Then for each x one of these holds:

- **U1:** u(x) > 0
- **U2:** √2 u(x) + u(x + 45) > z, with z = t₁ − c(1 + √2) ≥ 0
- **U3:** u(x + 45) > v, with v = a₃/2 − c
- **S′:** S holds at x or at x + 90, where the width is at most a, and u(x) ≤ 0

*Proof.* If w(x) and w(x + 90) are both over a, U1 holds. Else let w(x) ≤ a. (Nothing changes when x + 90 is taken for x.) Then T, V or S holds for each sign. With S and u(x) > 0 it is U1, and with S and u(x) ≤ 0 it is S′. T with both signs, added, is U2. V with both signs, added, is U3. Let T hold for one sign, and V but not T for the other. Both T-sums have the same first part, so w(x ± 45) is larger on the side of T. So both are over a₃, and that is U3. ∎

**Lemma 2 (squares).** Let K₄ be the mean above. It is a mean of unit squares, that is, squares of side 1/4 about one centre, turned in different ways, times |K|.

*Proof.* (K − K)/2 has a centre, so it is a limit of sums of segments. The mean of a segment and its quarter turn is a square. ∎

**Lemma 3 (one turn is enough).** Let x₁ be the turn at which the unit square meets T and V at once: √2 κ(x₁) + κ(x₁ + 45) = t₁ and κ(x₁ + 45) = a₃/2, for κ(y) = (|cos y| + |sin y|)/8, its support function. If at some turn y the mean K₄ has √2 h(y) + h(y + 45) ≥ t₁ and h(y + 45) > a₃/2, then |K| > 1.

*Proof.* Let λ = cot x₁ − 2, which is over 0. For a unit square G(y) = √2 κ(y) + (1 + λ) κ(y + 45) = (√2/8)(cot x₁ cos y + sin |y|) for |y| ≤ 45. This is (√2/8) cos(|y| − x₁)/sin x₁, so it is at most G(x₁) = t₁ + λa₃/2. A mean of unit squares has no more. But the two facts give more than G(x₁) for K₄. So |K| > 1. ∎

## Part 1: no width of K is over b

Let K be 1 long with no copy, and let S′ hold nowhere.

1. **If U1 or U2 holds at each x,** then u(x) + u(x + 45) > 0 at each x. Let u(x) be the lesser. If it is over 0, this is clear. If not, U2 gives u(x + 45) > √2 |u(x)|. So the mean of u is over 0. That is a contradiction.
2. **Else** let both fail at x₀. Take the longest stretch J around x₀ where √2 u(x) + u(x + 45) ≤ z.
   - At x₀ only U3 is left, so u(x₀ + 45) > v ≥ z, and √2 u(x₀) ≤ z − u(x₀ + 45) < 0.
   - So u < 0 on all of J. If not, u = 0 at some turn of J. U1 and U2 fail there too, so u(x + 45) > v ≥ z. But √2 u + u(x + 45) ≤ z gives u(x + 45) ≤ z.
   - So U3 holds on all of J, at the ends too. There u(x + 45) > 0 and u(x) < 0, so J is not everything, and it has an end y.
   - At y, √2 u(y) + u(y + 45) = z and u(y + 45) > v. That is Lemma 3, so |K| > 1. ∎

**The numbers.** z ≤ v is needed. In Theorem 3, z = 0 and v = 0.0131. In Theorem 1 the two are equal, 0.007789: there the square meets W, T and V at the same turn, 19.20°.

**S′ in Theorem 3 cannot happen.** A trio is at most (w(x) + w(x + 90))/√2, because h(x + 45g + 180) ≤ (h(x + 180) + h(x + 90g + 180))/√2. So S gives w(x) + w(x + 90) > a + b − s. For s ≤ b − a = 0.0673 this is at least 2a, so u(x) > 0.

**S′ in Theorem 1: a tree with no unknown.** Here s is over b − a by 0.015, so S′ is only just possible. Call that turn 0. By the mirror image and by K → −K the trio is trio(0, +). The facts are trio(0, +) ≥ t₂, w(0) ≤ a and w(0) + w(90) ≤ 2a. At any other turn and sign W, T, V or S holds, S in two ways. `square.gz` has a tree of 1,041 leaves, at most 14 deep. In each leaf the lemma of `TWODIPS.md` gives |K| > 1. All angles are fixed numbers, so there is no grid.

## Part 2: some width of K is over b

This is shorter than step 3 of `ARGUMENT.md`, and works for one cut too.

1. Turn K until its greatest width is at 90°. It is over b. By the diagonal w(0) < a. Let B > 0 be the first turn with w(B) = a, and −A the first the other way. Both are under 55.65°.
2. A + B > 44.36°. That is "Two places where the width is a cannot be close" in `ARGUMENT.md`. It does not use the cuts. By the mirror let B > 22.18°.
3. **Look at one place only: the turn B with the sign −.** W fails there. H fails by the diagonal. So T, V or S holds.
4. In each of the three cases, w(90) ≥ b, w(B) = a and that one reason give |K| > 1. `square.txt` has the weights, 13 rows for Theorem 3 and 20 for Theorem 1, in the one unknown B. ∎

## Nothing smaller holds the three curves (by hand)

Let the rectangle be a × b′. The segment needs b′ ≥ b, as only one diagonal is whole. The square fits at some turn y from 0 to 45°, up to symmetry. So

- W: cos y + sin y ≤ 4a, that is y ≤ x_w = 19.20°
- T: r ≤ R(y) = a + b′ − (2 cos y + sin y)/4
- V: r + s ≤ a + b′ − (cos y)/2

For a fixed y, r² + s² is greatest at the end r = R(y), and then s = (sin y)/4. 

**A long rectangle is too large.** Let b′ ≥ (2 + √2)c = 0.5434. A leg is at most a, and V with y ≤ x_w gives r + s ≤ a + b′ − 0.4722. So the area is at least ab′ − a²/2 − (b′ − 0.4722)²/2 while the last bracket is at most a. That grows with b′, and at 0.5434 it is 0.1197. Beyond that the area is at least ab′ − a², with b′ ≥ 0.79, so over 0.149.

**Else** the circle's limit r ≤ a + b′ − (2 + √2)c is under a. For a fixed y, r grows as fast as b′ and s does not change. So the area ab′ − r²/2 − s²/2 has the slope a − r > 0 in b′, and b′ = b is best.

- For y < x₁ the circle's limit is the stronger one for r. V then lets s grow with y, so y = x₁ is the best.
- From x₁ to x_w the area is A(y) = ab − R²/2 − sin² y/32. A″ = −R′² − R(2 cos y + sin y)/4 − (cos 2y)/16 < 0. So the least is at an end. A(x₁) = 0.1082772 and A(x_w) = 0.1081828. ∎

At x_w, cos y + sin y = 4/π, and that gives the legs with k.

## Tests

| Test | Result |
|---|---|
| `square.py`: the closed forms, the tables (rigorous between grid points) and the tree. Plain double precision, no interval arithmetic | Accepted in 2 s. Least length 1.0033 in the tables and 1.00002 in the tree. A second cut deeper by 10⁻⁶ stops the square at all turns |
| `square_second.py`: separate code. The facts come from the six sides of the shape, and Φ is taken at 7,200 directions | Agrees |
| The same program: 12,000 random curves, each tried in the shape by a direct fit | 1,961 are stopped at x and x + 90 in all images. One of U1, U2, U3, S′ holds for each (1,849, 75, 32 and 5). Lemma 3 holds for all 12,000 |
| `square_faults.py` | 194 faults planted, 192 refused. The other two are halved weights that leave a true proof, and the second program agrees |
| Attack with free curves (`poly`), 2,100 starts on Theorem 1 and 900 on Theorem 3 | Least scale 1.000000, the segment. With the second cut 0.0005 deeper: 0.99939 |

**Weak points.** S′ was met by only 5 random curves, so it rests on the two checkers. The least margin in the tree is 10⁻⁵ by choice: the program stops there.

## What can be used again

- **Lemma 3.** For any pair of cuts at 45°, a curve that is stopped by V at a turn where T just begins is at least as long as the square there.
- **The quarter-turn mean.** It turns two conditions with signs into one function with period 90°. It needs a cut at 45° and square sides.
- **Part 2, one place only.** It takes one unknown, and does not care about a second cut. It may serve other angles of cut.
- **A tree at a fixed turn.** A reason that is only just possible is best called turn 0. Then nothing is unknown.

## Not done

- A rectangle wider than 1/π. A short search found nothing smaller: the best was 0.10820, at 0.3264 × 0.3788. There other curves decide too.
- S′ by hand.
- A check by a second model.
