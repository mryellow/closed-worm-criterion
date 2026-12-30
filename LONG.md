# Long curves, for every cut angle up to 22.5°

No mathematician has read this. The proof was found by a sub-agent (Fable). It was then checked line by line by a second model, and step 7 was tried with separate code. The second model added the reflection lemma of step 3, which makes the region of step 7 smaller. It uses the words of `ARGUMENT.md` and `EVEN.md`: a = 1/π, b = √(1/4 − 1/π²), w(x) the whole width of K at the angle x, h(x) = w(x + 90°) the height. Angles are in degrees.

**Theorem.** Let 0 < p ≤ 22.5°. Let K be a closed curve with a centre, of length |K| ≤ 1. (As in `ARGUMENT.md`, K may be taken convex.) Suppose that at every angle x one of these holds:

- W: w(x) > a
- H: h(x) > b
- T: cos p · w(x) + sin p · h(x) + w(x + p) > a(1 + cos p + sin p), and the same with w(x − p)

Then no width of K is over b.

So part 2 of `EVEN.md` holds for every p = 90°/Q with Q ≥ 4, even or odd. With part 1 of `EVEN.md` (every even Q) and `ARGUMENT.md` (Q = 2), the condition is exact at 90°/Q for every even Q.

**How it is proved.** Steps 1 to 6 are by hand. They give a short list of facts about widths, the same for every p ≤ 22.5°. The facts have two unknown angles, A and B. Step 7 is a computer check on the square of (A, B): weights for the facts, and one lemma. The check is rigorous between grid points. The positions A′ and B′ of the older proof in `EVEN.md` are not used.

**What is new.** Two things replace the list of cases in the cut angle:

- T at the angle p gives a weaker T at every larger angle s (step 2). So a fact for the angle 22.5° holds for every smaller cut angle, and p leaves the problem.
- Where the cut stops the curve, the height is over a, not only the width near a (fact 5). That gives A + B < 90°, and a second place x₀ = B/2 where either the height is over b or T holds.

## 1. The lemma, with signs

For a curve K with a centre, angles vᵢ and weights cᵢ of any sign:

  Σ cᵢ w(vᵢ) ≤ (|K|/2) · max over u of Φ(u), with Φ(u) = Σ cᵢ |cos(u − vᵢ)|.

*Proof.* K is a limit of sums of segments. For a segment of half length r at the angle u, w(v) = 2r |cos(u − v)| and the length is 4r. So the sum on the left is 2r Φ(u). Both sides add up over the segments. ∎

## 2. The turning step

**Lemma 2.** For every x, either sign, and 0 < p ≤ s < 180°:

  sin p · w(x ± s) ≥ sin s · w(x ± p) − sin(s − p) · w(x).

*Proof.* The claim is linear in w, so one segment is enough: w(x ± r) = f(r) = |cos(r − t)| for some t. Without the bars, cos(s − t) sin p − cos(p − t) sin s + cos t sin(s − p) = 0. The cosine changes sign at most once for r from 0 to s, as s < 180°.

- No change among the three values: the claim holds with equality.
- A change between 0 and p: then f(s) sin p − f(p) sin s + f(0) sin(s − p) = 2 |cos t| sin(s − p) ≥ 0.
- A change between p and s: then it is 2 |cos(s − t)| sin p ≥ 0. ∎

**Lemma 3 (T at a larger angle).** Let 0 < p ≤ s < 180° and p ≤ 90°. If w(x) ≤ a and T holds at x with one sign, then with that sign

  T*: w(x ± s) + sin s · h(x) > a(cos s + sin s).

*Proof.* By Lemma 2 and T,

  sin p · w(x ± s) > sin s · (a(1 + cos p + sin p) − cos p · w(x) − sin p · h(x)) − sin(s − p) · w(x).

The factor of −w(x) is sin s cos p + sin(s − p) ≥ 0, so put a for w(x). The right side becomes a sin s (1 − cos p) + sin p · (a sin s + a cos s − sin s · h(x)). Divide by sin p and drop a sin s tan(p/2) ≥ 0. ∎

In words: for the angles from p on, K is as wide as if it held the point where the cut would touch.

## 3. The set-up

Suppose that some width is over b. Turn K until its greatest width D > b is at 90°.

- K lies in the disc of diameter D and has two points D apart at 90°. So w(y) ≥ D |sin y| > b |sin y|, and w(y) ≤ w(90°) for every y.
- **The diagonal** (`ARGUMENT.md`): w(x)² + h(x)² ≤ |K|²/4 ≤ a² + b². So w(0) < a.
- Let B > 0 be the first angle with w(B) = a, and −A the first one the other way. Then w < a between −A and B. As a = w(B) > b sin B, B < 55.65°, and so is A.
- At B the width is a, so W fails, and by the diagonal h(B) ≤ b, so H fails. So **T holds at B and at −A, with both signs.**
- The mirror image of K has the same properties, with A and B changed. So let **B ≥ A**.
- **A + B > 55.64°**, by the next two points. So from here on p ≤ 22.5° < A + B, and B > 27.8°.

**If A + B ≤ 39.54°, then |K| > 1.** This is case 1 of the older proof in `EVEN.md`, by hand.

**The reflection lemma.** Let P and −P be the ends of the greatest width D, upright. Let w(B) = w(−A) = a with A, B ≥ 0, and S = A + B < 90°. Then

  |K|²/4 ≥ D² cos² S + 4a² sin²(S/2) + 4aD cos S · sin(S/2) · cos((B − A)/2).

*Proof.* Go along the boundary of K from P to −P on the right. It touches the line with normal B at a point X, and after that the line with normal −A at a point Y. Both lines are a/2 from the centre. This half of the boundary is at least |PX| + |XY| + |Y(−P)| long. Reflect in the second line and then in the first: the path becomes one from P to the
image P* of −P, and is at least |PP*| long. Two reflections are a turn by 2S about the point Z where the lines cross, and |Z| = a/(2 cos(S/2)), at the angle (B − A)/2. So P − P* is the sum of two vectors. One is P turned by S and D cos S long. The other is 2a sin(S/2) long. The angle between them is |B − A|/2. ∎

**So |K| > 1 for 33.5° < S < 55.64°.** As |B − A| ≤ S, the last cosine is at least cos(S/2). With D > b, and 1/4 = a² + b²,

  |K|²/4 − 1/4 > (a − b sin S)(a + b sin S − 2a cos S).

The first factor is positive up to sin S = a/b, S = 55.64°. The second is positive from 33.48° on. ∎

In words: the cut plays no part here. A long chord alone keeps the two ends of the dip far apart. The limit is the true one. The rhombus with the diagonals a and b has perimeter 1, the width a at 0, and the width a again at 55.64°.

## 4. The facts at the two ends

1. w(B) = a and w(−A) = a.
2. w(y) > b sin y for 20° ≤ y ≤ 160°.
3. w(90°) − w(90° ± d) ≥ 0 for every d.
4. For every s with p ≤ s < 180°: w(B − s) + sin s · h(B) > a(cos s + sin s), and w(−A + s) + sin s · h(−A) > a(cos s + sin s). *Proof.* Lemma 3 at B with the sign −, and at −A with the sign +. ∎
5. h(B) > a and h(−A) > a. *Proof.* T at B with the sign − is a cos p + sin p · h(B) + w(B − p) > a(1 + cos p + sin p). As −A ≤ B − p, w(B − p) ≤ a. So sin p · h(B) > a sin p. ∎

## 5. A + B < 90°

By fact 5, w(90° − A) > a. If A + B > 90°, the angle 90° − A lies between −A and B, where w < a. If A + B = 90°, it is B, where w = a. ∎

## 6. Two cases at x₀ = B/2

At x₀ the width is under a, so W fails. So either H holds there, or T does.

- **Case H:** h(x₀) > b.
- **Case W:** h(x₀) ≤ b. Then T holds at x₀ with both signs, and:

  6. If p ≤ B/2 + A: w(x₀) + tan p₀ · h(x₀) > a(1 + tan p₀) for every p₀ with p ≤ p₀ < 90°. *Proof.* As −A ≤ x₀ − p, w(x₀ − p) ≤ a. So T with the sign − gives cos p (w(x₀) − a) + sin p (h(x₀) − a) > 0. As w(x₀) < a, this gives h(x₀) > a, and w(x₀) − a > −tan p (h(x₀) − a) ≥ −tan p₀ (h(x₀) − a). ∎
  7. For every s with p ≤ s < 180°: w(x₀ − s) + sin s · h(x₀) > a(cos s + sin s). *Proof.* Lemma 3. ∎

Each fact is a sum of widths, with fixed factors, that is at least a fixed number. The angles in it are fixed, or turn with B, with −A, or with B/2. The cut angle p is in none of them: take p₀ = 22.5° in fact 6, and s = 22.5° or 35° in facts 4 and 7.

## 7. The check

The region is 0 ≤ A ≤ B ≤ 55.65°, 55.6° ≤ A + B ≤ 90°. Take one set of weights: at least 0 for facts 2 to 7, of any sign for fact 1. Add the facts up with these weights:

  Σ cᵢ w(vᵢ) ≥ R, and so by the lemma |K| ≥ 2R / max Φ.

**For each (A, B) in the region, and for each case, one of the 17 sets below gives |K| > 1.** That is a contradiction with |K| ≤ 1. ∎

The weights are in thousandths. EB and EA are fact 1. Cy is fact 2 at y degrees. D+d is fact 3. TBs and TAs are fact 4 with the step s. HB and HA are fact 5. XH is h(x₀) > b. XW is fact 6, and XTs is fact 7.

| Case | Set |
|---|---|
| H | EB 146, EA 294, D+1 4846, D+20 279, TB22.5 155, TA22.5 74, TB35 53, XH 638 |
| H | EB 229, EA 211, C50 13, D+1 3923, D+10 231, TB22.5 159, TA22.5 129, TB35 13, TA35 17, XH 589 |
| H | EB 86, EA 166, C65 21, C70 95, D+1 255, D+20 155, TB22.5 260, TA22.5 86, TB35 39, TA35 105, XH 456 |
| H | EB 97, EA 51, C70 117, C75 41, D+10 66, D+20 23, TB22.5 217, TA22.5 254, TB35 49, TA35 28, HA 34, XH 411 |
| H | EB 11, EA -15, C65 10, C70 135, D+20 131, TB22.5 332, TA22.5 321, HA 12, XH 461 |
| H | EB 40, EA 240, D+1 4647, D+20 300, TB22.5 276, TA22.5 88, TB35 24, XH 656 |
| H | EB 44, EA 6, C75 253, C80 49, TB22.5 270, TA22.5 303, TB35 50, TA35 13, XH 283 |
| W | EB 136, EA 143, C80 324, C85 84, HB 284, XT22.5 142, XW 246 |
| W | EB 162, EA 134, C80 112, C85 257, TA22.5 72, HB 212, HA 28, XT22.5 166, XW 206 |
| W | EB 192, EA 286, C75 127, C80 284, HB 216, XT22.5 68, XW 223 |
| W | EB 204, EA 330, C85 275, C90 226, TA22.5 98, HB 38, XW 198 |
| W | EB 190, EA 83, C80 19, C85 337, HB 301, XT22.5 206, XW 219 |
| W | EB 268, EA 237, C85 327, C90 118, TB22.5 149, TA22.5 65, HB 89, HA 23, XT22.5 115 |
| W | EB 272, EA 378, C80 98, C85 408, TB22.5 148, TA22.5 24, HB 100 |
| W | EB 153, EA 86, C80 37, C85 315, TA22.5 81, HB 259, HA 22, XT22.5 158, XW 232 |
| W | EB 195, EA 331, C85 265, C90 258, TA22.5 108, HB 5, XW 198 |
| W | EB 105, EA 91, C80 309, C85 61, TA22.5 151, HB 189, HA 46, XT22.5 168, XW 207 |

**Between points.** `long.py` starts with one square over the region. In a square with half side h, it tries the sets at the centre. There Φ is a sum of pieces c · cos(u − ψ) between the kinks vᵢ ± 90°, so its greatest value is found piece by piece, exactly. For another (A, B) in the square, the angles that turn with B move by at most h, those with −A by h, those with
B/2 by h/2. So Φ(u) changes by at most (Λ_B + Λ_A + Λ_X/2) h, where Λ_G is the greatest slope of the part of Φ whose angles turn with G. The slopes are found piece by piece too. If a set gives 2R > (max Φ + that change)(1 + 10⁻⁶), the square is done. If none does, it is cut in four. This ends with 833 squares in case H and 445 in case W.

**What the check is.** Plain double precision. The rounding is under 10⁻¹². `long.py` has the facts, the exact maximum and the check. `long_make.py` finds the sets, and is not trusted.

## Tests

| Test | Result |
|---|---|
| `long.py long.txt` | Accepted, 7 sets in case H and 10 in case W |
| `long_second.py long.txt .15`, separate code, 29,670 points (A, B) | At each point the best set gives at least 1.0012 in case H and 1.0010 in case W |
| `long_faults.py long.txt`, 26 planted faults, one for each set left out | All refused |
| Lemmas 2 and 3 on 40,000 random curves, by separate code (not kept) | Both hold |
| The facts on curves that have no copy, from a linear program (not kept) | All hold |
| Attack at p = 2°, 5.625° and 22.5°: hill climbing for a short curve with no copy and a width over b (not kept) | Least length 1.0004, a doubled segment a little longer than 1/2 |

A doubled segment of length over 1/2 has W or H at every angle, so such curves come as near to length 1 as we like. The theorem says that they do not reach it.

## What was found on the way (numerical only)

- With all the information of `EVEN.md` (T on the whole of [B′, B] and [−A, −A′]) a linear program gives least length 1.035, at A′ = B′ = 0, A + B near 44°, nearly the same for p = 1°, 2° and 5°. The slack of the earlier grid went to 0 with p only because T was used at four places.
- The best weights for the facts above give at least 1.026 in case H and 1.019 in case W, on a grid of 2°. A first list had 132 cells, each with its own weights, and gave 1.003. The 17 sets give less, because each has to serve a larger part of the region. With no case at x₀ the best is 1.002, near A + B = 90°: positive, but too thin to rely on.
- The same facts with p₀ = 30° are not enough: fact 6 needs p ≤ B/2 + A, which fails for small A. For 22.5° < p < 45° nothing is proved here.

## Not done

- A proof of step 7 by hand. The weights are simple (see the example), so closed forms for a few large pieces of the region look possible.
- Exact fractions in `long.py`.
