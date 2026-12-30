# Other angles of the cut: a rippled circle does not fit

No mathematician has read this. It uses the words and signs of `ARGUMENT.md`: c = 1/(2π), a = 1/π, b = √(1/4 − 1/π²), h the support function.

**The shapes.** Cut one corner of a × b so that the normal of the cut is at an angle p from the short side, as deep as the circle allows. For p up to 70.2° the segment still fits, so the circle and the segment both fit.

**Theorem.** Let 0 < p < 70.2°. If p is not 90°/Q with Q even, some closed curve of length 1 has no copy in this shape. The curve can be as near to the circle as we like.

So the test "the circle and the segment fit" can be exact only at 45°, 22.5°, 15°, 11.25° and so on. There it is, for every even Q, by `EVEN.md`. That settles every angle under 70.2°.

**Set-up.** Let K have a centre and h = c(1 + εF), where F(x + 180°) = F(x). As in `ARGUMENT.md`, no copy of K fits if at each angle x one of these holds:

- W: F(x) > 0
- T: cos p · F(x) + sin p · F(x + 90°) + F(x ± p) > 0, for both signs

The length of K is 1 + ε · mean F, by Cauchy. For a smooth F and a small ε, h + h″ > 0, so h belongs to a convex curve. So a smooth F with W or T at each x and **mean F < 0** is enough: K is shorter than 1 and has no copy, and then neither has K made longer to length 1.

**The ripple.** Put d = cos p / (1 + sin p) = tan(45° − p/2), which is under 1. Take odd whole numbers q and P', and let e = |qp/90° − P'|. Let F depend on u = qx/90° only, with period 2 in u:

- F = d', a little over d, for u from 1 to 2
- F small and positive for u from 0 to e and from 1 − e to 1
- F = −1 for u from e to 1 − e

with smooth steps between, placed so that F ≤ 0 only for u strictly between e and 1 − e.

Where F ≤ 0, a turn of 90° adds q to u, which is odd, so F = d' there. A turn of ±p adds an odd number and at most e more or less, so F = d' there too. The sum in T is then at least −cos p + d'(1 + sin p) > 0. Elsewhere W holds. The mean of F is as near
as we like to (d − (1 − 2e))/2. So the ripple works when **2e < 1 − d**.

**Such q and P' exist:**

- **p/90° is not a fraction.** For two neighbouring convergents of its continued fraction, qp/90° − P' goes to 0. Their parities differ, so one of the two, or their sum, has q and P' both odd. So e is as small as we like.
- **p/90° = P/Q in lowest terms, both odd.** Take q = Q and P' = P. Then e = 0.
- **P/Q with one of them even, and P ≥ 2.** Take q and P' with qP − P'Q = ±1. Adding (Q, P) to (q, P') changes which of them is odd, and one choice has both odd. Then e = 1/Q. The tangent is convex, so d = tan(45°(1 − P/Q)) < 1 − P/Q ≤ 1 − 2/Q = 1 − 2e.

What is left is P = 1 with Q even. ∎

**What is left, near the circle only.** For Q = 2, 4, 6, 8, 10, 12 a mixed integer program (floating point, not kept here) found no F of mean under 0 on the 2Q angles x, x + p, x + 2p, ... With the lowest value of F set to −1, the least sums are 0, 0.0824, 0.1213, 0.1428, 0.1563 and 0.1655. So no small ripple
works there. `EVEN.md` treats the curves far from the circle.
