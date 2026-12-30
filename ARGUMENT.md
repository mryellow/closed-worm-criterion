# A rectangle with one corner cut, and every closed curve at once

No mathematician has read this.

**Theorem.** Let a = 1/π, b = √(1/4 − 1/π²) and s = a + b − (2 + √2)/(2π) = 0.1605098. Cut one corner of the rectangle a × b at 45°, with legs s. The shape S that is left holds a congruent
copy of every closed curve of length 1. Its area is ab − s²/2 = 0.1098551. With any longer legs it does not hold the circle of length 1.

So for these shapes the circle decides, and the segment decides b. Copies are made by turns, shifts and flips.

**Longer legs.** The circle has width a, so it touches both long sides, and it lies farthest from the cut when it is on the short side opposite. For legs s the cut then just touches it.

**Set-up.** Let K be a closed curve of length 1. Its convex hull is no longer, so let K be convex. Write c = 1/(2π) and t = (2 + √2)c = a + b − s. Suppose that K has no copy in S.
At an angle, let S's box be upright. S is the set of x with nⱼ · x ≤ cⱼ for its five edges, so a shift v works when nⱼ · v ≤ cⱼ − h(nⱼ) for all j, with h the support function of K. By Farkas there is none exactly
when some weights μⱼ ≥ 0 with Σ μⱼnⱼ = 0 have Σ μⱼh(nⱼ) > Σ μⱼcⱼ. It is enough to look at the smallest sets of edges with such weights (Carathéodory). S has three: the two long sides, the two short sides, and the cut
with the two sides opposite it. So no shift of K fits exactly when K is too wide, too high, or

  h(−1, 0) + h(0, −1) + h(1, 1) > a + b − s = t,

The same goes for the half turn of K and for its two mirror images, which have the same box.

**Step 1: K has a centre.** Replace K by (K − K)/2. Its length, widths and heights are the same. The sum above is linear in h, so if it is over t for K and for its half turn, it is over t for the mean.
So the new K has no copy either. From here on K has a centre and h(−v) = h(v). At each angle, with g₁, g₂, g₃, g₄ the half widths at 0°, 45°, 90° and 135° from it, one of these holds:

- W: g₁ > a/2 = c
- H: g₃ > b/2
- T: g₁ + g₃ + √2 g₂ > t and g₁ + g₃ + √2 g₄ > t

**Step 2: no width of K is over b.** Then H never holds. Put fᵢ = gᵢ − c, with the index taken mod 4. At each of the four directions, fᵢ > 0 or fᵢ + fᵢ₊₂ + √2 min(fᵢ₋₁, fᵢ₊₁) > 0. Then f₁ + f₂ + f₃ + f₄ > 0:

- If all fᵢ > 0, it is clear. Otherwise let f₁ ≤ 0. Then T holds there.
- If f₂, f₄ ≥ 0, then f₂ + f₄ ≥ √2 min(f₂, f₄), and the sum is over 0 by T.
- If one of them is negative, let it be f₂ ≤ f₄, by the mirror. T gives f₃ > |f₁| + √2|f₂|. As f₂ < 0, T holds there too, and f₁ ≤ 0 < f₃, so f₄ > |f₂| + √2|f₁|. The sum is over √2(|f₁| + |f₂|) > 0.

This holds at every angle, so the mean of g over all angles is over c. But by Cauchy the mean half width of a curve of length 1 is 1/(2π) = c. That is a contradiction.

**Step 3: some width of K is over b.** Here the curve is long and thin. Now w(x) = 2g(x) is the whole width at the angle x, |K| ≤ 1, and τ = (1 + √2)a = 0.76847. In widths, T says (w(x) + w(x + 90°))/√2 + w(x ± 45°) > τ, for both signs. Use one lemma, three times.

**The lemma.** For a curve K with a centre, directions vᵢ and weights cᵢ ≥ 0: Σ cᵢ w(vᵢ) ≤ (|K|/2) · max |Σ ± cᵢ e(vᵢ)|, over all signs, with e(v) the unit vector at v. *Proof.* A convex set in the plane with a centre is a limit of sums of segments [−p, p]. For one segment w(v) = 2|e(v) · p| and the length is 4|p|, so Σ cᵢ w(vᵢ) = 2p · Σ ± cᵢ e(vᵢ) for some signs. Both sides add up over the segments. ∎

**The diagonal.** With two directions at right angles it gives w(x)² + w(x + 90°)² ≤ 1/4 = a² + b². So where the width is exactly a, the height is at most b.

**If the cut stops K, the diagonal widths are small.** For every x,

  (w(x) + w(x + 90°))/√2 + w(x + 45°) + w(x − 45°) ≤ (√5/2)|K|.

*Proof.* Measure the segment's direction by s from x + 45°. Then the sum in the lemma is max(|cos s|, |sin s|) + |cos s| + |sin s|, which is at most √5. ∎ So where T holds, w(x + 45°) and w(x − 45°) are both under √5/2 − τ = 0.34957.

**Two places where the width is a cannot be close, seen from the longest chord.** Let w(90°) ≥ b and w(B) = w(−A) = a, with A, B > 0 and S = A + B < 90°. Then |K| > 1 if cot S + sin(S/2)/2 ≥ b/a, which is S ≤ 44.36°.
*Proof.* Take the weights a sin A/sin S at B, a sin B/sin S at −A, and b at 90°. As (sin A + sin B)/sin S = 1 + E with E = 2 sin(A/2) sin(B/2)/cos(S/2), the weighted sum is at least 1/4 + a²E. Put q = 2a sin A sin B/sin S. With equal signs the first two vectors add to (a, 0), and the whole has length 1/2. With opposite signs the square of the
length is 1/4 + 2q(b − a cot S). So |K| ≥ (1 + 4a²E)/√(1 + 8q(b − a cot S)₊). This is over 1 if a²E ≥ q(b − a cot S), that is a sin(S/2) ≥ 2 cos(A/2) cos(B/2)(b − a cot S), and the cosines are at most 1. ∎

**The proof of step 3.**

1. Turn K until its greatest width, which is over b, is at 90°. That width belongs to a chord, so w(y) ≥ b sin y for every y.
2. By the diagonal w(0) < a. Let B > 0 be the first angle with w(B) = a, and −A the first one the other way.
3. At B neither W nor H holds, by the diagonal, so T does. Also a = w(B) ≥ b sin B, so B < 55.65°.
4. So b sin(B + 45°) ≤ w(B + 45°) < 0.34957, and sin(B + 45°) < 0.90658. As B + 45° < 100.65°, that gives **B < 20.04°**. By the mirror A < 20.04°.
5. So A + B < 40.08°. But then |K| > 1. That is a contradiction. ∎

In words: when the curve is turned until its width is just a, only the cut can stop it, so the chord must be nearly square to the strip. That holds on both sides, and the two are then too close together. **With steps 1 and 2 this proves the theorem with no list of cases and no computer.** This step was found by a sub-agent (Fable) and then checked line by line by a second model.

## The first proof of step 3, by 20 cases

It is kept as a second check, and it does not use the step above.

The least width is at most the mean, a, so by continuity some width is exactly a. Let that be the angle 0. A closed curve of length 1 with a box a × 2g₃ has 2√(a² + 4g₃²) ≤ 1,
so g₃ ≤ b/2. So neither W nor H holds, and T does. K has a point D with |D| > b/2. It lies in the box, so its direction is at least acos(a/b) = 34.36° from the x axis. By the mirror let it be at most 90°.

Now use a lemma. **For a curve K with a centre, vectors vᵢ and weights wᵢ ≥ 0: 4 Σ wᵢ h(vᵢ) ≤ |K| · max |Σ ± wᵢvᵢ|, over all signs.** *Proof.* A convex set in the plane with a centre is a limit of sums of segments [−p, p]. For one segment
h(v) = |v · p| and the length is 4|p|, so Σ wᵢ|vᵢ · p| = p · Σ ± wᵢvᵢ for some signs, and that is at most |p| max |Σ ± wᵢvᵢ|. Both sides add up over the segments. ∎

Split the directions of D into 14 slices. In a slice from u to v (unit vectors), h(u) and h(v) are at least (b/2) u · v. This, a/2 at the angle 0 and T there are the first inequalities. Where they are not enough, use another angle:
W, H or T holds there, which gives three cases, each with one inequality more. `cases.txt` lists 20 cases in all, and in each the lemma gives a length of at least 1.0024. That is a contradiction. ∎

`certificate.py` checks the list in exact fractions, with rational bounds for π and the roots.

## Any width

The same area is the least for every rectangle a × b, a ≤ b, with one corner cut at 45°. The circle needs a ≥ 1/π and s ≤ a + b − (2 + √2)c, and the segment needs a² + b² ≥ 1/4, as no two points of the shape are farther apart than the diagonal. If b ≥ (2 + √2)c = 0.5434,
the area is at least ab − a²/2 > 0.12. Otherwise s < a, and with the longest legs the area A = ab − s²/2 has slopes b − s > 0 in a and a − s > 0 in b. So the least is on a² + b² = 1/4. Along it dA/da = (b − a)(a + b − s)/b ≥ 0, so the least is at a = 1/π.
