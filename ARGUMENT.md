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

**Step 3: some width of K is over b.** The least width is at most the mean, a, so by continuity some width is exactly a. Let that be the angle 0. A closed curve of length 1 with a box a × 2g₃ has 2√(a² + 4g₃²) ≤ 1,
so g₃ ≤ b/2. So neither W nor H holds, and T does. K has a point D with |D| > b/2. It lies in the box, so its direction is at least acos(a/b) = 34.36° from the x axis. By the mirror let it be at most 90°.

Now use a lemma. **For a curve K with a centre, vectors vᵢ and weights wᵢ ≥ 0: 4 Σ wᵢ h(vᵢ) ≤ |K| · max |Σ ± wᵢvᵢ|, over all signs.** *Proof.* A convex set in the plane with a centre is a limit of sums of segments [−p, p]. For one segment
h(v) = |v · p| and the length is 4|p|, so Σ wᵢ|vᵢ · p| = p · Σ ± wᵢvᵢ for some signs, and that is at most |p| max |Σ ± wᵢvᵢ|. Both sides add up over the segments. ∎

Split the directions of D into 14 slices. In a slice from u to v (unit vectors), h(u) and h(v) are at least (b/2) u · v. This, a/2 at the angle 0 and T there are the first inequalities. Where they are not enough, use another angle:
W, H or T holds there, which gives three cases, each with one inequality more. `cases.txt` lists 20 cases in all, and in each the lemma gives a length of at least 1.0024. That is a contradiction. ∎

`certificate.py` checks the list in exact fractions, with rational bounds for π and the roots.

**Any width.** The same area is the least for every rectangle a × b, a ≤ b, with one corner cut at 45°. The circle needs a ≥ 1/π and s ≤ a + b − (2 + √2)c, and the segment needs a² + b² ≥ 1/4, as no two points of the shape are farther apart than the diagonal. If b ≥ (2 + √2)c = 0.5434,
the area is at least ab − a²/2 > 0.12. Otherwise s < a, and with the longest legs the area A = ab − s²/2 has slopes b − s > 0 in a and a − s > 0 in b. So the least is on a² + b² = 1/4. Along it dA/da = (b − a)(a + b − s)/b ≥ 0, so the least is at a = 1/π.
