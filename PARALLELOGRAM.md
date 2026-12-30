# Parallelograms near 90°: the circle and the rectangles decide

No mathematician has read this. The proof was found by a sub-agent (Fable). It was then checked line by line by a second model, and tried with separate programs.

**Theorem.** Let P be a parallelogram whose two strips are a = 1/π and b wide, with an angle θ from 85.67° to 90°. **P holds a congruent copy of every closed curve of length 1 exactly when it holds the circle and every rectangle of perimeter 1.** The segment, gone over twice, is one of these rectangles. That is so exactly when b ≥ b₀(θ), below.

There is no tree of cases. For θ = 90° this is the theorem of Schaer and Wetzel.

| θ | b₀ | Area | The rectangle that decides |
|---|---|---|---|
| 90° | 0.385589 | 0.122737 | the segment |
| 89° | 0.379999 | 0.120976 | 0.4867 × 0.0133 |
| 88° | 0.375585 | 0.119625 | 0.4261 × 0.0739 |
| 87° | 0.372276 | 0.118662 | 0.3950 × 0.1050 |
| 86° | 0.369605 | 0.117936 | 0.3744 × 0.1256 |

From 89.128° to 90° the segment decides, and below that a true rectangle.

**Where b₀ comes from.** Take the rectangle of perimeter 1 whose width is exactly a when it is turned by δ. Its half sides are x = (2a − sin δ)/(4(cos δ − sin δ)) and y = 1/4 − x. In the other strip it is then b(δ) = 2(x cos(θ − δ) + y sin(θ − δ)) wide. Put δ₀ = (θ − 45°)/2 and δₛ = asin(2a) = 39.54°, where x = 0. Then
b₀ is the greatest b(δ) for δ₀ ≤ δ ≤ δₛ, and δ* is where it is taken. The same function is

  b(δ) = [ sin(θ − 2δ)/(2√2) − a sin(θ − δ − 45°) ] / sin(45° − δ).

## The idea: look at one dip of the width

Let w(x) be the width of K at the angle x. K fits at a turn when its widths are at most a and b along the two normals. A flip reverses w. So K has no copy exactly when for every x

  **w(x) > a, or both w(x + θ) > b and w(x − θ) > b.**

A turn decides nothing alone, because the reason can change from turn to turn. **But over one dip of the width, a stretch I = (α, β) where w < a, the reason cannot change:** K must be too wide for the other strip all along it. At the ends w = a, and there too w(α + θ) > b and w(β − θ) > b. So each dip gives four widths at once.

Let I be 2δ long. Then 2δ < θ, or α + θ would lie in the closed dip, where w ≤ a ≤ b. If there is no dip, w ≥ a everywhere, so |K| ≥ πa = 1 by Cauchy, with equality only for a curve of constant width a, which fits. From here on there is a dip.

**The lemma for widths.** w is the support function of K − K, which has a centre and perimeter 2|K|. So Σ cᵢ w(vᵢ) ≤ (|K|/2) · max over u of Φ(u), with Φ(u) = Σ cᵢ |cos(u − vᵢ)|. This is the lemma of `ARGUMENT.md`. K need not have a centre.

## Long dips: the rectangle

Let θ − 2δ ≤ 45°, so δ ≥ δ₀. Measure from the middle of I and put ω = θ − δ. Then w = a at ±δ and w > b at ±ω.

**If δ ≤ δₛ.** Here δ < 45° < ω. Use the weights p = sin ω − cos ω at ±δ and q = cos δ − sin δ at ±ω. For u from 0° to 90°, |cos(u − v)| + |cos(u + v)| is twice the greater of cos u cos v and sin u sin v. So

- up to 90° − ω: Φ = 2(p cos δ + q cos ω) cos u = 2 sin(ω − δ) cos u
- from 90° − δ: Φ = 2(p sin δ + q sin ω) sin u = 2 sin(ω − δ) sin u
- between: Φ ≤ 2√(p² cos² δ + q² sin² ω), and sin²(ω − δ) − p² cos² δ − q² sin² ω = pq(cos(ω − δ) − sin(ω − δ)) ≥ 0, as ω − δ = θ − 2δ ≤ 45°

So max Φ = 2 sin(θ − 2δ), and |K| > 2(pa + qb)/sin(θ − 2δ). That is at least 1 exactly when b ≥ b(δ). The rectangle above gives equality.

**If δ > δₛ.** Use the weight 1 at ±ω alone. Then |K| > 2b/max(sin ω, cos ω). If ω ≥ 45°, sin ω < sin(θ − δₛ) = 2b(δₛ) ≤ 2b. If ω < 45°, cos ω < cos(θ/2) ≤ 2b by (ii) below. So |K| > 1.

## Only short dips: the mean

Let every dip have δ < δ₀. Then the mean of w is over a, so |K| > πa = 1. Each dip pays for itself:

- At its end β, K − K has a support point, so w(β + t) ≥ a cos t + k sin t for every t, and k ≥ 0, as w < a inside. So the dip loses at most 2a(δ − sin δ) + (k₁ + k₂)(1 − cos δ), with k₁ and k₂ for its two ends.
- Beyond β, w is over a for a while, and gains at least 2a(κ − atan κ), κ = k/a. The same holds before α.
- On I + θ and I − θ, w is over b, so each gains more than (b − a) · 2δ.

These gains lie outside every dip. The stretches of one kind do not meet for different dips, and there are four kinds, so each point is counted at most four times. Take a quarter of each gain. With sin φ = 2 sin(δ/2), the least of (κ − atan κ)/2 − κ(1 − cos δ) over κ ≥ 0 is −(2φ − sin 2φ)/4, at κ = tan φ. So the balance of each dip is positive if

  (iii) (b/a − 1) δ/2 ≥ (δ − sin δ) + (2φ − sin 2φ)/4.

The right side is convex in δ and both sides are 0 at 0. So (iii) at δ₀ gives it for every shorter dip. ∎

## The rectangle does not fit when b < b₀

Take the rectangle for δ*. Its width is concave from 0° to 90° and from 90° to 180°, it is a at ±δ*, and it is 2y at 90°. If 2y > a, its only dip is from −δ* to δ*. On that dip turned by ±θ its width is least at an end or at 90°. At θ − δ* it is b₀, at 90° it is 2y, and at θ + δ* it is at least b₀ when a ≤ sin 2δ*/(2(cos δ* + sin δ*)). So with 2y ≥ b₀ it has no copy for any b < b₀. ∎

## What is checked by numbers

Four conditions in the one variable θ, for a = 1/π. `parallelogram.py` checks them at 8,681 angles from 85.67° to 90°. They change by far less from one angle to the next than their slack. That is not a proof between the angles.

| Condition | Least slack |
|---|---|
| (ii) 2b₀ ≥ cos(θ/2) | 0.0043 |
| (iii) at δ₀ | 0.0055 |
| 2y ≥ b₀ | 0.0001, at 85.67°. It ends the range at 85.663° |
| the condition on δ* | see the program |

| Trial that does not use the proof | Result |
|---|---|
| 301 rectangles fitted at each of six angles, `parallelogram.py` | The most that any needs is b₀, to six places, and it is the rectangle named |
| Attack with free curves (`poly`, 150 starts and 250 rectangles) at 86°, 87.5° and 89.5°, with b = b₀ + 0.000001 | Least scale 1.000001 |
| The same with b lower by 0.002 | Curves at 0.9964, 0.9966 and 0.9969, and they are the rectangles or the segment |

## Where it stops

- **Below 85.663°** another curve decides. By numbers it is the hull of a rectangle and a disc of diameter b about the same centre, cut by the strip. The same proof should work with the arc. It is not worked out.
- **The best uncut parallelogram 1/π wide** is by numbers near 76°, with area about 0.1150. That is a lower estimate.
- **No short list of curves can serve all parallelograms.** When θ is 90° times an odd number over k, a regular 2k-gon stands in the way, as the ripples do in `ANGLES.md`. At 45° it is the square.
- **For cut corners (a guess):** do the same with the stretches of turns where the uncut shape would hold K. Over one such stretch only the cut can stop K. Part 2 of `EVEN.md` is already of this kind. It might replace the trees of `TILT.md` and `TWO.md`.

A short search found no paper on parallelograms as covers for closed curves. Schaer and Wetzel 1972 has not been read. So "new" is not claimed.
