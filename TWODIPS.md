# Tilted sides and two parallel cuts, by dips: area 0.107874 with no tree of cases

No mathematician has read this. The proof was found by a sub-agent (Fable). It was then checked line by line by a second model, which also wrote a separate check of the tables. It uses the words of `TDIPS.md` and `TWO.md`: a = 1/π, c = 1/(2π), h the support function of K on 360°, w(x) = h(x) + h(x + 180°) the width, f = w/2 − c. Angles are in degrees.

## The result

**The shape.** The shape of `TDIPS.md` at 0.1084368, with a second cut. The strips are 0 ≤ n_0 · p ≤ a and 0 ≤ n_θ · p ≤ w2. The first cut is n_φ · p ≤ t1, with t1 = c(1 + α + β) + z, α = sin(θ − φ)/sin θ and β = sin φ/sin θ. The second cut takes off the opposite corner: n_φ · p ≥ d2. So d2 is its depth, measured across it.

**Theorem.** For θ = 86°, φ = 54°, w2 = 0.36961, z = 0.0057 and d2 = 0.022, the shape holds a congruent copy of every closed curve of length 1. Its area is **0.1078737**.

| | Along the long side | Along the short side |
|---|---|---|
| First cut | 0.111701 | 0.170531 |
| Second cut | 0.027193 | 0.041516 |

Corners: (0.318310, −0.022258), (0.318310, 0.236553), (0.148194, 0.360150), (0, 0.370513), (0, 0.027193), (0.041415, −0.002896).

This is under 0.107995 (`TILT.md`) and over 0.107474 and 0.107046 (`TWO.md`). Those three are by trees of cases.

**The kind of proof.** There is no tree. There are four steps by hand, seven tables of weights in one unknown (the length s of a dip) and three in two unknowns (s, and the turn where the first cut stops blocking). It is a flat list: no table is under another. It is not a short proof. The tables have 2,324 rows, against 100 for one cut.

## What a second cut changes

With one cut, K may be replaced by (K − K)/2, which has a centre. With two cuts it may not. So h must be used on the full 360°, and K may be lopsided.

Put trio(x, g) = α h(x) + β h(x + gθ) + h(x + gφ + 180°), t2 = αa + β·w2 − d2, a3 = t1 − d2. Then t2 > t1. K turned by x, with the sign g (g = − is the mirror image), fits exactly when

  w(x) ≤ a, w(x + gθ) ≤ w2, w(x + gφ) ≤ a3, trio(x + 180°, g) ≤ t1, trio(x, g) ≤ t2.

Reason: n_φ = α n_0 + β n_θ. The two strips give an interval for n_0 · p and one for n_θ · p, so one for n_φ · p. The two cuts give another. The two intervals meet exactly when the last three conditions hold.

So both turns x and x + 180° fail for a sign g exactly when one of these holds:

- **W:** w(x) > a.
- **H:** w(x + gθ) > w2.
- **V:** w(x + gφ) > a3. K is too wide for the strip between the two cuts.
- **T:** both trios are over t1. Then α w(x) + β w(x + gθ) + w(x + gφ) > 2·t1, which is the T of `TDIPS.md`.
- **S:** one trio is over t2 and the other is at most t1. K is lopsided.

Two lines used below. h(x + gφ + 180°) ≤ α h(x + 180°) + β h(x + gθ + 180°), so **each trio is at most α w(x) + β w(x + gθ)**. And a trio does not change when K is moved.

## The lemma without a centre

Put **g(t) = (π − t) sin t / (2π)** for 0 ≤ t ≤ 360°, repeated every 360°. Let S be the length measure of K over the outer normal u, and p the Steiner point of K. Then h(v) = ∫ g(u − v) dS(u) + p · e(v).

Reason: g is continuous, g″ + g = −cos t/π between the corners, and g′ jumps by 1 at t = 0. So the integral solves H″ + H = S − (1/π)∫ cos(u − v) dS(u) = S, because ∫ e(u) dS = 0. h solves the same equation, and two solutions with period 360° differ by p · e(v).

**Lemma.** For weights c_i and angles v_i with Σ c_i e(v_i) = 0, and any numbers λ and μ,

  Σ c_i h(v_i) ≤ |K| max Φ, with Φ(u) = Σ c_i g(u − v_i) + λ cos u + μ sin u.

Between the angles v_i, Φ = A cos u + B sin u, so its greatest value is exact. Φ is continuous in the v_i. A fact whose angles all move by δ has its part of Φ moved by δ. That gives the bound between grid points.

## The proof

Let K have length 1 and no copy. A **dip** is a stretch of turns where f < 0, with f = 0 at both ends. W fails on the closed dip, so at each turn of it, for each sign, T, H, V or S holds.

### 0. There is a dip

If not, f ≥ 0 with mean 0, so w = a at every turn: K has constant width. H and V fail, as a < a3 < w2. The two trios at x and x + 180° add up to 2·t1 − 2z. Their difference changes sign in a half turn, so at some x both are t1 − z. That is under t1 and t2, so K fits there.

### 1a. No dip is longer than s₁ = θ − 2 asin(2z / (β cos(θ/2))) = 83.797°

As in `TDIPS.md`. Let the dip be [0, L] with L ≥ φ. At the turn 0 with +, f(0) = 0 and f(φ) ≤ 0. Then f(θ) > z/β in each case:

- T gives β f(θ) + f(φ) > z.
- H gives f(θ) > η = w2/2 − c = 0.02565, over z/β.
- V would give f(φ) > a3/2 − c > 0. That is false.
- S gives α w(0) + β w(θ) > t2, that is β f(θ) > βη − d2/2 = 0.0098, over z.

The same holds at the turn L with −. The rest is word for word `TDIPS.md`, for (K − K)/2.

### 1c. If every dip is at most 2δ₀ = 19.5° long, the mean of f is over 0

As in `TDIPS.md`, with η_V = a3/2 − c and one more term: α′ = min(α, (βη − z)/F, (η_V − z)/F). For T, H and V the line β f⁺(x + gθ) + f⁺(x + gφ) > z + α′|f(x)| follows as before. S gives α f(x) + β f(x + gθ) > βη − d2/2 > z, which is stronger than it. The rest does not change. With δ₀ = 9.75° and θ_a = 0.115, α′ = 0.3829 and (★) reads 0.000824823 > 0.000816487.

### 1b. No dip is from 2δ₀ to s₁ long

Let the dip be [0, s]. At a place (turn, sign) take the first of T, H, V, S that holds, with ≥. That is its **kind**, and the ones before it fail. So a place of the kind V has three facts: V, not T, not H. The mirror image (x → s − x) swaps the two ends and the signs. K → −K swaps the two trios.

Take the kinds at the two ends with the inner signs, (0, +) and (s, −).

| Case | When | Facts, besides the dip |
|---|---|---|
| `S.` | an end has the kind S | the kind S at (0, +) |
| `VT`, `VH`, `VV` | else, an end has the kind V | the kind V at (0, +), and T, H or V at (s, −) |
| `HH` | else, H at both ends | H at both. For s ≥ 41°: the rectangle step of `TDIPS.md` |
| `HT` | else, H at one end | H at (0, +), T at (s, −) |
| `T9i` | else, and T holds on the whole dip with both signs | T at s/8 … 7s/8 with both signs, and at the ends |
| `R:H`, `R:V`, `R:S` | else: T holds at both ends and fails somewhere in the dip | the run step |

**The run step: the shorter run first.** From the end 0, T with + holds on a first stretch. From the end s, T with − holds on a first stretch. Let x₁ be the length of the shorter one, and take the mirror if needed so that it starts at 0. Then:

- T with + holds on [0, x₁], with equality at x₁.
- H, V or S holds at (x₁, +). It holds at turns as near to x₁ as we like, so also at x₁ with ≥.
- **T with − holds on [s − x₁, s]**, because the other stretch is not shorter.

The unknowns are s and x₁/s. The table uses T at five turns of each stretch. Nothing is asked about any other turn, so this is one case with one more number, not a tree.

The last point is what makes it work. With V at one fixed place, or with the first stretch only, the facts do not give length 1, even for a second cut only 0.008 deep.

In every case the lemma gives |K| ≥ R / max Φ > 1, a contradiction. ∎

## What is proved, and how

| Step | Kind |
|---|---|
| The condition; the lemma; steps 0, 1a, 1c; the list of cases; the run step | By hand |
| The rectangle step | By hand in `PARALLELOGRAM.md`. The last inequality by computer, slack 6·10⁻⁷ |
| The ten tables | Computer, **rigorous between grid points**, also in two unknowns. Each block is cut into cells until the exact greatest Φ at the middle, plus the most it can change in the cell, gives a length over 1 + 10⁻⁶. Plain double precision, no interval arithmetic |
| The weights | Proposed by a linear program (`twodips_make.py`). Not trusted: `twodips.py` decides |

## Tests

| Test | Result |
|---|---|
| `twodips.py twodips/22.txt` | Accepted, 41,052 cells |
| `twodips_second.py twodips/22.txt`, separate code by the second model, not rigorous between points | Agrees on all ten tables at 38,516 points. Least length 1.00050, in `R:V`. The area is found again from the corners |
| `twodips_faults.py twodips/22.txt` | 196 faults, all refused |
| Attack with free curves (`poly`), 1,900 starts | Least scale 1.000008, the thin rectangle |
| Step 0 on 600 curves of constant width, against the shape's own six sides (not kept) | Each fits at scale 1, the most that the strip a allows |
| The condition against a direct fit, 3,600 turns of 300 polygons (not kept) | Difference 3·10⁻¹⁵ |
| The whole argument on 3,650 curves with no centre (not kept): each long dip is put in its case, and every fact used is asked to be true | Every fact true, every length right |

**Weak points.** No test curve fell in the cases `VT`, `VH` or `VV`, and `R:S` and `R:H` are rare (2 and 9 dips). Those tables rest on the two checkers and the faults.

## Only numerical

- **The true limit of the second cut is about 0.0227** for this θ, φ, w2 and z. The curve that sets it is a fat rectangle, about 0.3215 × 0.1785. The first cut blocks it near the two ends of its dip, and the strip between the cuts blocks it in the middle. Its scale is 1.000746 at d2 = 0.022, 1.000219 at 0.0225 and 0.999717 at 0.023. So the proof is within 0.0007 of the truth in depth, and 0.00004 in area.
- **The first cut has the larger part of what is left.** The true least z is near 0.004 for one cut (`TDIPS.md`), and the proof needs 0.0057. The second cut does not change what sets z.

## Not done

- No other θ, φ, w2 or z, and no second cut that is not parallel to the first.
- No interval arithmetic.
