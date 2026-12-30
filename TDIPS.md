# Tilted sides and one cut, by dips: area 0.108437 with no tree of cases

No mathematician has read this. The proof was found by a sub-agent (Fable). It was then checked line by line by a second model, which also wrote a separate check of the tables. It uses the words of `DIPS.md`, `TILT.md` and `PARALLELOGRAM.md`: a = 1/π, c = 1/(2π), h the half width of K (its support function), f = h − c, w = 2h. Angles are in degrees.

## The result

**The shape.** Two strips: one a = 1/π wide with its normal at 0, one w2 wide with its normal at θ. One corner is cut, by a line with its normal at φ. With α = sin(θ − φ)/sin θ and β = sin φ/sin θ, the cut is the line n_φ · p = t, t = c(1 + α + β) + z, when the strips are 0 ≤ n_0 · p ≤ a and 0 ≤ n_θ · p ≤ w2. So z is how much less deep the cut is than the circle allows.

**Theorem.** For θ = 86°, φ = 54°, w2 = 0.36961 and the z below, the shape holds a congruent copy of every closed curve of length 1.

| z | Cut legs (along the long side, along the short side) | Area | Table |
|---|---|---|---|
| **0.0057** | 0.111701, 0.170531 | **0.1084368** | `tdips/57.txt`, 100 rows |
| 0.0060 | 0.111330, 0.169965 | 0.1084998 | `tdips/60.txt`, 98 rows |

Both are under 0.108927 (`COVER.md`). They are over 0.107995 (`TILT.md`) and 0.107046 (`TWO.md`), which are by trees.

Corners for z = 0.0057: (0.318310, −0.022258), (0.318310, 0.236553), (0.148194, 0.360150), (0, 0.370513), (0, 0).

**The kind of proof.** There is no tree. There are three steps by hand, and ten tables of weights in one unknown each (the length s of one dip). The ten tables are of four kinds: T, A, B, C. They are a flat list: no table is under another.

## Where there is no room

**The rectangle 0.3744 × 0.1256 of `PARALLELOGRAM.md` fits with nothing to spare.** It has one dip, 70.34° long. The second strip blocks it at every turn of the dip, with equality at the two ends, and the cut is far from blocking it. So no table can prove this case with a margin. But the proof of `PARALLELOGRAM.md` for long dips is exact there, and it is all that this case needs. It is case A below. The width w2 = 0.36961 is b₀(86°) + 0.0000046. That gives the rectangle step a margin that a computer can check, and costs 0.0000007 in area.

What limits the area is the same as in `DIPS.md`: one dip of about 20° or about 59° where the cut blocks K at every turn, and the balance of short dips.

## The condition

K may have a centre (one cut). K has no copy exactly when at each turn x

- W: f(x) > 0, or for both signs g = + and g = −:
- H_g: h(x + gθ) > w2/2, or
- T_g: α h(x) + β h(x + gθ) + h(x + gφ) > t.

## The one new idea: "H and not T"

At a place (x, g) where W fails, **T holds, or else H holds and T fails.** So in the second case we have two facts, not one:

  h(x + gθ) > w2/2 and α h(x) + β h(x + gθ) + h(x + gφ) ≤ t.

Write H* for this pair. The second fact is an upper bound for h(x + gφ). With η = w2/2 − c = 0.02565 and ζ = βη − z = 0.0151 it says f(x + gφ) < −ζ + α|f(x)| when f(x) ≤ 0. So K is 0.026 wider than the circle at θ from x, and 0.015 narrower at φ from x. That is hard for a short curve. It is why part 2 has room, and why no pattern of H and T need be followed along a dip.

A remark, by hand, not used in the proof: at the end 0 of a dip [0, s] with s < φ, h(φ) ≥ c cos(φ − s), from the support point at s. So H* with + at the end 0 needs s < φ − acos(1 − ζ/c) = 28.8° (for z = 0.0057). The linear program finds no curve at all with H* at an end from 30° to 61.75°. Tables A and B cover that stretch too, so the remark is not needed.

## The proof

Let K have length 1 and no copy. A **dip** is a stretch of turns where f < 0, with f = 0 at both ends. W fails on the closed dip. If there is no dip, f ≥ 0 with mean 0, so K is the circle, and the circle fits.

### 1a. No dip is longer than s₁ = θ − 2 asin(2z / (β cos(θ/2))) (by hand)

Let the dip be [0, L] with L ≥ φ. Then φ and L − φ lie in the dip, so f ≤ 0 there. At the turn 0 with +: T gives β f(θ) + f(φ) > z, so f(θ) > z/β. H gives f(θ) > η > z/β. At the turn L with −, the same gives f(L − θ) > z/β. So this step does not ask which of H and T holds.

- If L ≥ θ, then θ lies in the dip and f(θ) ≤ 0. That is false.
- If L < θ, put ε = θ − L. Then h(θ) − h(L) + h(L − θ) − h(0) > 2z/β. By the lemma the left side is at most (1/4) max Φ, with Φ(u) = |cos(u − θ)| − |cos(u − θ + ε)| + |cos(u + ε)| − |cos u|. For u from 90° to 90° + θ − ε the signs are (+, +, −, −) and Φ = 4 sin(ε/2) cos(θ/2) sin(u + ε/2 − θ/2), greatest at u = 90° + θ/2 − ε/2. Elsewhere Φ is not greater: Φ(u) = Φ(θ − ε − u); in the stretch of length ε below 90° it is at most 2 sin(ε/2)(cos(ε/2) + cos(θ − ε/2)) = 4 sin(ε/2) cos(θ/2) cos((θ − ε)/2); from θ − 90° to 90° − ε it is negative. So max Φ = 4 sin(ε/2) cos(θ/2), and sin(ε/2) > 2z/(β cos(θ/2)).

s₁ = 83.80° for z = 0.0057. It is over φ, as the step needs.

### 1c. If every dip is at most 2δ₀ long, the mean of f is over 0 (by hand)

This is step 1c of `DIPS.md` with S → β and C → α′, where α′ ≤ α is made so that H gives as much as T.

- In a dip of half length δ ≤ δ₀, |f| ≤ F = c(1 − cos δ₀) + √(1/16 − c²) sin δ₀. Reason: at the nearer end the support point is (c, k) with c² + k² ≤ (1/4)², and h ≥ c cos u − k sin u at u from that end.
- Put α′ = min(α, (βη − z)/F). At a turn x of the dip and a sign g: T gives β f(x + gθ) + f(x + gφ) > z + α|f(x)|. H gives β f(x + gθ) > βη ≥ z + α′F. So in both cases **β f⁺(x + gθ) + f⁺(x + gφ) > z + α′|f(x)|**, with f⁺ the positive part.
- Add over both signs and all turns of all dips. A point is counted with weight at most 2β + 2. The rest is word for word `DIPS.md`: weights (2β + 2)θ_T + 2θ_a = 1, A = 1 − 2α′θ_T, sin²ψ = A sin²(δ/2)/θ_a, and the balance of a dip is positive if

  (★) 4θ_T z δ ≥ 2Ac(δ − sin δ) + 2cθ_a(2ψ − sin 2ψ).

  The right side is convex in δ and both sides are 0 at 0, so (★) at δ₀ is enough.

For z = 0.0057: δ₀ = 9.875°, θ_a = 0.1125, F = 0.03542, α′ = 0.4263 (α = 0.5312), and (★) reads 0.000840823 > 0.000828024.

One point can lie in all four sets N ± θ, N ± φ, so the weight 2β + 2 cannot be made less in this way. The tilt costs a little here, by α′ < α.

### 1b. No dip is from 2δ₀ to s₁ long (ten tables, one unknown each)

Let the dip be [0, s]. Look at 16 places (turn, sign): the two ends with the inner sign, (0, +) and (s, −), and the turns s/8, 2s/8, …, 7s/8 with both signs. At each place T holds, or H* holds. The mirror image of K (x → s − x) has the same dip, and the place (x, g) of K is the place (s − x, −g) of the mirror.

| Case | When | Facts, besides the dip | How |
|---|---|---|---|
| **T** | T at all 16 places | the 16 facts T | table `T9i` |
| **A** | H* at both ends | H* at (0, +) and at (s, −) | s ≥ θ − 45° = 41°: the rectangle step, by hand. s ≤ 41°: table `A` |
| **B** | H* at one end only | H* at (0, +), T at (s, −). Else take the mirror | table `B` |
| **C** | T at both ends, H* at a place (x, g) between | T at (0, +), T at (s, −), H* at (x, +). If g = −, take the mirror | tables `C:x:+`, x/s = 1/8 … 7/8 |

"The dip" is: h(0) = h(s) = c, and h ≤ c at 1°, s/4, s/2, 3s/4, s − 1° (in `T9i` also at φ and s − φ when s ≥ φ). Each row of a table gives weights for these facts for a stretch of s. With the lemma, |K| ≥ 4R/max Φ > 1. That is a contradiction in every case. ∎

**The rectangle step (case A, s ≥ 41°).** The facts w = a at the ends and w > w2 at θ from the end 0 and at −θ from the end s are those of "Long dips: the rectangle" in `PARALLELOGRAM.md`, with δ = s/2. It gives |K| > 2(pa + q·w2)/sin(θ − 2δ) for δ ≤ δ_s = 39.54°, and this is over 1 when w2 > b(δ). `tdips.py` checks 2(pa + q·w2) − sin(θ − 2δ) > 0 on 400,000 parts of δ with a bound for the slope. The least slack is 6·10⁻⁷. It is so small because w2 is only 0.0000046 over b₀. For δ > δ_s it checks sin(θ − δ_s) < 2·w2 and cos(θ/2) < 2·w2.

Least lengths that the tables give (`tdips.py`):

| Table | z = 0.0057, dips from 19.75° to 83.80° | z = 0.0060, dips from 20° to 83.68° |
|---|---|---|
| T9i | 12 rows, 1.00063 | 11 rows, 1.00128 |
| A (to 41°) | 3 rows, 1.00914 | 3 rows, 1.00963 |
| B | 16 rows, 1.00227 | 15 rows, 1.00238 |
| C, seven tables | 69 rows, 1.00211 | 69 rows, 1.00218 |

## What is proved, and how

| Step | Kind |
|---|---|
| The condition (W, H, T) | From `TILT.md` |
| T or H*; the list of cases T, A, B, C; the mirror | By hand |
| 1a, with max Φ = 4 sin(ε/2) cos(θ/2) | By hand. The formula was also compared with the exact maximum at 486 pairs (θ, ε): difference 2·10⁻¹⁶ |
| 1c: |f| ≤ F, α′, the count 2β + 2 | By hand. The rest of 1c is from `DIPS.md` |
| (★) at δ₀ | One line of arithmetic, in `tdips.py` |
| Case A, s ≥ 41° | By hand in `PARALLELOGRAM.md` . The last inequality is checked by computer, rigorous between grid points (slope bound), slack 6·10⁻⁷ |
| The ten tables | Computer, **rigorous between grid points**: the exact greatest value of Φ at the middle of each part of 0.01°, plus the most it can change in the part (method of `long.py` and of `dips.py`). Plain double precision, no interval arithmetic. Margin asked: 10⁻⁶. Least margin found: 0.0006 |
| The weights | Proposed by a linear program (`tdips_make.py`). Not trusted: `tdips.py` decides |

Nothing in the theorem is only numerical.

## Tests

| Test | Result |
|---|---|
| `tdips.py tdips/*.txt` | Both accepted |
| `tdips_second.py <table> .1`, separate code by the second model, not rigorous between points | Agrees on all ten tables. At z = 0.0057 the least length is 1.00086, in T9i. The area is found again from the corners |
| `tdips_faults.py <table>`: planted faults (cut deeper by 0.0005 and 0.001, φ ± 1°, θ = 85° and 87°, w2 less by 0.00001 and 0.001, δ₀ changed, rows and whole tables missing, rows moved, a negative weight, the greatest weight of each row halved) | 118 and 116 faults, all refused. Use part 0.02 for `tdips/57.txt` |
| Attack with free curves (`poly`), z = 0.0057, 1,000 starts | Least scale 1.000008, the rectangle. Segment 1.0111 |
| The lemma (not kept) on 3,920 and 4,000 curve-rows; exact max Φ against 100,000 sampled directions; `tbound()` inside its part; max Φ = 2 sin(θ − 2δ) of the rectangle step at 500 values; the rows of T, N, H against direct formulas | Lemma holds (least slack 1.4·10⁻⁴). Exact max never below the sampled one. `tbound()` safe. Rectangle formula to 4·10⁻¹⁶. Rows to 6·10⁻¹⁷ |
| The whole argument on curves (not kept). For each curve the least scale with no copy is found, the curve is made 0.03% larger, and then each long dip is put in its case, every fact of its row is asked to be true, and the length from the row is asked to be at most the true length. Short dips: the line in bold of 1c, and \|f\| ≤ F | 1,500 + 2,500 random curves and 500 curves made by the linear program: every fact true, every length right. Cases met: A 1,602, T 1,402, B 167, C 29. No dip over s₁ (longest 80.2°). Least slack of the bold line 1.1·10⁻⁴ |
| The same test, as an attack: least scale with no copy | 1.000008, the rectangle. The theorem says ≥ 1 |
| Each table (not kept) against the shortest curve with its facts (linear program), at 40 and 25 values of s per table | The row never gives more than the curve has. Least gap 0.0002 |

## Only numerical

- **What the truth allows at θ = 86°, φ = 54°** (`poly`, 400 starts each): at z = 0.0045 no curve under scale 1 was found. At z = 0.0035 a curve with 46 corners has scale 0.99855, at z = 0.0025 one has 0.99591. So the true least z is near 0.004, area near 0.1081. This proof needs 0.0057.
- **What this method needs** (the one-dip rule at 5 turns and the balance): z = 0.00557 at (86°, 54°), area 0.10841. Near it: (85.7°, 54°) 0.108396, (85.7°, 53.5°) 0.108402, (86°, 53.5°) 0.108442, (86.5°, 54.5°) 0.108471, (86°, 55°) 0.108555, (87°, 55°) 0.108530. So about 0.1084 is the floor of the method from 85.7° up, and the table at 0.108437 is 0.00003 over it.
- **Least length by the linear program** (sums of segments every 1°, z = 0.0060 and 0.0062):

| Facts | Least length |
|---|---|
| T at the 16 places | 1.0022 at 20°, 1.0040 at 59° |
| A | 1.0000 at 70.34° (the rectangle). 1.014 at 20°. No curve at all from 30° to 61.75° |
| B | 1.0044 at 62°. 1.014 at 20°. No curve from 30° to 61.75°, and none over 80° |
| C, each of the seven | 1.012 or more |
| H* at one end and nothing more | 0.979 at 62°. So one end alone is not enough; A and B are needed |
| Every pattern of H* and T at 5 turns, other than A (mixed integer program) | 1.0128 or more from 20° on |

- The outer signs at the ends, (0, −) and (s, +), give nothing to case T (same least length with and without). That is why they are not among the 16 places. With them, the case "H* at (0, −)" would have room of only 0.06% at 54°.

## Guesses

- The floor of the method is set by part 1 (one dip with T at every place, and short dips), not by part 2. A better rule for dips of 18° to 22° would lower every result here and in `DIPS.md` together.
- The same four kinds of tables should work for other θ from 85.67° up and for φ from 52° to 55°. Not made.
- Below 85.67° only case A changes (the curve that decides is no more a rectangle). Tables T, B, C do not use the theorem of `PARALLELOGRAM.md`.

## Not done

- No other (θ, φ) than (86°, 54°).
- No interval arithmetic.
- The rectangle step has a slack of only 6·10⁻⁷. With w2 = 0.3697 it would be 4·10⁻⁵, for 0.000013 more area.
- Case C is rare in random curves (29 dips). The curves made by the linear program fill that gap only in part.
