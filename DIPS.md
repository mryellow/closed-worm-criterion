# A cut at 54° to 57°, by its dips: area 0.10953 with no tree of cases

No mathematician has read this. The proof was found by a sub-agent (Fable). It was then checked line by line by a second model, which also wrote a separate check of the tables. It uses the words of `ARGUMENT.md`, `COVER.md` and `PARALLELOGRAM.md`: a = 1/π, b = √(1/4 − 1/π²), c = 1/(2π), h the half width of K (its support function), f = h − c. Angles are in degrees.

## The result

**Theorem.** Cut one corner of a × b. The normal of the cut is at p from the short side, and the cut is z less deep than the circle allows. For these p and z the shape holds a congruent copy of every closed curve of length 1.

| p | z | Legs (short side, long side) | Area | Table |
|---|---|---|---|---|
| 54° | 0.0066 | 0.188815, 0.137182 | 0.1097857 | `dips/54.txt` |
| 55° | 0.0070 | 0.192854, 0.135038 | 0.1097155 | `dips/55.txt` |
| 56° | 0.0075 | 0.196829, 0.132763 | 0.1096709 | `dips/56.txt`, 10 + 4 rows |
| **56°** | **0.0069** | **0.197902, 0.133487** | **0.1095281** | `dips/56deep.txt`, 31 + 4 rows |
| 57° | 0.0084 | 0.200189, 0.130004 | 0.1097241 | `dips/57.txt` |

All are under 0.109855, the area of the 45° cut. None is under 0.108927 (`COVER.md`). With tilted sides the same idea gives 0.108437 (`TDIPS.md`). **What is new is the kind of proof.** There is no tree of cases and no list of patterns. There are three closed-form steps and two checks in one unknown each. The same steps serve every p. Only the two tables of weights are made again for each p.

**The condition.** As in `COVER.md`, K may have a centre, and K has no copy exactly when at each turn x one of these holds:

- W: f(x) > 0
- H: h(x + 90) > b/2
- T: cos p · f(x) + sin p · f(x + 90) + f(x ± p) > z, for both signs

Write C = cos p, S = sin p, t = c(1 + C + S) + z. Suppose K, of length 1, has no copy.

## The idea: one dip at a time

A **dip** is a stretch of turns (α, β) where f < 0, with f = 0 at both ends. If no width is over b, T holds all along the closed dip, with both signs. This is the idea of `PARALLELOGRAM.md`.

- **A long dip is impossible alone.** T at its two ends and at a few turns between, with the lemma of `ARGUMENT.md`, gives |K| > 1. Nothing is asked of the rest of K.
- **Short dips pay for themselves.** If every dip is short, the mean of f is over 0. This is a formula, by hand.

For a short dip the first rule needs a large z. For a long dip the second does. They meet at a dip of about 22° to 24°.

## Part 2: some width of K is over b

Turn K until its greatest width D > b is at 90°. As in `LONG.md`: w(0) < a, B > 0 is the first turn with width a, −A the first the other way, B < asin(a/b) = 55.64°, and T holds at B and at −A with both signs.

1. **A + B > 55.64°.** By the reflection lemma of `LONG.md`, |K|²/4 − 1/4 ≥ (a − b sin S)(a + b sin S − 2a cos S) for S = A + B, and this is over 0 from 33.48° to 55.64°. Below 39.54° case 1 of `EVEN.md` gives |K| > 1. Both are by hand and do not use the cut.
2. So the greater of A and B is over 27.82°. By the mirror let it be B.
3. **Table B (one unknown, B from 27.82° to 55.64°).** The facts are h(B) = c, T at B with the sign −, and h(y) ≥ (b/2) sin y at fixed y (the long chord). With the weights of the table the lemma gives |K| > 1.003.

That is a contradiction. ∎

## Part 1: no width of K is over b

Then H never holds, so W or T holds at each turn. If there is no dip, f ≥ 0 with mean 0, so K is the circle, and it fits.

### 1a. No dip is longer than s₁ = 90° − 2 asin(2√2 z/S) (by hand)

Let the dip be [0, L] with L ≥ p. Then p and L − p lie in the dip, so f ≤ 0 there.

- If L ≥ 90, also f(90) ≤ 0. Then T at 0 with the sign + reads S f(90) + f(p) > z. That is false.
- If L < 90: T at 0 with + gives h(90) > c + z/S. T at L with − gives h(L + 90) > c + z/S. So h(90) − h(L) + h(L + 90) − h(0) > 2z/S.
  By the lemma the left side is at most (1/4) · max Φ, and here max Φ ≤ 2√2 sin((90 − L)/2). So sin((90 − L)/2) > 2√2 z/S.

For p = 56° and z = 0.0075, s₁ = 87.07°.

### 1b. No dip is from 2δ₀ to s₁ long (table D, one unknown)

Let the dip be [0, s]. The facts, each true for every such dip:

- h(0) = c and h(s) = c
- T with both signs at 0, s/4, s/2, 3s/4 and s
- h(1°) ≤ c and h(s − 1°) ≤ c: the width falls as the dip begins

With the weights of the table they add to Σ cᵢ h(vᵢ) > R, and the lemma gives |K| > 4R / max Φ > 1. For p = 56° and z = 0.0075 the table has 10 rows for s from 23° to 87.07°, and the least length is 1.0011.

An example, the row for s from 23° to 25°: 1.525 h(0) + 1.522 h(s) − 1.407 h(1°) − 1.404 h(s − 1°), with 0.213 T+(0), 0.213 T−(s), 0.037 T+(s/2), 0.036 T−(s/2), 0.026 T−(s/4), 0.025 T+(3s/4). The two ends carry nearly all of it.

### 1c. If every dip is at most 2δ₀ long, the mean of f is over 0 (by hand)

Let N be the set where f < 0, L = ∫ |f| over N the loss, and G = ∫ f over the rest the gain. As the length is 1, G = L.

**The cut gives gain.** On N add T with + and T with −: 2S f(x + 90) + f(x + p) + f(x − p) > 2z + 2C |f(x)|. Take the integral over N:

  ∫ f · m > 2z |N| + 2C L, with m = 2S on N + 90, plus 1 on N + p, plus 1 on N − p.

So m ≤ 2S + 2. Where f < 0 the left side only loses, so ∫ f m over the rest is larger still.

**A dip is not deep, or it is steep.** Let the dip be (α, β), 2δ long. K has a support point at the turn β. So for every t, h(β + t) ≥ c cos t + k sin t, with k ≥ 0 the slope there. The same holds at α with its slope. So

- the loss of the dip is at most 2c(δ − sin δ) + (k₁ + k₂)(1 − cos δ)
- just after β, f > 0 on a stretch 2 atan(k/c) long, and its integral there is at least 2c(κ − atan κ), κ = k/c. The same holds before α.

The stretches after the dips do not meet each other, and they do not meet N. The same holds for those before.

**The balance.** Take θ_T, θ_a ≥ 0 with (2S + 2) θ_T + 2 θ_a = 1. Give the weight θ_T m to the gain from the cut, and θ_a to each stretch after or before a dip. At each turn outside N these weights add to at most 1, and f ≥ 0 there. So

  G ≥ θ_T (2z |N| + 2C L) + θ_a Σ 2c(κ − atan κ), the sum over all ends of dips.

Put A = 1 − 2C θ_T. With G = L this says that the sum over the dips of [A · loss − 4 θ_T z δ − 2c θ_a Σ (κ − atan κ)] is over 0. For one dip, the greatest value of A κ (1 − cos δ) − 2 θ_a (κ − atan κ) over κ is θ_a (2φ − sin 2φ), with sin² φ = A sin²(δ/2) / θ_a. So there is a contradiction if for each dip

  **(★) 4 θ_T z δ ≥ 2A c (δ − sin δ) + 2c θ_a (2φ − sin 2φ).**

The right side is convex in δ (as A > θ_a) and both sides are 0 at 0. So (★) at δ₀ gives it for every shorter dip.

For p = 56°, z = 0.0075, δ₀ = 11.5° and θ_a = 0.1: θ_T = 0.21869, A = 0.75542, and (★) reads 0.0013168 ≥ 0.0012306. ∎

**For small δ** (★) is z ≥ c δ² (A + A^{3/2}/√θ_a) / (12 θ_T). At 56° that is 1.08 c δ².

## How far each part is proved

| Part | Kind of proof |
|---|---|
| Set-up, K with a centre, W, H or T | From `ARGUMENT.md` and `COVER.md`. Not done again here |
| 1a, the longest dips | By hand. The greatest value of Φ, 2√2 sin((90 − L)/2), was also found by sampling |
| 1c, short dips | By hand. (★) is one number for each p |
| 1b, table D | Computer check in one unknown, **rigorous between grid points**. Double precision, a margin of 10⁻⁶, not exact fractions |
| Part 2, step 1 | By hand: `LONG.md` and `EVEN.md`. The sign of the product is one line |
| Part 2, table B | Computer check in one unknown, rigorous between grid points, as 1b |

**How the check is rigorous.** `dips.py` cuts each row into parts 0.01° wide. At the middle of a part, Φ is a sum of pieces A cos u + B sin u between its kinks, so its greatest value is found piece by piece, exactly. Inside the part each angle moves by at most (its rate) × (half the part), and Φ changes by at most the greatest slope of that group of terms times that. This is the method of `long.py`. The weights come from a linear program (`dips_make.py`), and the check does not trust it.

## Tests

| Test | Result |
|---|---|
| `dips.py dips/*.txt` | All five accepted, in seconds |
| `dips_second.py <table>`, separate code, points 0.05° apart, and (★) from the loss and the gain themselves | Agrees on all five. At 56° and 0.0069: 1.0009 for one dip, 1.0038 for the long curves |
| `dips_faults.py <table>`, 24 to 47 planted faults for each table | All refused. In `dips/56.txt` a cut 0.0005 deeper is refused by (★) |
| The loss of a dip and the gain after it, on 3,230 and 2,510 dips of random curves (not kept) | Both hold, to 10⁻⁷ |
| The best ripples of 1 to 15 waves, from a linear program (not kept) | (★) holds. At 56° the best decagon needs z = 0.0020, and (★) allows 0.0034 |
| The search's own fitter `slope`, 700 starts, on four of the shapes | Least scale 1.00036, a curve near the segment |
| The same with deeper cuts: 56° with z = 0.005, 57° with 0.0062, 54° with 0.0028 | Curves at 0.9986, 0.9983 and 0.9994. So the attack can see |

## What ripples and other curves force (numerical)

z_low is the allowance that one curve needs. The curve is a polygon from a linear program, and its T is then taken at all turns on a fine grid. The programs are not kept. "This method needs" is where 1b and 1c meet. It comes from a linear program on a grid of 1° or 2° and is not rigorous.

| p | Best regular polygon | z_low, one curve with one dip | This method needs | Proved here | z that gives 0.109855 |
|---|---|---|---|---|---|
| 50° | 0.0004 (18 sides) | — | 0.0055 | — | 0.0040 |
| 52° | 0.0013 (10 sides) | 0.0011 | 0.0059 | — | 0.0055 |
| 54° | 0.0017 | 0.0030 | 0.0062 | 0.0066 | 0.0069 |
| 55° | 0.0018 | 0.0040 | 0.0063 | 0.0070 | 0.0076 |
| 56° | 0.0014 | 0.0052 | 0.0066 | 0.0069 | 0.0083 |
| 57° | 0.0009 | 0.0065 | 0.0070 | 0.0084 | 0.0090 |
| 58° | 0.0004 | 0.0079 | 0.0084 | — | 0.0096 |
| 60° | none | 0.0110 | 0.0113 | — | 0.0109 |

- **The worst curve from about 53° on has one dip, about 60° long.** It is a hexagon with curved sides: corners at ±p and at 90° from the middle of the dip, a long arc across the dip, and short arcs between the corners. On the arc across the dip T is the same at every turn. The weights that prove its z are spread over the whole dip, so a closed form for z is not to be expected. `ARCS.md` looks at this curve again: its arcs are circles of radius t/C and t/S, and its seven numbers are solved from 54.81° to 59.15°. The z that it forces is 0.004424 at 55°, 0.005693 at 56°, 0.007048 at 57° and 0.008491 at 58°, a little over the z_low of the table. The weights are a constant density on two stretches of the dip and one point weight at its first turn.
- **A ripple of q waves** has dips at most 90°/q long. (★) then allows it about 0.48 c/q² at 56°. A regular 2q-gon forces 0.29 c/q² when qp/90° is an odd number. So for ripples the rule is within a factor 1.7.
- **A guess:** from about 56.5° to 59° the true least z is the one-dip value. At 57° one curve needs 0.0065 and the method needs 0.0070.

## Where the goal fails

- **At 60° and beyond, for every method.** One polygon needs z ≥ 0.01105, and that gives the area 0.10989. So no cut at 60° is under 0.109855.
- **At 58°** the method needs about 0.0084 to 0.0092. `dips_make.py` with z = 0.0090 stuck at a dip of 62.6°, where the true curve is.
- **Below about 53°, for this method only.** The true z is small there (0.001 to 0.002). But the one-dip rule needs z = 0.0053 for a dip of 22° at every p, and the room falls to 0 at 45°. The curve that sets this is not a true one: it has a dip of 19° where T holds, and two dips of 55° where the cut does not block it at all. A rule that follows two dips at once should do better.
- **An exact z(p) was not found.** At 56° the proof gives 0.0069 and one curve needs 0.0052.
- **One table for a range of p was not made.** Each p has its own two tables. Lemma 3 of `LONG.md`, with the term that it drops kept, loses c sin s (tan(s/2) − tan(p/2)) in half widths when a cut at p is used at the larger angle s. That is about 0.0015 for each degree. That is too much for part 2 here.
- **Other things tried:** a single turn ("turn until the width is a") needs z = 0.029 at 56°. At 51.43° on 14 places, the same weight on every T, with free convexity, needs z = 0.035. The mean over those 14 places with free weights needs z ≥ 0.0022 and 347 of its 686 patterns need some allowance, so no short rule was found there.

## Not done

- Exact fractions in `dips.py`.
- A closed form for table D. For dips of 23° to 33° four facts carry it: T at the two ends, and the two slopes.
- A check in the two unknowns (p, s), which would make the theorem hold for every p from 54° to 57°.
