# Short dips by their mean depth: one cut, area 0.108078

No mathematician has read this. A sub-agent (Fable) found the new step. A second model checked it line by line, wrote a separate check, and moved the cut angle to 53°. It uses the words of `TDIPS.md`: a = 1/π, c = 1/(2π), h the half width of K (its support function), f = h − c, η = w2/2 − c. Angles are in degrees.

## The result

**The shape** is that of `TDIPS.md`: two strips, a = 1/π and w2 = 0.36961 wide, at θ = 86°, and one cut with its normal at φ.

**Theorem.** For the φ and z below, the shape holds a congruent copy of every closed curve of length 1.

| φ | z | Cut legs (along the long side, along the short side) | Area | Table |
|---|---|---|---|---|
| **53°** | 0.0035 | 0.116106, 0.170252 | **0.1080783** | `depth/35.txt`: 20 tables, 183 rows |
| 54° | 0.0043 | 0.113431, 0.173173 | 0.1081401 | `depth/43.txt`: 45 tables, 213 rows |

`TDIPS.md` has 0.1084368. Corners of the first: (0.318310, −0.022258), (0.318310, 0.232149), (0.148472, 0.360130), (0, 0.370513), (0, 0).

**What is new.** The balance (★) of `TDIPS.md` step 1c is replaced. It is why z had to be 0.0057. For dips up to 24° it needs z = 0.0093. The new step needs about 0.0033.

**The kind of proof.** There is no tree. There are steps by hand, and a flat list of tables in one unknown (the length s of one dip).

## The new step

Let K have a centre, length at most 1, and no copy. A dip is a stretch of turns where f < 0, with f = 0 at both ends. Its **mean depth** is the mean of |f| over it.

**Statement.** Let every dip be under 2δ₀ long. Put F = c(1 − cos δ₀) + √(1/16 − c²) sin δ₀, α′ = min(α, (βη − z)/F) and **ρ₀ = z / (1 + β − α′)**. Then:

- **S1.** Some dip has a mean depth over ρ₀.
- **S2.** That dip is longer than s₀, a small length given below.
- **S3.** No dip from s₀ to 2δ₀ long has a mean depth over ρ₀.

That is a contradiction. So some dip is at least 2δ₀ long, and step 1b of `TDIPS.md` rules that out.

### S1. Some dip has a mean depth over ρ₀ (by hand)

Let N be the set where f < 0, L the integral of |f| over N (the loss), and G the integral of f over the rest (the gain). The mean of f is at most 0, so G ≤ L. N is not empty, as K is not the circle.

In a dip, |f| ≤ F. At a turn x of a dip and a sign g, T holds or H holds, and in both cases (`TDIPS.md`, step 1c)

  β f⁺(x + gθ) + f⁺(x + gφ) > z + α′ |f(x)|.

Add both signs and integrate over N. On the left a point is counted with weight at most 2β + 2. So

  (2β + 2) L ≥ (2β + 2) G > 2z |N| + 2α′ L, that is **L > ρ₀ |N|**.

L is the sum of the losses of the dips, and |N| is the sum of their lengths. So one dip has a loss over ρ₀ times its length. ∎

This does not ask where the dips are, so it holds for dips that nearly touch.

### S2. That dip is longer than s₀ (by hand)

At each end of a dip K has a support point (c, k) in the frame of that end. K has a centre and length at most 1, so c² + k² ≤ 1/16. At the distance u from the nearer end, |f| ≤ c(1 − cos u) + k₀ sin u, with k₀ = √(1/16 − c²). So a dip of half length δ has a mean depth of at most

  D(δ) = [c(δ − sin δ) + k₀(1 − cos δ)] / δ.

D rises with δ. s₀ is the length with D(s₀/2) = ρ₀. ∎

### S3. No dip from s₀ to 2δ₀ long has a mean depth over ρ₀ (ten tables)

Let the dip be [0, s]. The facts are those of step 1b of `TDIPS.md` and one more, "depth". For every convex K, h(m + u) + h(m − u) ≥ 2 cos u · h(m), from the support point at m. So over a stretch of width v with its middle at m, the integral of h is at least 2 sin(v/2) h(m). Cut the dip into 8 equal parts:

  **h(s/16) + h(3s/16) + … + h(15s/16) < (c − ρ₀) s / (2 sin(s/16)).**

The cases are T, A, B and C of `TDIPS.md`: T at all 16 places, H* at both ends, H* at one end, or H* at a place between. Each row of a table gives weights for the facts for a stretch of s, and the lemma gives |K| ≥ 4R / max Φ > 1. ∎

| φ, z | 2δ₀ | α′ | ρ₀ | s₀ | s₁ (step 1a) |
|---|---|---|---|---|---|
| 53°, 0.0035 | 25.5° | 0.3666 | 0.002441 | 2.882° | 84.630° |
| 54°, 0.0043 | 24° | 0.3788 | 0.003002 | 3.539° | 84.338° |

**Why it works.** (★) tried to pay for every dip with a fixed share of the wide places, and a steep, deep dip was not paid. The count S1 does not try to. It says that if no copy fits, then one dip is deep for its length. The table for that one dip knows where its claims fall.

## Step 1b at the new z

Steps 1a and 1b are those of `TDIPS.md`, with new tables for dips from 2δ₀ to s₁. For φ = 54° and z = 0.0043, 16 places are not enough near 60°. For dips from 57.2° to 62°, T is looked at in 64 places. That adds one table C for each new place.

Least lengths (`depth.py`):

| Table | 53°, z = 0.0035 | 54°, z = 0.0043 |
|---|---|---|
| S3: T, A, B, C | 1.00041, 1.00825, 1.00322, 1.00690 | 1.00217, 1.01307, 1.00782, 1.01075 |
| 1b: T, A, B, C | 1.00019, 1.02074, 1.00091, 1.00224 | 1.00007, 1.01765, 1.00115, 1.00229 |

## What limits z now

Numerical:

- **At φ = 54°, one curve decides.** It has length 1 and one dip of 59.5°, and it has no copy for every z up to 0.00421. So z = 0.0043 is 0.0001 over the least possible, or 0.00002 in area.
- **At φ = 53° the short dips decide.** The dip near 58.5° needs only 0.0032. The new step needs about 0.0035. Several short dips together seem to force only about 0.0007, so there is still waste in S1.
- With no waste in the short dips, the best one-cut shape at θ = 86° would be near φ = 51°, with area about 0.10785.

## What is proved, and how

| Step | Kind |
|---|---|
| The condition, the lemma, 1a, the cases, the rectangle step | From `TDIPS.md` |
| S1, S2, the fact "depth" | By hand |
| All tables | Computer, **rigorous between grid points**, by the method of `tdips.py`. Plain double precision, no interval arithmetic, margin 10⁻⁶ |
| The weights | Proposed by a linear program (`depth_make.py`). Not trusted: `depth.py` decides |

## Tests

| Test | Result |
|---|---|
| `depth.py depth/*.txt` | Both accepted |
| `depth_second.py <table>`, separate code by the second model. It reads each fact from its name, and finds the greatest Φ exactly, at random points | Agrees on every table: 11,346 and 21,726 points, least length 1.00024 and 1.00008 |
| `depth_faults.py <table>` | 212 and 248 faults, all refused. A cut 0.0001 deeper is refused |
| Attack with free curves (`poly`), 860 and 1,200 starts | Least scale 1.000008, the thin rectangle |
| S1, S2, "depth" and the whole argument on random curves, at z = 0.0043 to 0.0045 (not kept): 3,000 curves for the geometry and about 5,500 with no copy for the argument, some with dips that nearly touch | No failure |

**Weak points.** The margins of T in step 1b are thin (0.0002 and 0.00007), because the truth is near. The rectangle step has a slack of 6·10⁻⁷, as in `TDIPS.md`. If the theorem is true, no curve of length 1 has no copy. So S1 could only be tested on longer curves, in a form that holds for every length.
