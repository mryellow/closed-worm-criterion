# Two parallel cuts, one dip and one look outside it: area 0.106901

No mathematician has read this. It uses the words of `SHIFTS.md`: a = 1/π, c = 1/(2π), h the support function of K on 360°, w(x) = h(x) + h(x + 180°) the width, f = w/2 − c. Angles are in degrees. A place is a turn x and a sign g. The choice of the dip is by a sub-agent (Fable). The look outside the dip, the trees and the programs are by a second model.

## The result

**The shape** is that of `SHIFTS.md`, with other numbers. The strips are 0 ≤ n_0 · p ≤ a and 0 ≤ n_θ · p ≤ w2. The cuts are n_φ · p ≤ t1 and n_φ · p ≥ d2, with t1 = c(1 + α + β) + z, α = sin(θ − φ)/sin θ and β = sin φ/sin θ.

**Theorem.** For θ = 87.5°, φ = 49°, w2 = 0.373836, z = 0.002 and d2 = 0.038, the shape holds a congruent copy of every closed curve of length 1. Its area is **0.1069006**.

| | Along the long side | Along the short side |
|---|---|---|
| First cut | 0.132756 | 0.160947 |
| Second cut | 0.050350 | 0.061043 |

Corners: (0.318310, −0.013898), (0.318310, 0.227539), (0.157516, 0.367315), (0, 0.374192), (0, 0.050350), (0.060985, −0.002663).

This is under 0.107046 (`TWO.md`), the least before it, and its two cuts are parallel.

**The kind of proof.** The steps by hand are those of `SHIFTS.md`. The last step is a list of cases, in short trees: 18,338 in all, against 72,811 for 0.107046. The length s of the dip is cut into 145 ranges, and each range has its own cases, at most 369. So this is more than a flat list, and less than a search over all curves.

## What was in the way

`SHIFTS.md` takes one dip [0, s] of the width and asks what blocks K at its turns. That stopped at area 0.10747. The curve that the linear program found there was about a rectangle of 0.268 × 0.232, with s near 48°. It had no copy in the dip, and it was too short.

**That rectangle has a second dip**, about 100° further on. It fits there with about 0.008 to spare. The proof never asked, because it only looked inside the chosen dip.

So one more kind of question is allowed. At a turn x outside the dip, for a sign g, one of six holds:

- **W:** w(x) ≥ a. K is too wide for the first strip.
- Else T, H, V, S or s, as in the dip.

## The proof

Let K have length 1 and no copy. Steps 0, 1, 2a and 2b are those of `SHIFTS.md`:

- There is a dip. Take the dip [0, s] of the fact M.
- Each condition gives over m = 0.00197. (z gives 0.00200, H 0.02097, V 0.01212, S 0.00197.) So s is over 1.3318°.
- s is under θ, as βη − d2/2 = 0.00197 is over 0.

**3. The cases.** The range from 1.33° to 87.5° is cut into 145 ranges of s. For each range there is one tree for each pair of first conditions at the two inner ends, (0, +) and (s, −). By the mirror image and K → −K these are enough: S at (0, +), TT, TV, VV, TH, HV and HH. For s ≥ θ − 45° = 42.5°, HH is the rectangle step of `TDIPS.md`, by hand.

A branch takes a place, and one case for each condition that can be the first to hold there. The ones before it fail, and these are facts too. The turn of the place is a fixed part of s, or s plus a fixed part of 180° − s. So it moves with s, and one tree serves the whole range.

In each leaf there are weights for the facts: w(0) = w(s) = a, w ≤ a at 15 turns of the dip, the fact M, and the conditions of the case. The lemma of `TWODIPS.md` then gives |K| > 1. That is a contradiction. ∎

## What is proved, and how

| Step | Kind |
|---|---|
| The condition, the lemma, the fact M, steps 0 to 2b, the list of ends | By hand, in `TWODIPS.md` and `SHIFTS.md` |
| The six kinds outside the dip | By hand: at each turn K is too wide for the strip, or something else blocks it |
| The rectangle step | By hand in `PARALLELOGRAM.md`. The last inequality by computer, slack 1.4·10⁻⁷ |
| The leaves | Computer, **rigorous between points**: each range of s is split into cells until the exact greatest Φ at the middle, plus the most it can change in the cell, gives a length over 1 + 10⁻⁶. Plain double precision, no interval arithmetic |
| The branches and the weights | Proposed by linear programs (`second_dip_make.py`). Not trusted: `second_dip.py` decides |

## Tests

| Test | Result |
|---|---|
| `second_dip.py second_dip.gz` | Accepted: 18,338 leaves, 58,610 cells |
| `second_dip_second.py second_dip.gz`, no code shared, not rigorous between points | Agrees at 55,014 points, least length 1.000006 |
| `second_dip_faults.py second_dip.gz` | 288 faults, all refused |
| The trees on curves with no copy (not kept): 4,051 curves, each made just long enough, with 5,368 dips | At every branch one of the kinds holds. Every fact is true to 10⁻¹⁵, but the fact M, which is only for length 1. The lemma holds in each leaf. 1,683 leaves were met, counted for each of six runs |
| Attack with 8,000 fat starting curves | Least scale 1.000007, the thin rectangle |

**Weak points.**

- The checker and the second check are by the same model, though they share no code.
- Most leaves were met by no test curve.
- The rectangle step has very little slack, as w2 is almost the least that holds the thin rectangle.
- No interval arithmetic.

## Only numerical: what is left

- With parallel cuts the least area is near 0.10667 (`SHIFTS.md`).
- **With cuts that are not parallel it goes lower.** At θ = 87.5°, φ = 50°, z = 0.003 and a second cut at 37.5°, no bad curve was found down to area 0.10647. The conditions are then others, and the fact M must be made again for them.
