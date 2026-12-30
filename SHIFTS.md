# Two parallel cuts, by one choice of dip: area 0.107496 with no tree of cases

No mathematician has read this. The proof was found by a sub-agent (Fable). A second model read each step by hand and the checker line by line, and tested the new step with its own code. It uses the words of `TWODIPS.md`: a = 1/π, c = 1/(2π), h the support function of K on 360°, w(x) = h(x) + h(x + 180°) the width, f = w/2 − c. Angles are in degrees. A place is a turn x and a sign g.

## The result

**The shape** is that of `TWODIPS.md`, with other numbers. The strips are 0 ≤ n_0 · p ≤ a and 0 ≤ n_θ · p ≤ w2. The cuts are n_φ · p ≤ t1 and n_φ · p ≥ d2, with t1 = c(1 + α + β) + z, α = sin(θ − φ)/sin θ and β = sin φ/sin θ.

**Theorem.** For θ = 86°, φ = 51°, w2 = 0.36961, z = 0.003 and d2 = 0.025, the shape holds a congruent copy of every closed curve of length 1. Its area is **0.1074961**.

| | Along the long side | Along the short side |
|---|---|---|
| First cut | 0.120066 | 0.162680 |
| Second cut | 0.032169 | 0.043586 |

Corners: (0.318310, −0.022258), (0.318310, 0.228188), (0.156027, 0.359602), (0, 0.370513), (0, 0.032169), (0.043480, −0.003040).

This is under 0.107874 (`TWODIPS.md`) and 0.108078 (`DEPTH.md`). It is a little over 0.107474, and over 0.107046 (`TWO.md`). Those two are by trees of cases.

**The kind of proof.** There is no tree. There are five steps by hand, then a flat list of 31 tables of weights: 7 in one unknown and 24 in two. No table is under another. The tables have 3,185 rows, so it is not a short proof.

## The new idea: choose the dip by its four shifts

`TWODIPS.md` and `DEPTH.md` need separate steps for short dips. Each step gives a small loss, and some of them fail for a deep second cut. One choice of dip takes their place.

For a dip D let L_D be the integral of |f| over D, f⁺ = max(f, 0), and

  M_D = ∫_D [β f⁺(x + θ) + β f⁺(x − θ) + f⁺(x + φ) + f⁺(x − φ)] dx.

**The fact M. Some dip has M_D ≤ (2β + 2) · L_D.**

Reason: the dips do not overlap, and a shift keeps lengths. So over all dips together, each of the four shifts gives at most ∫ f⁺ over the half turn. Then Σ M_D ≤ (2β + 2) ∫ f⁺. The mean of f is 0, so ∫ f⁺ = Σ L_D. The sum of M_D − (2β + 2) L_D is at most 0, so one term is at most 0. ∎

In words: at each turn of a dip, something must block, and it blocks by a large width at one of the four shifted turns. All the dips together have only as much large width to use as they have small width. So some dip has no more than its share.

**As a linear fact.** Cut [0, s] into n = 16 equal parts of length δ, with middles m_k. A support function has h(v − t) + h(v + t) ≥ 2 cos t · h(v). So the integral of w over a part is at least 2 sin(δ/2) w(m_k). Then for any numbers 0 ≤ θ_kj ≤ 1, with j the four shifts and c_j = β, β, 1, 1:

  (2β + 2) Σ_k w(m_k) + Σ_kj θ_kj c_j w(m_k + j) ≤ κ c [(2β + 2) n + Σ_kj θ_kj c_j], κ = δ / sin(δ/2).

The number θ_kj stands for "count this part or not", because f⁺ ≥ θ f.

## The condition

As in `TWODIPS.md`: trio(x, g) = α h(x) + β h(x + gθ) + h(x + gφ + 180°), t2 = αa + β·w2 − d2, a3 = t1 − d2. One line is new. t2 > t1, so **one trio over t2 blocks both half turns by itself**. So at a turn with w(x) ≤ a where K has no copy, for each sign one of five single inequalities holds:

| Name | At the place (x, g) |
|---|---|
| T | α w(x) + β w(x + gθ) + w(x + gφ) ≥ 2·t1 |
| H | w(x + gθ) ≥ w2 |
| V | w(x + gφ) ≥ a3 |
| S | trio(x, g) ≥ t2 |
| s | trio(x + 180°, g) ≥ t2 |

"The first" at a place is the first in this order that holds. Then the ones before it fail, and these are facts too. The mirror image x → s − x swaps the two ends of a dip and the two signs. K → −K swaps S and s.

## The proof

Let K have length 1 and no copy. (A shorter K is made larger first.)

**0. There is a dip.** As in `TWODIPS.md`.

**1. Take the dip [0, s] of the fact M.**

**2a. It is longer than 1.995°.** At each turn of the dip and each sign, β f⁺(x + gθ) + f⁺(x + gφ) > m:

- T gives over z = 0.00300.
- H gives over βη = 0.01998, with η = w2/2 − c.
- V gives over a3/2 − c = 0.01717.
- S or s gives over βη − d2/2 = 0.00748, because a trio is at most α w(x) + β w(x + gθ).

So m = 0.003 and M_D ≥ 2ms. By the fact M the mean depth of the dip is at least m/(β + 1) = 0.001686. A short dip is not that deep (step S2 of `DEPTH.md`, for (K − K)/2).

**2b. It is shorter than θ.** If not, f(θ) ≤ 0 and f(φ) ≤ 0. Then none of the five can hold at (0, +), where f(0) = 0.

**3. No dip from 1.9° to 86° has the fact M.** In each table the dip gives w(0) = w(s) = a, w ≤ a at 15 turns between, and the fact M. Let c₊ be the first at (0, +) and c₋ the first at (s, −). Let r₊ be the length on which c₊ holds from the end 0, and r₋ the length on which c₋ holds from the end s.

| Tables | When | Facts |
|---|---|---|
| `E:S.` | S or s is first at an end | S first at (0, +) |
| `E:HH`, `E:TH`, `E:HV` | H is first at an end, and no S | both ends. `E:HH` for s ≥ 41° is the rectangle step of `TDIPS.md` |
| `W:TT`, `W:TV`, `W:VV` | c₊ and c₋ are T or V and hold on the whole dip | c₊ and c₋ at nine turns |
| `R:c₊bc₋`, b = H or S, eight tables | c₊ and c₋ are T or V, and the shorter one stops at x = r₊ because b takes over | c₊ on [0, x], equal at x; b at x; c₋ on [s − x, s] |
| `R:c₊bc₋/o.`, sixteen tables | the same, and b is V after T, or T after V | the same, and o = T, H, V or S is the first at the outer place (s, +) |

By the mirror image the shorter run starts at 0. So the longer one also holds over the length x, and this is one case with one more number. In the last line one more place is asked: the other sign at the far end.

The lemma of `TWODIPS.md` gives |K| > 1 in each table. That is a contradiction. ∎

## Tests

| Test | Result |
|---|---|
| `shifts.py shifts/25.txt`, rigorous between grid points, plain double precision | Accepted: 31 tables, 146,891 cells |
| `shifts_second.py shifts/25.txt`, separate code by Fable, not rigorous between points | Agrees at 26,261 points, least length 1.00063 |
| `shifts_faults.py shifts/25.txt` | 457 faults, all refused |
| The three programs above, run again on a second computer | The same result |
| The fact M, by the second model's own code on 6,000 random polygons (not kept) | True on each one. The closest is 0.00002 from the limit. 1,053 of them have more than one dip |
| The whole case list on 1,538 curves with no copy, two runs (not kept) | Every dip is in a case, and every fact is true |
| Attack with free curves | 8,000 fat starting curves, each made worse: least scale 1.000008, the thin rectangle. Fat starts of the same kind do find a curve with no copy at φ = 50°, z = 0.0035, d2 = 0.038 |

**Weak points.**

- 20 of the 31 tables were not met by any test curve. In most of them the facts have no polygon at all. They rest on the two checkers and the faults.
- The room is small where it counts: about 0.25% in `R:TVT/T.`, near s = 43°. At d2 = 0.026 there are no weights for it.
- The rectangle step has a slack of 6·10⁻⁷.
- No interval arithmetic.

## Only numerical: how far this can go

The least scale of a curve with no copy, found by making earlier bad curves worse. θ = 86°, w2 = 0.36961.

| φ | z | d2 | Area | Least scale |
|---|---|---|---|---|
| 51° | 0.0030 | 0.025 | 0.107496 | 1.0066 (this proof) |
| 49° | 0.0035 | 0.037 | 0.107022 | 1.0036 |
| 49° | 0.0035 | 0.040 | 0.106768 | 1.0006 |
| 48° | 0.0035 | 0.042 | under 0.1068 | 1.0002 |

Random starts alone miss these curves: they stop at the thin rectangle.

**Other angles.** A map of 27 shapes (θ = 84.5°, 86°, 87.5°; φ = 45°, 47°, 49°; z = 0.002, 0.0035, 0.005; w2 the least that holds the rectangles) looked for the deepest second cut with no bad curve found. The least area is 0.10667, at θ = 87.5° and φ = 49°, for z = 0.002 and 0.0035 alike. At θ = 86° it is 0.10670. These are estimates, not covers that are proved. θ = 87.5° is the end of the map, so a little less may be possible.

**Why this proof stops at about 0.10747.** In a dip of 42° to 48°, the linear program finds a curve that has no copy at the turns where something is asked, and is too short. At first this was read as a lack of questions in the middle of the dip, and five unknowns seemed to be needed. **That was wrong.** The curve is about a rectangle of 0.268 × 0.232, and it fits at a turn outside the dip, in a second dip. One question there closes the case. See `SECOND_DIP.md`, area 0.106901.
