# One corner cut at 56.7° to 58.5°: the curve with one dip decides, exactly

No mathematician has read this. The proof is that of `DIPS.md` with the weights of `ARCS.md`, and it uses their words. Both checks are by the same model.

**The question.** `ARCS.md` finds the worst curve with one dip. It has no copy when the allowance is under z(p). Could a curve with more dips need more?

**The answer: no.** At each p of this table, a × b with one corner cut at p and the allowance z holds every closed curve of length 1 **exactly when z ≥ z(p)**. So this is the least area for a × b with that cut.

| p | z(p) | Least area | Before, in `DIPS.md` |
|---|---|---|---|
| 56.7° | 0.0066319021 | 0.109348343 | |
| **57°** | 0.0070481552 | **0.109399415** | 0.1097241 |
| 57.5° | 0.0077593632 | 0.109489570 | |
| 58° | 0.0084906315 | 0.109585623 | |
| 58.5° | 0.0092401270 | 0.109687165 | |

At 59° the allowance 0.0101 is enough (area 0.1098165), and z(59°) = 0.010006. That is 1% apart.

None of these areas is a record. What is new is that the third curve is known at angles where it is not a polygon: circle arcs of radius t/C and t/S, a few straight sides and six corners.

## The proof

Let K have a centre and length 1, and no copy at z = z(p). Take its dips, as in `DIPS.md`.

1. **Short dips** pay for themselves, by hand, up to 22° to 26°.
2. **A dip from sa to sb,** about 61° to 63.5°. Take the weights of `ARCS.md` for a dip of just this length: the density M/S from −e₁ to −e₂, M/C from −e₃ to 0, the point weight λ₀ at the first turn, and ν₀ at both ends. The lemma there needs Ψ ≤ 2M. Then the allowance is under z_σ, the value for this dip, and **z(p) is the greatest z_σ**. That is a contradiction. No margin is needed.
3. **Every other long dip:** tables, with T asked at 49 turns. Here there is room.
4. **Long curves:** table B of `DIPS.md`.

Nothing is asked about how many dips there are. So more dips do not help a curve. ∎

**Why the weights serve more dips than the curve.** The curve for a dip needs m₀ ≥ 0, and at 57° that is so from 62.26° only. The weights do not need m₀ at all. And f = 0 at both ends of a dip, so ν₀ may have any sign. They need only M, λ₀ > 0 and e₁ > e₂ > e₃ > 0. At 57° that holds from under 61° to 63.7°. This is what lets steps 2 and 3 meet.

**Ψ ≤ 2M.** Between its breaks Ψ = K + A cos n + B sin n, where K comes from the densities.

- On the two arcs Ψ = 2M, by the equations of `ARCS.md`.
- On a piece beside an arc, Ψ goes on with the value 2M and the slope 0. So it is K + (2M − K) cos(distance to the arc), with K < 2M. That is at most 2M.
- On all other pieces Ψ is under 2M by 0.005 or more. This is checked at dips 0.002° apart. From one to the next it changes by at most 5·10⁻⁶.

## What is proved, and how

| Step | Kind |
|---|---|
| The set-up, short dips, very long dips | By hand, in `DIPS.md` |
| The lemma and the closed forms | By hand, in `ARCS.md` |
| Ψ ≤ 2M on the arcs and beside them | By hand |
| Ψ ≤ 2M elsewhere | On a grid in one unknown, with a gap over 1,000 times the change from step to step |
| The tables | Computer, rigorous between grid points. Plain double precision, margin 10⁻⁶ |
| Under z(p) the curve has no copy | `seven.py`, from integrals at many turns, to 3·10⁻¹⁵. Numerical |

## Where it stops

- **Under about 56.6° short dips set the limit.** At 56° and z just over z(p) they pay only up to 20.7°, and a dip of 21° to 23° still allows a length under 1 (0.9974). A rule for two dips at once is needed there.
- **At 59°** the second arc is nearly gone (e₁ = e₂ at a dip of 64.0°, and the best dip is 63.94°). The tables have no room just after that. The weights for e₁ = e₂ are not worked out.

## Tests

| Test | Result |
|---|---|
| `exact.py exact/*.txt` | All five accepted |
| `onedip.py onedip/59.txt` | Accepted |
| `onedip_second.py exact/*.txt onedip/59.txt`: separate code at points of the unknown. The densities are taken as sums over 1,500 turns, and the length comes from the lemma of `ARGUMENT.md` | Agrees. At z(p) the least length over the closed-form dips is 1, to 10⁻⁶ |
| `onedip_faults.py exact/*.txt onedip/59.txt` | 381 planted, all refused |

## What can be used again

- **Closed forms where there is no room, tables where there is.** The weights of the worst curve serve a whole stretch of dips around the worst one.
- `onedip.py` halves a part only where the room is small. It is as rigorous as equal parts, and far faster.

## Not done

- All p from 56.7° to 58.5° at once. Each p has its own table.
- 58.5° to 59.15°, and under 56.7°.
- Tilted sides, where the smaller covers are.
- A check by a second model.
