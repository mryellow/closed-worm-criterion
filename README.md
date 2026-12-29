# closed-worm-criterion

Which convex shapes hold every closed curve of length 1? One argument for all curves at once, in place of a search. A variant of Moser's worm problem.

**The goal** is a method, not a bound: one argument that decides, for a whole family of shapes, which of them hold a congruent copy of every closed curve of length 1. It gives an exact condition, and it does not search over curves or over shapes.
Given such a condition, the smallest shape of the family is ordinary calculus. The far end of this is Moser's worm problem for closed curves: the smallest convex shape of any kind.

**Where it stands (2026-12-30).** There is an exact condition for a rectangle 1/π wide with one corner cut at 45°: the circle and the doubled segment fit. The proof is `ARGUMENT.md`: a mean over all angles covers every curve
no longer than the rectangle, and 20 cases, checked in exact fractions, cover the longer ones. No mathematician has read it. At other angles of the cut the condition seems to fail, and another curve decides.

| Shape | Exact condition | Least area |
|---|---|---|
| Triangle (Eggleston 1957) | the circle fits | 0.13162 |
| Rectangle (Schaer and Wetzel 1972) | the circle and the segment fit | 0.12274 |
| Rectangle 1/π wide, one corner cut at 45° (here) | the circle and the segment fit | **0.109855** |
| One corner cut at 45°, Füredi and Wetzel 2011 | enough, not exact | 0.112242 |
| Two corners cut, Wichiramala 2018 | enough, numerical | 0.110230 |

The sister project `closed-worm-cover` works on bounds by computer. It has a smaller cover, 0.107751, not published, by millions of cases. So the shape here is not the best of all.

## What others have done

Read in full or in the part named:

- [Füredi and Wetzel 2011](https://old.renyi.hu/~furedi/PUBS3/furedi_212_wetzel_closed-curve_covers.pdf) cut one corner at 45° by an argument at one angle. Their legs, 0.289764 for length 2, are 0.144882 for length 1. That is the limit of `one_corner.py`. An ellipse arc brings the area to 0.112126.
- [Wichiramala 2018](https://arxiv.org/abs/1801.08405) cuts the opposite corner too, with numerical cases.
- [Grechuk 2019](https://arxiv.org/abs/1905.00333) cites Eggleston 1957 for: a triangle holds all closed unit curves if and only if it holds the circle.
- [Bezdek and Connelly 1989](https://pi.math.cornell.edu/~connelly/pdf/10.2307_2324841.pdf), [Balitskiy, Mitrofanov and Polyanskii 2026](https://arxiv.org/abs/2603.12495) and [Deng 2026](https://arxiv.org/abs/2611.00569) treat shifts alone. The inequality that a curve without a copy is long is established there.

Not found: a longer cut than 0.144882, a cover under 0.110230, or a mean over four directions. **Not read:** Chakerian and Klamkin 1973, Schaer and Wetzel 1972, and Eggleston 1957. So "new" is not claimed.

## Open

1. Which curve decides when the cut is not at 45°? If it has a clean form, the mean may extend to other angles.
2. A second corner cut. A cut at both ends has two conditions that a half turn swaps, so step 1 of the argument changes.
3. That nothing smaller works, over all convex shapes. There is no method for this yet.

## What happened

1. **The first rule is known, and not exact.** "Turn until the width is a" gives 0.112216 at best (`one_corner.py`), and so do the published proofs. A curve can be worst at just that angle.
2. **What replaced it:** the mean over all angles, four directions at a time. It needs the weights of a 45° cut.
3. **The long curves** first had a patchwork of cases on a grid. It came from a misread table: the bad values were for curves longer than b across a box only a wide, and there are none. It is gone.

| Check | Result |
|---|---|
| Step 2 on random numbers, `checks.py` | The least sum is positive. With a planted wrong weight it is negative |
| The 20 cases, `certificate.py check cases.txt` | Accepted, least length 1.002420 |
| Planted faults, `faults.py` | All 10 refused. The lemma holds on 20,000 random curves, with least ratio 1.000000 |
| Attack, 1,400 starts with 16 to 48 corners, `attack` | Least scale 1.00016. With legs 0.1625 it is 0.9967. Step 1 holds to 1e-15 |

**Other angles, numerical** (`slope`, 260 starts each, legs so that the cut touches the circle):

| Angle | Area | Least scale found |
|---|---|---|
| 38° | 0.111229 | 0.99888 |
| 41° | 0.110625 | 0.99984 |
| 43° | 0.110236 | 1.00031 |
| 45° | 0.109855 | 1.00025 |
| 47° | 0.109481 | 0.99992 |
| 50° | 0.108930 | 0.99904 |
| 60° | 0.107059 | 0.97476 |

A scale under 1 is a curve that does not fit. So away from 45° another curve decides, and the circle and the segment are not enough. Near 45° this is not settled.

**A fault in a test.** An earlier search said that legs 12% longer than the first rule's still held every curve. The circle does not fit there. That search had only curves with few corners.

## How to run

```bash
python3 checks.py && python3 certificate.py check cases.txt && python3 faults.py     # the proof's checks, seconds
cd search && cargo build --release; A="0.318309886184 0.385588921448"; L=0.160509842427
OUT=/tmp/raw target/release/slices 1.002 5 $A $L 4 34 90 && python3 ../certificate.py make /tmp/raw ../cases.txt      # writes the cases again
target/release/attack $A $L 700 1 2; target/release/slope $A 0.18141 260 1 4 0.15222
```
