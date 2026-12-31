# closed-worm-criterion

Which convex shapes hold every closed curve of length 1? One argument for all curves at once, in place of a search. A variant of Moser's worm problem.

**The goal** is a method, not a bound: one argument that decides, for a whole family of shapes, which of them hold a congruent copy of every closed curve of length 1. It gives an exact condition, and it does not search over curves or over shapes.
Given such a condition, the smallest shape of the family is ordinary calculus. The far end of this is Moser's worm problem for closed curves: the smallest convex shape of any kind.

**Where it stands (2026-12-31).** There is an exact condition for a rectangle 1/π wide with one corner cut at 45°: the circle and the doubled segment fit. The proof is `ARGUMENT.md`: a mean over all angles covers every curve
no longer than the rectangle, and three short inequalities cover the longer ones. It needs no list of cases and no computer. An earlier list of 20 cases is kept as a second check. It is the least area for one corner cut at 45° and any width.
**At nearly every other angle the condition fails** (`ANGLES.md`): a circle with a small ripple is shorter and still does not fit. The exceptions are 90° over an even number, and there it is exact, for every even number (`EVEN.md`, `LONG.md`). **So for a cut angle under 70.2° the question has a full answer.** For the angles other than 45° one step is a table of 17 sets of weights, checked by computer.
**An exact condition for parallelograms, with no tree of cases** (`PARALLELOGRAM.md`): with a strip 1/π wide and an angle from 85.67° to 90°, the circle and the rectangles of perimeter 1 decide. The idea is to follow one dip of the curve's width, where the reason that it does not fit cannot change.
**A law for the curve that decides** (`ARCS.md`): where the cut blocks a curve with no room to spare over a stretch of turns, the radius of curvature of the curve is fixed by the cut. This step is by hand. By numbers, the worst curves with one dip at cuts of 53° to 60° are made of circle arcs of two known radii, corners and a few straight sides. **For cuts from 54.81° to 59.15° that curve is solved:** its seven numbers are closed forms in two unknowns, and the allowance z(p) that it forces is the greatest value of a function of one unknown (`seven.py`, no grid). At 56° no cover of the kind of `DIPS.md` has an area under 0.109238, and `DIPS.md` proves 0.109528. No new cover comes from it. **At 56.7°, 57°, 57.5°, 58° and 58.5° that curve does decide, exactly** (`ONEDIP.md`): z(p) is enough for curves with any number of dips. At 57° the least area is 0.1093994.
**Two opposite corners cut at 45°: the third curve is the square** (`SQUARE.md`). For a rectangle 1/π wide, the circle, the segment and the square of side 1/4 decide, and the least area is exactly **0.1081828**. The idea is to take the mean of a curve and its quarter turn. Then one turn is enough. With a third cut the segment no longer fits in this rectangle, and by numbers a longer rectangle costs more than the cut takes away.

![Eight convex shapes that hold every closed curve of length 1. Nothing cut 0.12274, one corner at 45° 0.109855, two corners at 45° 0.108183, sides at 86° with one corner cut 0.108078, two parallel cuts 0.107496, two cuts not parallel 0.107046, sides at 87.5° with two deeper parallel cuts 0.106901, and a hexagon with only one pair of parallel sides 0.106421.](figures/covers.svg)

*Eight of the shapes, all to one scale. Orange is what is cut away from the rectangle or the parallelogram.*

**Smaller covers.** 0.107474 (`TWO.md`): a parallelogram of 85° with two corners cut (0.107287 with a deeper cut and three times the cases). With cuts that are not parallel, 0.107046, by 72,811 cases. 0.107995 (`TILT.md`): a parallelogram with an angle of 85° and one corner cut. **0.109528 (`DIPS.md`): one corner cut at 56°, by a reason and not a tree of cases.** A short dip of the width pays for itself, and a long one makes the curve too long. That is three closed forms and two checks in one unknown. **With sides tilted to 86° the same idea gives 0.108437** (`TDIPS.md`), still with no tree of cases: ten tables in one unknown. A better step for short dips brings one cut to **0.108078** (`DEPTH.md`). A second, parallel cut brings it to 0.107874 (`TWODIPS.md`), again with no tree, but with larger tables. One better choice of dip then brings it to 0.107496 (`SHIFTS.md`). **With one more question, at a turn outside that dip, it goes to 0.106901** (`SECOND_DIP.md`). That one needs short trees of cases again, 18,338 in all. **The least so far is 0.1064208** (`STRIP.md`): a hexagon with only one pair of parallel sides, by one method for any polygon with two parallel sides, and 599,687 cases. The same method gives 0.1065942 with 231,476 cases. 0.108927 (`COVER.md`): one corner cut at 52.76°, a little less deep than the circle allows. The mean is not enough there, but the mean and convexity are. No mathematician has read any of these arguments.

| Shape | Exact condition | Least area |
|---|---|---|
| Triangle (Eggleston 1957) | the circle fits | 0.13162 |
| Rectangle (Schaer and Wetzel 1972) | the circle and the segment fit | 0.12274 |
| Parallelogram 1/π wide, 85.67° to 90° (here, `PARALLELOGRAM.md`) | the circle and the rectangles fit | 0.117737 |
| Rectangle 1/π wide, one corner cut at 45° (here) | the circle and the segment fit | **0.109855** |
| Rectangle 1/π wide, two opposite corners cut at 45° (here, `SQUARE.md`) | the circle, the segment and the square fit | **0.108183** |
| One corner cut at 57°, and at four more angles to 58.5° (here, `ONEDIP.md`), no tree of cases | the allowance is z(p) or more: the curve of `ARCS.md` fits | 0.109399 |
| One corner cut at 56° (here, `DIPS.md`), no tree of cases | enough, not exact | 0.109528 |
| One corner cut at 52.76° (here, `COVER.md`) | enough, not exact | 0.108927 |
| Parallelogram of 86°, one corner cut (here, `TDIPS.md`), no tree of cases | enough, not exact | 0.108437 |
| The same, with a better step for short dips (here, `DEPTH.md`), no tree of cases | enough, not exact | 0.108078 |
| Parallelogram of 86°, two parallel cuts (here, `TWODIPS.md`), no tree of cases | enough, not exact | 0.107874 |
| The same, with a better choice of dip (here, `SHIFTS.md`), no tree of cases | enough, not exact | **0.107496** |
| Parallelogram of 85°, one corner cut (here, `TILT.md`) | enough, not exact | 0.107995 |
| Parallelogram of 85°, two parallel cuts (here, `TWO.md`) | enough, not exact | 0.107474 |
| The same, cuts not parallel (here, `TWO.md`) | enough, not exact | 0.107046 |
| Parallelogram of 87.5°, two parallel cuts (here, `SECOND_DIP.md`), short trees of cases | enough, not exact | 0.106901 |
| Hexagon with two cuts not parallel (here, `STRIP.md`), 231,476 cases | enough, not exact | 0.1065942 |
| Hexagon with one pair of parallel sides (here, `STRIP.md`), 599,687 cases | enough, not exact | **0.1064208** |
| One corner cut at 45°, Füredi and Wetzel 2011 | enough, not exact | 0.112242 |
| Two corners cut, Wichiramala 2018 | enough, numerical | 0.110230 |

The sister project [`closed-worm-cover`](https://github.com/mryellow/closed-worm-cover) works on bounds by computer. **Two covers that come from this repo are proved there in Lean:** one of area less than 0.1075, from the hexagon and the 6,750 cases of `TWO.md`, and one of area less than 0.107, from the first hexagon of `STRIP.md`, made a little larger, with a tree of cases of its own. It also proves in Lean that every convex cover has area more than 0.1004. The smaller covers here, down to 0.1064208, are checked by programs in floating point and are not proved in Lean. The sister project's estimates go down to about 0.1056, so the shape here is not the best of all.

## The idea in five pictures

![The shape of area 0.107496 with the circle, the doubled segment, a thin rectangle and a fat parallelogram inside it](figures/curves.svg)

*Each of these four curves is 1 long, and the shape of `SHIFTS.md` holds each one. Turning and mirroring are allowed. The circle and the thin rectangle touch it with no room to spare.*

![The width of a curve that does not fit, as it turns, and what stops it in the dip](figures/dip.svg)

*Why a curve that does not fit is too long. Outside the dip the curve is wider than the strip 1/π. In the dip it is narrow enough, so something else must stop it at every turn, as it is and mirrored. For a curve 1 long the grey and the orange area are equal.
There is not enough grey to block the whole dip. This parallelogram manages it, but only at 1.0066 or longer.*

![A rectangle that is stopped all through the first dip of its width, and fits in the second dip](figures/second_dip.svg)

*Why one dip is not always enough. This rectangle is 1 long, and in the shape of `SECOND_DIP.md` the cuts stop it all through its first dip. But it has a second dip, and there it fits. The proof of 0.107496 only looked in one dip and got stuck near such curves. With questions outside that dip, the area went to 0.106901.*

![The worst curve with one dip for a cut at 56°: its arcs, sides and corners, and the curve in the shape at the turns where three lines hold it at once](figures/arcs.svg)

*How far one cut can go. This curve is 1 long. It is made of circle arcs, short straight sides and six corners (`ARCS.md`). The shape is the rectangle with one corner cut at 56°, and the cut is as far in as this curve allows. Three lines hold the curve at once: an arc lies on one side, and two corners lie on the other side and on the cut. As the curve turns, the arc rolls and the corners slide, and there is still no room. The grey outlines are the first and the last turn of each stretch. Only a circle arc of one radius can do that, and the cut fixes the radius. Move the cut in by any amount and this curve has no copy. So at 56° no cover of this kind is under 0.109238, and `DIPS.md` proves 0.109528.*

![The shape of area 0.108183 with the circle, the segment and the square of side 1/4 inside it. The square touches both long sides and both cuts](figures/square.svg)

*The third curve can be a simple one. These three curves decide for a rectangle 1/π wide with two opposite corners cut at 45° (`SQUARE.md`). The circle sets the width, and the segment sets the height. The square touches both long sides and both cuts at the same turn, so neither cut can go deeper. This shape holds the three, so it holds every closed curve of length 1.*

## What others have done

Read in full or in the part named:

- [Füredi and Wetzel 2011](https://old.renyi.hu/~furedi/PUBS3/furedi_212_wetzel_closed-curve_covers.pdf) cut one corner at 45° by an argument at one angle. Their legs, 0.289764 for length 2, are 0.144882 for length 1. That is the limit of `one_corner.py`. An ellipse arc brings the area to 0.112126.
- [Wichiramala 2018](https://arxiv.org/abs/1801.08405) cuts the opposite corner too, with numerical cases.
- [Grechuk 2019](https://arxiv.org/abs/1905.00333) cites Eggleston 1957 for: a triangle holds all closed unit curves if and only if it holds the circle.
- [Bezdek and Connelly 1989](https://pi.math.cornell.edu/~connelly/pdf/10.2307_2324841.pdf), [Balitskiy, Mitrofanov and Polyanskii 2026](https://arxiv.org/abs/2603.12495) and [Deng 2026](https://arxiv.org/abs/2611.00569) treat shifts alone. The inequality that a curve without a copy is long is established there.

- [Keller 2026](https://arxiv.org/abs/2609.21968), read in part: open arcs. A tree of cases with weighted support inequalities, the same kind of proof as `TILT.md` and `TWO.md`.

Not found: a longer cut than 0.144882, a cover under 0.110230, or a mean over four directions. **Not read:** Chakerian and Klamkin 1973, Schaer and Wetzel 1972, and Eggleston 1957. So "new" is not claimed.

## Open

1. Which curves decide at the other cut angles?
   At 45° with two opposite cuts it is the square (`SQUARE.md`). For one cut at 56.7° to 58.5° it is the curve with one dip, at the five angles tried (`ONEDIP.md`). At most other angles a third curve is needed and not known. The first ripple that works depends on p/90° as a fraction, so one curve for all angles is not to be expected.
   For cuts of 53° to 60°, `ARCS.md` gives the form of that curve, by numbers: circle arcs of radius t/C and t/S and a few straight sides. From 54.81° to 59.15° its seven numbers are solved, and they give z(p) for one dip. Still open: all angles from 56.7° to 58.5° at once, and a rule for two dips at once under 56.6°, where short dips set the limit.
2. A shape without two pairs of parallel sides. The sister project's numbers suggest that a general pentagon can go to about 0.1067. A curve may then not be replaced by one with a centre, and the first proofs grew too fast (`TILT.md`). `STRIP.md` needs only one pair of parallel sides, and has a hexagon of 0.1064208. No shape without any parallel sides has been tried with it.
3. A reason instead of a list of cases for the covers under 0.1078. Which curves decide near the hexagons of `STRIP.md`? `DIPS.md`, `TDIPS.md`, `TWODIPS.md` and `SHIFTS.md` do it down to 0.107496. `SECOND_DIP.md` goes to 0.106901 with the same reason and short trees of cases. `PAIRS.md` shows that near these shapes the circle alone does not decide.
4. That nothing smaller works, over all convex shapes. There is no method for this yet.

## What happened

1. **The first rule is known, and not exact.** "Turn until the width is a" gives 0.112216 at best (`one_corner.py`), and so do the published proofs. A curve can be worst at just that angle.
2. **What replaced it:** the mean over all angles, four directions at a time. It needs the weights of a 45° cut.
3. **The long curves need no tree of cases.** Turn K until its height is exactly b, and on until its width is exactly a. The cut must stop it at both, and that makes it too long (`EVEN.md`). This came last, after a deeper tree at 22.5° had stalled.
4. **The long curves** first had a patchwork of cases on a grid. It came from a misread table: the bad values were for curves longer than b across a box only a wide, and there are none. It is gone.

| Check | Result |
|---|---|
| Step 2 on random numbers, `checks.py` | The least sum is positive. With a planted wrong weight it is negative |
| The 20 cases, `certificate.py check cases.txt` | Accepted, least length 1.002420 |
| Long curves, every cut angle up to 22.5°, `long.py long.txt` | Accepted, 17 sets of weights |
| The same by separate code at 29,670 points, `long_second.py long.txt .15` | Holds, least length 1.0010 |
| Planted faults, `long_faults.py long.txt` | All 26 refused |
| The older proof at seven angles, `even.py even/*.txt` | Accepted, least length 1.0001 |
| The cover 0.109528 and four more, `dips.py dips/*.txt` | Accepted, least length 1.0008 |
| The same by separate code, `dips_second.py <table>` | Agrees on all five |
| Planted faults, `dips_faults.py <table>` | All refused |
| The covers 0.108437 and 0.108500, `tdips.py tdips/*.txt` | Accepted, least length 1.0006 |
| The same by separate code, `tdips_second.py <table> .1` | Agrees on both |
| Planted faults, `tdips_faults.py <table>` | All 118 and 116 refused |
| The covers 0.108078 and 0.108140, `depth.py depth/*.txt` | Accepted |
| The same by separate code, `depth_second.py <table>` | Agrees on both |
| Planted faults, `depth_faults.py <table>` | All 212 and 248 refused |
| The cover 0.107874, `twodips.py twodips/22.txt` | Accepted, 2,324 rows |
| The same by separate code, `twodips_second.py twodips/22.txt` | Agrees at 38,516 points, least length 1.0005 |
| Planted faults, `twodips_faults.py twodips/22.txt` | All 196 refused |
| The cover 0.107496, `shifts.py shifts/25.txt` | Accepted, 31 tables, 3,185 rows |
| The same by separate code, `shifts_second.py shifts/25.txt` | Agrees at 26,261 points, least length 1.0006 |
| Planted faults, `shifts_faults.py shifts/25.txt` | All 457 refused |
| The cover 0.106901, `second_dip.py second_dip.gz` | Accepted, 18,338 leaves, 11 s |
| The same by separate code, `second_dip_second.py second_dip.gz` | Agrees at 55,014 points, least length 1.000006 |
| Planted faults, `second_dip_faults.py second_dip.gz` | All 288 refused |
| The cover 0.108927, `cover.py cover.txt` | Accepted, 386 leaves for the mean, least length 1.0003 for the long curves |
| The parallelogram's conditions and 301 rectangles, `parallelogram.py` | Hold at 8,681 angles |
| The cover 0.107474, `two.py two.gz` and `two_second.py` | Accepted, 6,750 leaves |
| Planted faults, `two_faults.py` | All refused |
| The cover 0.107995, `tilt.py tilt.gz` | Accepted, 8,292 leaves, least mean 1.0000022 |
| Planted faults, `tilt_faults.py` | All refused |
| The worst curve with one dip at cuts of 53° to 60°, `arcs.py` | Numerical. Every arc has radius t/C or t/S, to four places |
| That curve from its equations at 12 cut angles, `seven.py` | Numerical. All 11 conditions of the curve and of its weights hold, the worst by 3·10⁻¹⁵. The grid program agrees to 10⁻⁶ at six dips |
| The cover 0.1065942, `strip.py strip.xz` and `strip_second.py` | Accepted, 231,476 leaves, least length 1.000001. The second check agrees |
| Planted faults, `strip_faults.py strip.xz` | All 671 refused |
| The cover 0.1064208, `strip.py strip2.xz` and `strip_second.py` | Accepted, 599,687 leaves, least length 1.000001. The second check agrees at 1,799,033 points |
| Planted faults, `strip_faults.py strip2.xz` | All 677 refused |
| Two corners cut at 45°, `square.py` | Accepted, 33 rows and 1,041 leaves, 2 s |
| The same by separate code, and the steps by hand on 12,000 curves, `square_second.py` | Agrees |
| Planted faults, `square_faults.py` | 192 of 194 refused. The other two leave a true proof, by both programs |
| One cut at 56.7° to 58.5° with z(p) itself, `exact.py exact/*.txt`, and 59°, `onedip.py onedip/59.txt` | All six accepted |
| The same by separate code, `onedip_second.py exact/*.txt onedip/59.txt` | Agrees |
| Planted faults, `onedip_faults.py exact/*.txt onedip/59.txt` | All 381 refused |
| Planted faults, `cover_faults.py` | All 12 refused |
| Planted faults, `even_faults.py` | All 8 refused |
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

A scale under 1 is a curve that does not fit. The random starts missed the curve at 43°, where the scale found is over 1. `ANGLES.md` proves that there is one.

**The ripples of `ANGLES.md`, built from the formula** (`ripple`). At 18°, 25°, 30°, 36°, 38°, 41°, 43°, 44°, 46°, 47°, 50° and 60° the curve has no copy, by the conditions and by the fitter. At 45°, 22.5° and 15° there is no such ripple.
They are small, so the failures are too: 0.0000001 to 0.000015. The worst curves found by search are far larger (`worst`): scale 0.9929 at 30° and 0.9747 at 60°.

**A fault in a test.** An earlier search said that legs 12% longer than the first rule's still held every curve. The circle does not fit there. That search had only curves with few corners.

## How to run

```bash
python3 checks.py && python3 certificate.py check cases.txt && python3 faults.py     # the proof's checks, seconds
python3 long.py long.txt && python3 long_second.py long.txt .15 && python3 long_faults.py long.txt     # LONG.md, a minute
python3 even.py even/*.txt && python3 even_faults.py     # EVEN.md, the older proof, seconds
python3 dips.py dips/*.txt && python3 dips_second.py dips/56deep.txt && python3 dips_faults.py dips/56deep.txt     # DIPS.md, a minute
python3 tdips.py tdips/*.txt && python3 tdips_second.py tdips/57.txt .1 && python3 tdips_faults.py tdips/57.txt .02     # TDIPS.md, three minutes
python3 depth.py depth/*.txt && python3 depth_second.py depth/35.txt && python3 depth_faults.py depth/35.txt     # DEPTH.md, two minutes
python3 twodips.py twodips/22.txt && python3 twodips_second.py twodips/22.txt && python3 twodips_faults.py twodips/22.txt     # TWODIPS.md, two minutes
python3 shifts.py shifts/25.txt && python3 shifts_second.py shifts/25.txt && python3 shifts_faults.py shifts/25.txt     # SHIFTS.md, eight minutes
python3 second_dip.py second_dip.gz && python3 second_dip_second.py second_dip.gz && python3 second_dip_faults.py second_dip.gz     # SECOND_DIP.md, a minute on 6 processes
python3 cover.py cover.txt && python3 cover_faults.py     # COVER.md, seconds
python3 tilt.py tilt.gz && python3 tilt_faults.py     # TILT.md, seconds
python3 pairs.py     # PAIRS.md, half a minute, needs scipy
python3 arcs.py 56 .25 60.5 62.5     # ARCS.md, three minutes, needs scipy. Arguments: cut angle, grid, shortest and longest dip
python3 seven.py && python3 seven.py 56 dip 62 && python3 arcs.py 56 .25 62 62 ends     # ARCS.md, the seven numbers, and one dip both ways: 20 seconds and a minute
python3 square.py && python3 square_second.py && python3 square_faults.py     # SQUARE.md, half a minute
python3 exact.py exact/*.txt && python3 onedip.py onedip/59.txt && python3 onedip_second.py exact/*.txt onedip/59.txt && python3 onedip_faults.py exact/*.txt onedip/59.txt     # ONEDIP.md, two minutes
python3 strip.py strip.xz && python3 strip_second.py strip.xz && python3 strip_faults.py strip.xz     # STRIP.md, 44 minutes of one core for the first; the same with strip2.xz takes about 3 hours
python3 two.py two.gz && python3 two_second.py two.gz && python3 two_faults.py     # TWO.md, seconds
python3 figures.py     # draws the figures again, 15 seconds, needs scipy
cd search && cargo build --release; A="0.318309886184 0.385588921448"; L=0.160509842427
OUT=/tmp/raw target/release/slices 1.002 5 $A $L 4 34 90 && python3 ../certificate.py make /tmp/raw ../cases.txt      # writes the cases again
target/release/attack $A $L 700 1 2; target/release/slope $A 0.18141 260 1 4 0.15222
target/release/ripple 2880 43 50 45; target/release/worst 60 300 1 6      # corners, angles; angle, starts, seed, threads. 36, 44, 46 and 60 need more corners
```
