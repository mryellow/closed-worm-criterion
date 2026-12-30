"""arcs.py <p deg> [grid deg] [dip lo] [dip hi] [ends]: ARCS.md. The worst curve with one dip for the cut of DIPS.md, by a linear program,
and the pieces of that curve. Needs numpy and scipy. Numerical: nothing here is a proof.
With "ends", f >= 0 is asked at the two end turns of the dip too. Without it there is a gap of one step of the grid at each end,
where neither f >= 0 nor T is asked, and the program acts as if the dip were about 0.3 degrees longer (ARCS.md).

K has a centre and is a sum of segments, one for each direction of the grid. L[j] is the part of the length of K that the
segment j gives, so h(v) = sum of L[j] |cos(v - u[j])| / 4, and the sum of L is the length. The segment j makes two straight
sides with the normals u[j] + 90 and u[j] - 90, each L[j]/2 long. A run of equal L on the grid is a circle arc of radius L/(2 grid)."""
import sys, math, numpy as np
from scipy.optimize import linprog
pi = math.pi; a = 1/pi; c = 1/(2*pi); b = math.sqrt(.25 - 1/pi**2)
def setup(pdeg, grid):
    p = math.radians(pdeg); n = round(180/grid)
    return dict(p=p, C=math.cos(p), S=math.sin(p), n=n, d=pi/n, us=np.arange(n)*pi/n)
def hrows(G, vs): return np.abs(np.cos(np.asarray(vs)[:, None] - G['us'][None, :]))/4          # h(v) = row . L
def trows(G, vs, g): return G['C']*hrows(G, vs) + G['S']*hrows(G, vs + pi/2) + hrows(G, vs + g*G['p'])   # T + c(1 + C + S)
def solve(G, sdeg, ends=False):
    """The greatest z for which some K of length 1 has: T with both signs on the dip, f >= 0 off it, no width over b.
    The dip is sdeg long with its middle at the turn 0. Turns are those of the grid. With ends, f >= 0 at the end turns too."""
    us, n = G['us'], G['n']; x = (us + pi/2) % pi - pi/2; half = math.radians(sdeg)/2; din = np.abs(x) <= half + 1e-12
    off = np.abs(x) >= half - 1e-12 if ends else ~din
    A = [np.c_[-trows(G, us[din], g), np.ones(din.sum())] for g in (1, -1)]; ub = [np.full(din.sum(), -c*(1 + G['C'] + G['S']))]*2
    A += [np.c_[-hrows(G, us[off]), np.zeros(off.sum())], np.c_[hrows(G, us), np.zeros(n)]]; ub += [np.full(off.sum(), -c), np.full(n, b/2)]
    R = linprog(np.r_[np.zeros(n), -1.], A_ub=np.vstack(A), b_ub=np.concatenate(ub), A_eq=[np.r_[np.ones(n), 0.]], b_eq=[1.],
                bounds=[(0, None)]*n + [(None, None)], method="highs")
    return (R.x[-1], R.x[:-1]) if R.status == 0 else (None, None)
def best(G, lo, hi, ends=False):
    out = None
    for step in (2., .5):
        for s in np.arange(lo, hi + 1e-9, step):
            z, L = solve(G, s, ends)
            if z is not None and (out is None or z > out[0]): out = (z, s, L)
        if lo == hi: break                                           # one dip was asked for
        lo, hi = out[1] - 1.5, out[1] + 1.5
    return out
def true_z(G, L, m=36000):
    """The least T at the turns where f < -1e-9, on m turns, and the least f and the greatest h. For every smaller z, K made
    larger by 1e-8 has no copy. Off the dip f is 0 at some turns of the grid, and never under 0 between two of them."""
    xs = np.arange(m)*pi/m; H = lambda v: hrows(G, v) @ L
    f = H(xs) - c; T = np.minimum(trows(G, xs, 1) @ L, trows(G, xs, -1) @ L) - c*(1 + G['C'] + G['S'])
    return T[f < -1e-9].min(), f.min(), (f + c).max()
def runs(ok):
    """The runs of True in a list, as pairs of first and last index."""
    out = []; i = 0
    while i < len(ok):
        if ok[i]:
            j = i
            while j + 1 < len(ok) and ok[j + 1]: j += 1
            out.append((i, j)); i = j + 1
        else: i += 1
    return out
def tight(G, L, z, sdeg, g, tol=1e-8, least=3):
    """The stretches of the dip, at least three turns of the grid long, where T with the sign g is equal to z. Degrees from the middle."""
    n = G['n']; grid = 180/n; k = int(sdeg/2/grid + 1e-9); xs = np.arange(-k, k + 1)*G['d']
    T = trows(G, xs, g) @ L - c*(1 + G['C'] + G['S']) - z
    return [((i - k)*grid, (j - k)*grid) for i, j in runs(list(T < tol)) if j - i >= least - 1]
def law(G, L, z, sdeg, g):
    """On the grid the law is exact: at the middle of three tight turns, C L(x) + S L(x + 90) + L(x + g p) = 4 t tan(grid/2),
    with L read at the normal. The greatest error, as a part of the right side. This tests the program, not the law."""
    n = G['n']; grid = 180/n; t = c*(1 + G['C'] + G['S']) + z; at = lambda deg: L[round((deg - 90)/grid) % n]; worst = 0.
    for lo, hi in tight(G, L, z, sdeg, g):
        for x in np.arange(lo + grid, hi - grid/2, grid):
            worst = max(worst, abs(G['C']*at(x) + G['S']*at(x + 90) + at(x + g*math.degrees(G['p'])))/(4*t*math.tan(G['d']/2)) - 1)
    return worst
def pieces(G, L, z):
    """The arcs and the straight sides of K, by the normal in degrees from the middle of the dip, from -90 to 90."""
    n = G['n']; grid = 180/n; nrm = (np.degrees(G['us']) + 180) % 180 - 90; o = np.argsort(nrm); rho = L[o]/(2*G['d']); nrm = nrm[o]; out = []
    same = lambda x, y: x > 1e-7 and abs(x - y) < 1e-4*x
    for i in range(2, n - 2):                                        # a side inside an arc: take the arc's own part away
        if same(rho[i-1], rho[i+1]) and same(rho[i-1], rho[i-2]) and same(rho[i+1], rho[i+2]) and rho[i] > rho[i-1]*(1 + 1e-4):
            out.append(('side', nrm[i], nrm[i], (rho[i] - rho[i-1])*G['d'])); rho[i] = rho[i-1]
    i = 0
    while i < n:
        if rho[i] < 1e-7: i += 1; continue
        j = i
        while j + 1 < n and abs(rho[j + 1] - rho[i]) < 1e-4*rho[i]: j += 1
        if j - i >= 2: out.append(('arc', nrm[i], nrm[j], rho[i]))
        else:
            for k in range(i, j + 1): out.append(('side', nrm[k], nrm[k], rho[k]*G['d']))
        i = j + 1
    return sorted(out, key=lambda q: (q[1], q[0] == 'side'))
def off_ends(G, L, z, sdeg):
    """For each straight side: how far its normal is from the nearest end of a stretch where T is equal to z, turned by 0, by 90
    or by p with the sign of that T. A stretch may be one turn here. The greatest of these, in degrees."""
    pd = math.degrees(G['p']); ok = [e + sh for g in (1, -1) for r in tight(G, L, z, sdeg, g, least=1) for e in r for sh in (0, 90, g*pd)]
    far = lambda x: min(abs((x - y + 90) % 180 - 90) for y in ok)
    return max([far(x) for kind, x, _, _ in pieces(G, L, z) if kind == 'side'] or [0.])
if __name__ == "__main__":
    pdeg = float(sys.argv[1]); grid = float(sys.argv[2]) if len(sys.argv) > 2 else .5
    lo, hi = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (40., 84.)
    if abs(pdeg/grid - round(pdeg/grid)) > 1e-9 or abs(90/grid - round(90/grid)) > 1e-9: raise SystemExit("p and 90 must be whole numbers of the grid")
    G = setup(pdeg, grid); z, s, L = best(G, lo, hi, 'ends' in sys.argv[5:]); t = c*(1 + G['C'] + G['S']) + z; tz, fmin, hmax = true_z(G, L)
    print("p %g, grid %g: the best dip is %.1f long. z on the grid %.6f. On 36,000 turns the curve has no copy for z under %.6f" % (pdeg, grid, s, z, tz))
    print("least f %.5f, greatest h %.5f (b/2 = %.5f), length %.6f" % (fmin, hmax, b/2, L.sum()))
    print("t/C %.4f, t/S %.4f, t %.4f" % (t/G['C'], t/G['S'], t))
    for g, nm in ((1, '+'), (-1, '-')):
        print("T%s is equal to z from " % nm + ', '.join("%.2f to %.2f" % r for r in tight(G, L, z, s, g)) + "; the law on the grid is off by %.1e" % law(G, L, z, s, g))
    print("each straight side is within %.2f of an end of such a stretch, turned by 0, 90 or p" % off_ends(G, L, z, s))
    for kind, x, y, v in pieces(G, L, z):
        if kind == 'arc': print("  arc   %7.2f to %7.2f, radius %.4f" % (x, y, v))
        else: print("  side  %7.2f, length %.5f" % (x, v))
