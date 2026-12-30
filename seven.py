"""seven.py [p deg ...] | seven.py <p deg> dip <dip deg>: ARCS.md, "The seven numbers, solved". Needs only Python.

The worst curve with one dip for the cut of DIPS.md, from closed forms in two numbers: t = c(1 + C + S) + z and the half dip sg.
numbers() gives the curve. half_length() must be 1/2, and that gives t for each dip. z(p) is the greatest t over the dips with
m0 >= 0. weights() gives the weights that prove that the curve is the best for its dip.

check() does not use the closed forms. It builds the curve and the weights as measures, and takes T, f and Psi from integrals.
Double precision. Numerical: nothing here is a proof."""
import sys, math
pi = math.pi; a = 1/pi; c = 1/(2*pi); b = math.sqrt(.25 - 1/pi**2)
sin, cos, tan, atan, atan2, sqrt, rad, deg = math.sin, math.cos, math.tan, math.atan, math.atan2, math.sqrt, math.radians, math.degrees

# ---- the closed forms
def numbers(p, t, sg):
    """The curve for t and the half dip sg, or None if there is none. A and V: the corner P3 of K is the point (V, A)."""
    C, S = cos(p), sin(p); det = sin(sg)*cos(p - sg) - S*cos(sg)**2
    A = (c*cos(p - sg) - t/2*cos(sg))/det; V = (t/2*sin(sg) - c*S*cos(sg))/det      # f = 0 and T = z at the first turn of the dip
    m0 = 2*(A - V*tan(p)); g = S*V/t; q = tan(p - pi/4); dis = (1 + g*g)**2 - 4*(1 - q*q)*g*g
    if dis < 0 or V <= 0: return None
    u = ((1 + g*g) - sqrt(dis))/(2*(1 - q*q))                                         # sin^2 of (e2 + e3)/2
    if not 0 < u < 1: return None
    eb = math.asin(sqrt(u)); dl = atan(q*tan(eb)); e2, e3 = eb + dl, eb - dl; k = t*tan(dl); m3, m2 = k/C, k/S
    X, Y, R2 = 2*A + 2*V/tan(p), 2*V, t/S; m1sq = X*X + Y*Y - R2*R2
    if m1sq < 0: return None
    m1 = sqrt(m1sq); e1 = atan2(Y, X) - atan2(m1, R2)
    return dict(p=p, t=t, sg=sg, z=t - c*(1 + C + S), A=A, V=V, e1=e1, e2=e2, e3=e3, m0=m0, m1=m1, m2=m2, m3=m3)
def half_length(N): t, p = N['t'], N['p']; return 2*N['e3']*t/cos(p) + 2*(N['e1'] - N['e2'])*t/sin(p) + N['m0'] + 2*(N['m1'] + N['m2'] + N['m3'])
def curve(p, sg):
    """The curve of length 1 with the half dip sg: t from half_length = 1/2. A scan for a change of sign, then halving."""
    C, S = cos(p), sin(p); F = lambda t: (lambda N: None if N is None else half_length(N) - .5)(numbers(p, t, sg))
    br = bracket(F, c*(1 + C + S) - .01, c*(1 + C + S) + .03, .0005)
    return numbers(p, bisect(F, *br), sg) if br else None
def weights(N):
    """The weights M, l0, v0 from three linear equations, the z that they give, and the slope of z by the dip end x0 = -sg."""
    p, sg, e1, e2, e3, A, V = N['p'], N['sg'], N['e1'], N['e2'], N['e3'], N['A'], N['V']; C, S = cos(p), sin(p)
    B3 = 2*sin(p - e1)/S - cos(e2) - tan(p)*(1 - cos(e3)); B4 = e3/C + (e1 - e2)/S
    # 2S cos(sg) l0 + sin(sg) v0 = M (1 - 2 sin e1);  2 cos(p - sg) l0 + cos(sg) v0 = M B3;  l0 + B4 M = 1/2
    a1, b1, c1 = 2*S*cos(sg), sin(sg), 1 - 2*sin(e1); a2, b2, c2 = 2*cos(p - sg), cos(sg), B3
    # with l0 = 1/2 - B4 M:  M (c1 + a1 B4) - b1 v0 = a1/2;  M (c2 + a2 B4) - b2 v0 = a2/2
    d = (c1 + a1*B4)*(-b2) + b1*(c2 + a2*B4); M = (a1/2*(-b2) + b1*a2/2)/d; v0 = ((c1 + a1*B4)*a2/2 - (c2 + a2*B4)*a1/2)/d; l0 = .5 - B4*M
    df = -A*cos(sg) + V*sin(sg); dG = 2*(S*A*sin(sg) - V*sin(p - sg))
    return dict(M=M, l0=l0, v0=v0, zdual=M/2 - c*(1 + C + S) - 2*c*v0, slope=v0*df + l0*dG)
def bisect(F, lo, hi, n=200):
    flo = F(lo)
    for _ in range(n):
        mid = (lo + hi)/2; fm = F(mid)
        if mid in (lo, hi): break
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return (lo + hi)/2
def bracket(F, lo, hi, step):
    """The first step from lo to hi where F changes sign. F may be None."""
    x, fx = lo, F(lo)
    while x < hi:
        y = x + step; fy = F(y)
        if fx is not None and fy is not None and (fx > 0) != (fy > 0): return x, y
        x, fx = y, fy
    return None
def worst(p):
    """The curve with the greatest z over all dips: form 'B' where z is level in the dip, or form 'K' where m0 = 0."""
    slope = lambda sg: (lambda N: None if N is None else weights(N)['slope'])(curve(p, sg))
    br = bracket(slope, rad(26), rad(36), rad(.25))
    if br:
        N = curve(p, bisect(slope, *br))
        if N['m0'] >= 0: return 'B', N
    m0 = lambda sg: (lambda N: None if N is None else N['m0'])(curve(p, sg))
    br = bracket(m0, rad(26), rad(36), rad(.25)); return ('K', curve(p, bisect(m0, *br))) if br else (None, None)
def area(p, z):
    """The area of a x b with the corner cut at p, the cut z less deep than the circle allows."""
    C, S = cos(p), sin(p); D = C*a + S*b - c*(1 + C + S) - z; return a*b - D*D/(2*S*C)

# ---- the check, from integrals and not from the closed forms
def I0(u):
    k = math.floor(u/pi); return 2*k + 1 - cos(u - k*pi)                              # the integral of |sin| from 0 to u
class Meas:
    """A measure on angles: stretches (from, to, density) and point masses (at, mass). val(v) is the integral of |sin(v - n)|."""
    def __init__(s, st, pt): s.st, s.pt = st, pt
    def val(s, v): return sum(R*(I0(v - x) - I0(v - y)) for x, y, R in s.st) + sum(m*abs(sin(v - n)) for n, m in s.pt)
    def mass(s): return sum(R*(y - x) for x, y, R in s.st) + sum(m for n, m in s.pt)
def build(N, W):
    p, t, sg, e1, e2, e3 = N['p'], N['t'], N['sg'], N['e1'], N['e2'], N['e3']; C, S = cos(p), sin(p); q = pi/2
    mu = Meas([(-e3, e3, t/C), (q - e1, q - e2, t/S), (-q + e2, -q + e1, t/S)],       # the radius of curvature of K, by the normal
              [(0, N['m0']), (e3, N['m3']), (-e3, N['m3']), (q - e1, N['m1']), (-q + e1, N['m1']), (q - e2, N['m2']), (-q + e2, N['m2'])])
    lam = Meas([(-e1, -e2, W['M']/S), (-e3, 0, W['M']/C)], [(-sg, W['l0'])])            # the weights of T with +, by the turn
    h = lambda v: mu.val(v)/2; G = lambda x: C*h(x) + S*h(x + q) + h(x + p) - t        # G = T with + minus z
    Pp = lambda n: C*lam.val(n) + S*lam.val(n - q) + lam.val(n - p)
    Psi = lambda n: Pp(n) + Pp(-n) + W['v0']*(abs(sin(-sg - n)) + abs(sin(-sg + n)))     # must be at most 2M, with = where K has length
    return mu, lam, h, G, Psi
def check(N, W, n=20000):
    """The worst value of each condition, on n points each. Every entry must be 0 or over, to rounding."""
    mu, lam, h, G, Psi = build(N, W); sg, M = N['sg'], W['M']; out = {}
    out['length'] = -abs(mu.mass() - .5); out['weights add to 1'] = -abs(2*lam.mass() - 1)
    out['T >= z in the dip'] = min(min(G(x), G(-x)) for x in (-sg + 2*sg*i/n for i in range(n + 1)))
    out['f <= 0 in the dip'] = -max(h(-sg + 2*sg*i/n) - c for i in range(n + 1))
    out['f >= 0 off the dip'] = min(h(sg + (pi - 2*sg)*i/n) - c for i in range(n + 1))
    out['no width over b'] = b/2 - max(h(pi*i/n) for i in range(n))
    out['Psi <= 2M'] = min(2*M - Psi(pi*i/n) for i in range(n))
    tight = [-N['e1'] + (N['e1'] - N['e2'])*i/50 for i in range(51)] + [-N['e3']*i/50 for i in range(51)] + [-sg]
    out['T = z where the weights are'] = -max(abs(G(x)) for x in tight)
    arcs = [N['e3']*i/50 for i in range(51)] + [pi/2 - N['e1'] + (N['e1'] - N['e2'])*i/50 for i in range(51)]
    out['Psi = 2M where K has length'] = -max(abs(Psi(v) - 2*M) for v in arcs)
    out['the two z agree'] = -abs(W['zdual'] - N['z'])
    out['numbers and weights >= 0'] = min(N['m0'], N['m1'], N['m2'], N['m3'], N['e3'], N['e2'] - N['e3'], N['e1'] - N['e2'], W['M'], W['l0'], W['v0'])
    return out
def line(form, N, W):
    return "%s  p %6.3f  z %.8f  dip %8.4f  e1 %7.4f e2 %7.4f e3 %7.4f  m0 %.6f m1 %.6f m2 %.6f m3 %.6f  M %.5f l0 %.5f v0 %.5f  area %.6f" % (
        form, deg(N['p']), N['z'], 2*deg(N['sg']), deg(N['e1']), deg(N['e2']), deg(N['e3']), N['m0'], N['m1'], N['m2'], N['m3'], W['M'], W['l0'], W['v0'], area(N['p'], N['z']))
def report(form, N):
    W = weights(N); print(line(form, N, W)); ck = check(N, W); bad = min(ck.values())
    print("      slope of z by the dip end %.2e. Worst of %d conditions: %.1e (%s)" % (W['slope'], len(ck), bad, min(ck, key=ck.get)))
    return bad
if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == 'dip':
        p = rad(float(sys.argv[1])); N = curve(p, rad(float(sys.argv[3]))/2)
        if N is None: raise SystemExit("no curve of this form")
        report('fixed dip', N); sys.exit()
    ps = [float(v) for v in sys.argv[1:]]
    if not ps:
        f1 = lambda pd: (lambda F, N: N['m0'] if F == 'B' else -1.)(*worst(rad(pd)))        # form B begins where its m0 is 0
        slope = lambda p: (lambda sg: (lambda N: None if N is None else weights(N)['slope'])(curve(p, sg)))
        def m0B(pd):
            p = rad(pd); return curve(p, bisect(slope(p), *bracket(slope(p), rad(26), rad(36), rad(.25))))['m0']
        pc = bisect(m0B, 56, 57); print("m0 = 0 in the form B at p = %.6f: K below, B above" % pc)
        gap = lambda pd: (lambda F, N: N['e1'] - N['e2'])(*worst(rad(pd))); pd_ = bisect(gap, 58.5, 59.5); print("e1 = e2 at p = %.6f: the second arc is gone" % pd_)
        v0 = lambda pd: (lambda F, N: weights(N)['v0'])(*worst(rad(pd))); pa = bisect(v0, 54, 55.5); print("v0 = 0 in the form K at p = %.6f: another form below" % pa)
        ps = [pa, 55, 55.5, 56, pc, 56.5, 57, 57.5, 58, 58.5, 59, pd_]
    worst_all = 0.
    for pd in ps:
        form, N = worst(rad(pd))
        if N is None: print("p %g: no curve of these forms" % pd); continue
        worst_all = min(worst_all, report(form, N))
    print("the worst condition of all: %.1e" % worst_all)
