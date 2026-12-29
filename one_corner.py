"""One cut corner. Box a x h centred at 0, S's rectangle a x b with the box at its bottom, the cut u.x > C at the top right.
A curve that fails in all four mirror images has a mean over them with the same length, both mirror lines, and a point P with u.P > C(h).
It passes A = (a/2, 0) and B = (0, h/2), so its length is over 4 min(|AP| + |PB|) on the line = 4 |A - B'|, B' the image of B in the line."""
import math
pi=math.pi
def least(a,b,s,t,h):
    n=math.hypot(1/s,1/t); u=(1/s/n,1/t/n); C=u[0]*a/2+u[1]*b/2-1/n      # line through (a/2-s, b/2), (a/2, b/2-t), rectangle centred
    C+=u[1]*(b-h)/2                                                       # box at the bottom: its centre is (b-h)/2 lower
    A=(a/2,0.); B=(0.,h/2); da=C-u[0]*A[0]; db=C-u[1]*B[1]
    if da<=0 or db<=0: return 4*math.hypot(A[0]-B[0],A[1]-B[1])
    return 4*math.hypot(A[0]-B[0]-2*db*u[0],A[1]-B[1]-2*db*u[1])
def worst(a,b,s,t):
    H=min(b,math.sqrt(max(0,.25-a*a))); return min(least(a,b,s,t,H*k/400) for k in range(400,0,-1))
def deepest(a,b,r):                                                       # t = r s, deepest s that the rule allows
    lo,hi=0,min(a,b/r)
    for _ in range(45):
        m=(lo+hi)/2
        if worst(a,b,m,r*m)>=1: lo=m
        else: hi=m
    return lo
def corners(a,b,s,t): return [(0,0),(a,0),(a,b-t),(a-s,b),(0,b)]
if __name__=="__main__":
    best=(9,)
    for i in range(0,13):
        a=1/pi+i*.0005; b=math.sqrt(.25-a*a); top=(9,)
        for k in range(20,45):
            r=k/25; s=deepest(a,b,r); v=a*b-r*s*s/2; top=min(top,(v,a,b,s,r*s))
        if i%4==0: print("short side %.5f least area %.7f"%(a,top[0]))
        best=min(best,top)
    a=1/pi; b=math.sqrt(.25-a*a); lo,hi=best[4]/best[3]-.05,best[4]/best[3]+.05
    f=lambda r:(lambda s:a*b-r*s*s/2)(deepest(a,b,r))
    for _ in range(40):
        p,q=lo+(hi-lo)/3,hi-(hi-lo)/3
        if f(p)<f(q): hi=q
        else: lo=p
    r=(lo+hi)/2; s=deepest(a,b,r); print("best at 1/pi: area %.9f cut %.7f x %.7f"%(f(r),s,r*s))
    print("length forced, box height h/H = 1, .99, .9, .5:",*["%.6f"%least(a,b,s,r*s,b*k) for k in(1,.99,.9,.5)])
