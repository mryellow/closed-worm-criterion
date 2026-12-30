"""parallelogram.py: the one-variable conditions of PARALLELOGRAM.md for a = 1/pi, and the theorem tried on rectangles, by direct fitting that does not use the proof."""
import math,sys
pi=math.pi; a=1/pi; rad=math.radians; q=rad(45); ds=math.asin(2*a)
def b(th,d): return (math.sin(th-2*d)/(2*math.sqrt(2))-a*math.sin(th-d-q))/math.sin(q-d)
def top(th,n=400):                                       # greatest b(d) on [d_lo, d_s]: a grid, then thirds
    lo=(th-q)/2; g=[lo+(ds-lo)*i/n for i in range(n+1)]; i=max(range(n+1),key=lambda i:b(th,g[i])); u,v=g[max(0,i-1)],g[min(n,i+1)]
    for _ in range(80):
        s,t=u+(v-u)/3,v-(v-u)/3
        if b(th,s)<b(th,t): u=s
        else: v=t
    return max((b(th,d),d) for d in(u,v,g[i]))
def slack(th):                                           # of (ii), (iii), and the two conditions left of Theorem B
    B,d=top(th); s=(th-q)/2; ph=math.asin(2*math.sin(s/2)); x=(2*a-math.sin(d))/4/(math.cos(d)-math.sin(d)); y=.25-x
    assert abs(2*(x*math.cos(d)+y*math.sin(d))-a)<1e-12 and abs(2*(x*math.cos(th-d)+y*math.sin(th-d))-B)<1e-12 and x>-1e-12 and ds<th-q
    return 2*B-math.cos(th/2),(B/a-1)*s/2-(s-math.sin(s))-(2*ph-math.sin(2*ph))/4,2*y-B,math.sin(2*d)/2/(math.cos(d)+math.sin(d))-a
def need(x,y,th,n=7200):                                 # least second width that lets the rectangle 2x by 2y in: over all turns with width <= a
    w=lambda t:2*(x*abs(math.cos(t))+y*abs(math.sin(t))); f=lambda t:min(w(t+th),w(t-th)) if w(t)<=a+1e-13 else 9.
    T=[pi*i/n for i in range(n)]
    if x<=y:                                             # the ends of the turns with width <= a, where the least is often taken
        u,v=0.,pi/2
        for _ in range(60): m=(u+v)/2; u,v=(m,v) if w(m)<=a else (u,m)
        T+=[u,-u]
    return min(map(f,T))
if __name__=="__main__":
    N=8680; S=[slack(rad(85.67+(90-85.67)*i/N)) for i in range(N+1)]; low=[min(s[k] for s in S) for k in range(4)]; jump=[max(abs(S[i+1][k]-S[i][k]) for i in range(N)) for k in range(4)]
    print("85.67 to 90 degrees, %d angles. Least slack of (ii) %.5f, (iii) %.5f, 2y >= b0 %.5f, the one on d* %.5f. Greatest change from one angle to the next"%(N+1,*low)," ".join("%.1e"%x for x in jump)); bad=min(low)<=0
    for deg in(90,89,88,87,86,85.67):
        th=rad(deg); B,d=top(th); W=[(need(x,.25-x,th),x) for x in (i/2400 for i in range(0,301))]; m,x=max(W); xs=(2*a-math.sin(d))/4/(math.cos(d)-math.sin(d)); own=need(xs,.25-xs,th); bad|=m>B+1e-9 or abs(own-B)>1e-9
        print("%6.2f: b0 %.6f, area %.6f, rectangle %.4f x %.4f needs %.6f; the most that 301 rectangles need %.6f"%(deg,B,a*B/math.sin(th),2*(.25-xs),2*xs,own,m))
    sys.exit(bad)
