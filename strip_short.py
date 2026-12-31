"""strip_short.py <head file> <piece file> <out>: writes each leaf with as few figures as strip.py still accepts (3, 4, 5, 6 or all), and without weights that are not needed. The file is checked again by strip.py afterwards."""
import sys; from strip import *
def short(S,F,x,s0,s1,N):
    """a leaf counts only by a ratio, so its weights are scaled to whole numbers with the greatest one 60, 250, 999, .."""
    w=[(int(i),float(v)) for i,v in (y.split(':') for y in x[3:])]; top=max(abs(v) for _,v in w); i0=2+ND-1; e=0. if N else EPS
    for z in(60,250,999,4000,20000,200000,5000000):
        W=[0.]*len(F); k=z/top; lam,mu=(float(round(float(v)*k)) for v in x[1:3])
        for i,v in w: W[i]=float(round(v*k))
        for i,t in enumerate(F):
            if t[2]=='Mp': W[i]=min(W[i],W[i0])
        row=Row(F,W,lam,mu)
        if row.bound((s0+s1)/2,0.)<1.000002: continue
        b,n=covered(row,max(0.,s0-e),s1+e,1.0000012,400)
        if n>0: return "L %d %d "%(lam,mu)+' '.join("%d:%d"%(i,v) for i,v in enumerate(W) if v)
    return None
def run(h,a,b):
    P=head(open(h).read().strip().split('\n')); S=Shape(*P); out=[]; bad=0; B=read(open(h).read()+open(a).read())[1]
    for s0,s1,L in B:
        N=s0 is None; F0=base(S,N); r0,r1=(rad(180.),)*2 if N else (rad(s0),rad(s1)); out.append('N' if N else "D %r %r"%(s0,s1)); st=[()]
        for l in L:
            q=st.pop()
            if l[0]=='B': p=tuple(map(int,l.split()[1:])); st+=[q+(p+(k,),) for k in kinds(S,q,*p)][::-1]; out.append(l); continue
            z=short(S,facts(S,F0,q),l.split(),r0,r1,N); bad+=z is None; out.append(z or l)
    open(b,'w').write('\n'.join(out)+'\n'); print(a,len(open(a).read()),'->',len(open(b).read()),'kept',bad,flush=True)
if __name__=="__main__": run(*sys.argv[1:4])
