"""onedip_second.py <tables>: a second check of onedip.py and exact.py by separate code, at points of the unknown, so not rigorous between them. Needs numpy. Ten seconds.
Phi is taken at 3,600 directions, the shape's area from its corners, and the short dips from the loss and the gain of a dip themselves."""
import sys,math,seven,numpy as np
A=1/math.pi; B=math.sqrt(1/4-A*A); C=A/2; U=np.arange(3600)*math.pi/3600; r=math.radians
def least(T,R): return 4*R/sum(q*np.abs(np.cos(U-v)) for v,q in T).max()
def closed(p,z,s):
    """the facts T on the two stretches, as sums over 1,500 turns each, T at the first turn and f = 0 at both ends, with the weights of seven.py, as one row for the lemma. Only the weights come from there"""
    N=seven.curve(p,s/2); W=seven.weights(N); co,si=math.cos(p),math.sin(p); t=C*(1+co+si)+z; x=[np.array([-s/2])]; w=[np.array([W['l0']])]
    for u,v,q in((-N['e1'],-N['e2'],W['M']/si),(-N['e3'],0.,W['M']/co)): n=1500; d=(v-u)/n; x.append(u+(np.arange(n)+.5)*d); w.append(np.full(n,q*d))
    x,w=np.concatenate(x),np.concatenate(w); assert w.min()>0 and x.min()>=-s/2 and x.max()<=s/2; P=np.zeros(1800); u=np.arange(1800)*math.pi/1800
    for g in(1,-1):
        for q,f in((0,co),(math.pi/2,si),(p,1.)): P+=f*(np.abs(np.cos(u[:,None]-g*(x+q)))@w)
        P+=W['v0']*np.abs(np.cos(u-g*s/2))
    return 4*(2*t*w.sum()+2*W['v0']*C)/P.max()
def one(name):
    L=[l.split() for l in open(name) if l.strip()]; p=r(float(L[0][1])); ex=len(L[0])==6; z,d0,ta=(seven.worst(p)[1]['z']-1e-9,*map(float,L[0][2:4])) if ex else map(float,L[0][2:5]); sa,sb=map(float,L[0][4:6]) if ex else (0,0); co,si=math.cos(p),math.sin(p); t=C*(1+co+si)+z
    n=np.array([co,si]); b2=B/2                             # the box has its centre at 0; the circle touches x = -C and y = -b2
    T=n@np.array([-C,-b2])+C*(1+co+si)+z; y1=(T-C*co)/si; x1=(T-b2*si)/co; P=np.array([(-C,-b2),(C,-b2),(C,y1),(x1,b2),(-C,b2)]); x,y=P.T; area=abs(x@np.roll(y,-1)-y@np.roll(x,-1))/2; assert -C<x1<C and -b2<y1<b2
    low=9.; at=2*d0; lb=9.; tb=None
    for l in L[1:]:
        u,v=float(l[1]),float(l[2])
        if l[0]=='D':
            if ex and at<u and at>=sa: at=sb
            assert u<=at+1e-9; at=v
            for s in np.r_[np.arange(u,v,.05),v]:
                s=r(s); T_=[]; R=0.
                for a_ in l[3:]:
                    i,w=a_.split(':'); i,w=int(i),float(w)
                    if i<2: T_.append((i*s,w)); R+=w*C
                    elif i<100: j,g=(i-2)//2,1-2*((i-2)%2); q=j*s/48; assert w>0; T_+=[(q,w*co),(q+math.pi/2,w*si),(q+g*p,w)]; R+=w*t
                    else: q=[r(.5),s-r(.5),r(1),s-r(1)][i-100] if i<104 else (i-103)*s/8; assert w>0; T_.append((q,-w)); R-=w*C
                low=min(low,least(T_,R))
        else:
            tb=u if tb is None else tb; W=list(map(float,l[3:])); Y=(50,60,66,70,76,80,86,90,94,98,104,110,116,124,130)
            for s in np.linspace(u,v,40):
                s=r(s); T_=[(s,W[0])]; R=W[0]*C
                for g,w in((1,W[1]),(-1,W[2])): T_+=[(s,w*co),(s+math.pi/2,w*si),(s+g*p,w)]; R+=w*t
                for q,w in zip(Y,W[3:18]): T_.append((r(q),w)); R+=w*B/2*math.sin(r(q))
                for q,w in zip((80,85,95,100),W[18:22]): T_+=[(math.pi/2,w),(r(q),-w)]
                for q,w in zip((0,10,20),W[22:25]): T_.append((r(q),-w)); R-=w*C
                T_.append((s-r(1),-W[25])); R-=W[25]*C; lb=min(lb,least(T_,R))
    th=(1-2*ta)/(2*si+2); e=np.linspace(1e-3,r(d0),400)[:,None]; m=np.linspace(0,3,3001)[None]                  # m: the slope at an end of the dip, over c. Loss and gain of one dip with both slopes m c
    bal=th*(2*z*2*e)+2*ta*2*C*(m-np.arctan(m))-(1-2*co*th)*(2*C*(e-np.sin(e))+2*m*C*(1-np.cos(e))); s1=90-2*math.degrees(math.asin(2*2**.5*z/si))
    print('%s: area %.7f, one dip %.6f, long curves %.5f, least balance of a short dip %.2e, dips to %.3f (needed %.3f)'%(name,area,low,lb,bal.min(),at,s1)); 
    if ex: G=[closed(p,z+1e-9,r(s)) for s in np.linspace(sa,sb,25)]; print('    closed form from %g to %g deg: least length at z(p) is 1 %+.1e, at the ends 1 %+.1e and 1 %+.1e'%(sa,sb,min(G)-1,G[0]-1,G[-1]-1)); assert min(G)>1-3e-7
    assert low>1 and lb>1 and bal.min()>0 and at>=s1 and tb<=math.degrees(math.asin(A/B))/2 and v>=math.degrees(math.asin(A/B))
if __name__=="__main__": [one(f) for f in sys.argv[1:]]; print('AGREES')
