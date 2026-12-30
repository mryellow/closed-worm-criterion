"""figures.py: draws figures/*.svg for README.md. Needs numpy and scipy. Each area is found again from the corners and must agree with the area that is stated. Each curve in
figures/curves.svg is put in the shape by a direct fit, and must fit. The curve of figures/dip.svg must have no copy at any turn, by the condition of SHIFTS.md."""
import math,os,numpy as np
from scipy.optimize import linprog
from twodips import consts,verts
pi=math.pi; a=1/pi; c=a/2; rad=math.radians; e=lambda t:np.array([math.cos(t),math.sin(t)])
INK,SOFT,GRID,FACE,BLUE,PALE,ORANGE,PEACH,AQUA,GREY='#191919','#666666','#dddddd','#ffffff','#257de0','#e3eefb','#f47230','#fde3d5','#00b894','#c9c9c9'
FONT="font-family='system-ui,-apple-system,Segoe UI,Helvetica,Arial,sans-serif'"
def area(p): x,y=np.asarray(p).T; return abs(x@np.roll(y,-1)-y@np.roll(x,-1))/2
def poly(p,at,k,**s): return "<polygon points='%s' %s/>"%(' '.join("%.2f,%.2f"%(at[0]+k*x,at[1]-k*y) for x,y in p),' '.join("%s='%s'"%(n.replace('_','-'),v) for n,v in s.items()))
def text(x,y,t,size=14,col=INK,anchor='middle',w=400): return "<text x='%.1f' y='%.1f' font-size='%g' fill='%s' text-anchor='%s' font-weight='%d'>%s</text>"%(x,y,size,col,anchor,w,t)
def line(x1,y1,x2,y2,col=GRID,w=1,dash=''): return "<line x1='%.1f' y1='%.1f' x2='%.1f' y2='%.1f' stroke='%s' stroke-width='%g'%s/>"%(x1,y1,x2,y2,col,w," stroke-dasharray='%s'"%dash if dash else '')
def save(name,W,H,title,body): os.makedirs('figures',exist_ok=True); open('figures/%s.svg'%name,'w').write("<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 %d %d' role='img' %s>\n<title>%s</title>\n<rect width='%d' height='%d' fill='%s'/>\n%s\n</svg>\n"%(W,H,FONT,title,W,H,FACE,'\n'.join(body)))
def cut(p,n,t):                                          # the part of the convex polygon p with n . x <= t
    o=[]
    for i in range(len(p)):
        u,v=p[i],p[(i+1)%len(p)]; du,dv=u@n-t,v@n-t
        if du<=0: o.append(u)
        if du*dv<0: o.append(u+(v-u)*du/(du-dv))
    return o
def para(th,w2): f=lambda x,y:np.linalg.solve([e(0),e(th)],[x,y]); return [f(0,0),f(a,0),f(a,w2),f(0,w2)]
def shapes():
    b=math.sqrt(.25-a*a); R=para(pi/2,b); out=[("Nothing cut","0.12274",.1227366,R,R)]
    out.append(("One corner, at 45°","0.109855",.1098551,R,cut(R,e(pi/4),c*(1+math.sqrt(2)))))
    th=rad(86); w2=.36961; Q=para(th,w2); C=consts(86,53,w2,.0035,.01); out.append(("Sides at 86°, one corner","0.108078",.1080783,Q,cut(Q,e(C['ph']),C['t1'])))
    C=consts(86,51,w2,.003,.025); out.append(("Two parallel cuts","0.107496",.1074961,Q,cut(cut(Q,e(C['ph']),C['t1']),-e(C['ph']),-.025)))
    X=[np.array(v) for v in((.159155,.051886),(.000971,.184618),(-.159155,.198627),(-.159155,-.118213),(-.115917,-.174561),(.159155,-.198627))]; th=rad(85); k=.3680/2
    G=[np.linalg.solve([e(0),e(th)],[s*a/2,t*k]) for s,t in((-1,-1),(1,-1),(1,1),(-1,1))]; out.append(("Two cuts, not parallel","0.107046",.1070456,G,X))
    w2=.373836; Q=para(rad(87.5),w2); C=consts(87.5,49,w2,.002,.038); out.append(("Sides at 87.5°, deeper cuts","0.106901",.1069006,Q,cut(cut(Q,e(C['ph']),C['t1']),-e(C['ph']),-.038))); return out
def covers():
    S=shapes(); B=[]; k=560; cw=300; ch=300; kind=["exact","exact","by a reason","by a reason","by 72,811 cases","by 18,338 cases"]
    for i,(nm,ar,val,full,p) in enumerate(S):
        assert abs(area(p)-val)<1.5e-6,(nm,area(p),val); q=np.array(full); mid=(q.min(0)+q.max(0))/2; at=(cw*(i%3)+cw/2-k*mid[0],ch*(i//3)+130+k*mid[1])
        B+=[poly(full,at,k,fill=PEACH,stroke=ORANGE,stroke_width=1.5,stroke_dasharray='4 4',stroke_linejoin='round'),poly(p,at,k,fill=PALE,stroke=BLUE,stroke_width=2,stroke_linejoin='round')]
        x,y=cw*(i%3)+cw/2,ch*(i//3)+130; B+=[text(x,y+2,ar,20,w=600),text(x,y+22,kind[i],13,SOFT),text(x,y+136,nm,15)]
    save('covers',900,600,'Six convex shapes that hold every closed curve of length 1, with their areas',B)
def fit(K,p):
    """the turn, mirror and shift of K with the most room in the polygon p; and that room"""
    p=np.array(p); p=p if (np.roll(p,-1,0)[0]-p[0])[0]*(p[2]-p[1])[1]-(p[1]-p[0])[1]*(p[2]-p[1])[0]>0 else p[::-1]; d=np.roll(p,-1,0)-p; n=np.c_[d[:,1],-d[:,0]]/np.linalg.norm(d,axis=1)[:,None]; t=(n*p).sum(1); best=(-9,)
    for g in(1,-1):
        for step,span,x0 in((rad(1),pi,pi),(rad(.02),rad(1.2),None),(rad(.0005),rad(.03),None)):
            if x0 is None:
                if best[0]==-9 or best[2]!=g: continue
                x0=best[1]
            for x in np.arange(x0-span,x0+span,step):
                r=np.array([[math.cos(x),-math.sin(x)],[math.sin(x),math.cos(x)]]); q=(K*[1,g])@r.T; h=(q@n.T).max(0); R=linprog([0,0,-1],A_ub=np.c_[n,np.ones(len(n))],b_ub=t-h,bounds=[(None,None)]*3)
                if R.x[2]>best[0]: best=(R.x[2],x,g,q+R.x[:2])
    return best
def curves():
    p=shapes()[3][4]; th=rad(86); D=np.linspace((th-pi/4)/2,math.asin(2*a),20001); o=th-D; d=D[np.argmax((np.sin(th-2*D)/2-(np.sin(o)-np.cos(o))*a)/(np.cos(D)-np.sin(D)))]
    x=(2*a-math.sin(d))/4/(math.cos(d)-math.sin(d)); y=.25-x; T=np.arange(180)*pi/90
    L=[("The circle","sets the width",np.c_[np.cos(T),np.sin(T)]*c),("The segment, there and back","0.5 long",np.array([[-.25,0],[.25,0]])),
       ("The thin rectangle","sets the height",np.array([[x,y],[-x,y],[-x,-y],[x,-y]])),("The fat parallelogram","the tightest fat curve found",np.array([[-.1771110,.0472823],[-.1310660,-.1281625],[.1771110,-.0472823],[.1310660,.1281625]]))]
    B=[]; k=600; cw=225; q=np.array(p); mid=(q.min(0)+q.max(0))/2
    for i,(nm,sub,K) in enumerate(L):
        E=np.linalg.norm(np.roll(K,-1,0)-K,axis=1).sum(); K=K/E if i else K; room,_,_,put=fit(K,p); print("%-28s length %.6f, room %.6f"%(nm,np.linalg.norm(np.roll(K,-1,0)-K,axis=1).sum(),room)); assert room>-2e-6
        at=(cw*i+cw/2-k*mid[0],145+k*mid[1]); B+=[poly(p,at,k,fill=PALE,stroke=BLUE,stroke_width=2,stroke_linejoin='round'),poly(put,at,k,fill=ORANGE,fill_opacity=.18,stroke=ORANGE,stroke_width=2.5,stroke_linejoin='round'),text(cw*i+cw/2,290,nm,15),text(cw*i+cw/2,310,sub,13,SOFT)]
    save('curves',900,330,'One shape of area 0.107496 with four closed curves of length 1 inside it',B)
def dip():
    K=np.array([[-.1771110,.0472823],[-.1310660,-.1281625],[.1771110,-.0472823],[.1310660,.1281625]])*1.0075; w2=.36961; C=consts(86,51,w2,.003,.025); th,ph,al,be,t1,t2,a3=(C[n] for n in('th','ph','al','be','t1','t2','a3'))
    h=lambda x:float((K@e(x)).max()); w=lambda x:h(x)+h(x+pi); trio=lambda x,g:al*h(x)+be*h(x+g*th)+h(x+g*ph+pi)
    def kind(x,g):
        if al*w(x)+be*w(x+g*th)+w(x+g*ph)>2*t1: return 'T'
        if w(x+g*th)>w2: return 'H'
        if w(x+g*ph)>a3: return 'V'
        assert max(trio(x,g),trio(x+pi,g))>t2,'the curve fits'; return 'S'
    N=3600; X=np.arange(N)*pi/N; W=np.array([w(x) for x in X]); low=W<=a; s=int(np.argmax(~low)); idx=[i%N for i in range(s,s+N) if low[i%N]]; assert ((np.diff(idx)%N)==1).all(); L=len(idx); st=idx[0]-(N-L)//2
    G=[(st+i)%N for i in range(N+1)]; f=W[G]-a; x0,x1,y0,ys=90,870,120,1000; px=lambda i:x0+(x1-x0)*i/N; py=lambda v:y0-ys*v; i0=(N-L)//2; i1=i0+L
    pts=lambda u,v:' '.join("%.1f,%.1f"%(px(i),py(f[i])) for i in range(u,v+1,6)); B=[]
    for u,v,col in((0,i0,GREY),(i0,i1,ORANGE),(i1,N,GREY)): B.append("<polygon points='%.1f,%d %s %.1f,%d' fill='%s' fill-opacity='.35'/>"%(px(u),y0,pts(u,v),px(v),y0,col))
    B+=["<polyline points='%s' fill='none' stroke='%s' stroke-width='2'/>"%(pts(0,N),INK),line(x0,y0,x1,y0,SOFT,1),text(x0-8,y0+4,"1/π",13,SOFT,'end'),text(x0,26,"Width of the fat parallelogram as it turns, 1.0075 long",15,INK,'start',600)]
    B+=[text((px(i0)+px(i1))/2,y0-10,"the dip, %.0f° of turns"%(L*180/N),14),text((x0+px(i0))/2,y0+22,"too wide for the strip 1/π",13,SOFT),text((px(i1)+x1)/2,y0+22,"too wide for the strip 1/π",13,SOFT)]
    col={'T':BLUE,'V':ORANGE,'H':AQUA,'S':GREY}; nm={'T':'first cut','V':'both cuts','H':'height','S':'lopsided'}
    base=py(f.min())+28; B.append(text(x0,base+2,"What stops it in the dip",15,INK,'start',600))
    for r,g in enumerate((1,-1)):
        y=base+16+r*34; kk=[kind(X[i%N]+(pi if i>=N else 0),g) for i in idx]; B.append(text(px(i0)-10,y+17,("as it is","mirrored")[r],13,SOFT,'end')); u=0
        for j in range(1,L+1):
            if j==L or kk[j]!=kk[u]:
                l,m=px(i0+u),px(i0+j); B.append("<rect x='%.1f' y='%.1f' width='%.1f' height='24' rx='4' fill='%s' fill-opacity='.35' stroke='%s'/>"%(l+1,y,m-l-2,col[kk[u]],col[kk[u]])); print(('+','-')[r],kk[u],round((j-u)*180/N,1),"deg")
                if m-l>52: B.append(text((l+m)/2,y+17,nm[kk[u]],13))
                u=j
    y=base+16+2*34+6; B+=[text(x0,y+18,"0°",13,SOFT),text((x0+x1)/2,y+18,"90°",13,SOFT),text(x1,y+18,"180°",13,SOFT),text((x0+x1)/2,y+38,"turn of the curve",13,SOFT)]
    save('dip',900,int(y+52),'The width of a curve that does not fit, and what stops it at each turn',B)
def second_dip():
    """a rectangle of perimeter 1: blocked at each turn of its first dip, and it fits in the second"""
    p,q=.272,.228; K=np.array([[p,q],[-p,q],[-p,-q],[p,-q]])/2; w2=.373836; C=consts(87.5,49,w2,.002,.038); th,ph,al,be,t1,t2,a3=(C[n] for n in('th','ph','al','be','t1','t2','a3')); N=3600; X=pi/4+np.arange(N+1)*pi/N
    h=lambda x:(p*abs(np.cos(x))+q*abs(np.sin(x)))/2; w=lambda x:2*h(x); W=w(X)-a; B=[(al*w(X)+be*w(X+th)+w(X+ph)-2*t1)/2,w(X+th)-w2,w(X+ph)-a3,al*h(X)+be*h(X+th)+h(X+ph)-t2]      # h has a centre and the rectangle is its own mirror image
    k=np.array(['W' if W[i]>0 else next((n for n,b in zip('THVS',B) if b[i]>0),'fits') for i in range(N+1)]); e=np.flatnonzero(np.diff(np.r_[0,(W<=0).astype(int),0])); D=list(zip(e[::2],e[1::2])); assert len(D)==2 and 'fits' not in k[D[0][0]:D[0][1]] and 'fits' in k[D[1][0]:D[1][1]],'the picture would be wrong'
    x0,x1,y0,ys=70,600,110,900; px=lambda i:x0+(x1-x0)*i/N; o=[text(x0,26,"Width of a rectangle 0.272 × 0.228 as it turns, 1 long",15,INK,'start',600)]; pts=lambda u,v:' '.join("%.1f,%.1f"%(px(i),y0-ys*W[i]) for i in range(u,v+1,6))
    cuts=[0,D[0][0],D[0][1],D[1][0],D[1][1],N]
    for j,(u,v) in enumerate(zip(cuts,cuts[1:])): o.append("<polygon points='%.1f,%d %s %.1f,%d' fill='%s' fill-opacity='.35'/>"%(px(u),y0,pts(u,v),px(v),y0,(GREY,ORANGE,GREY,ORANGE,GREY)[j]))
    o+=["<polyline points='%s' fill='none' stroke='%s' stroke-width='2'/>"%(pts(0,N),INK),line(x0,y0,x1,y0,SOFT),text(x0-8,y0+4,"1/π",13,SOFT,'end')]
    for (u,v),nm in zip(D,("first dip, %.0f°","second dip, %.0f°")): o.append(text((px(u)+px(v))/2,60,nm%((v-u)*180/N),14))
    base=int(y0-ys*W.min())+36; o.append(text(x0,base,"What stops it in the dips",15,INK,'start',600)); y=base+30; col={'T':BLUE,'V':ORANGE,'H':AQUA,'S':GREY}
    for u,v in D:
        s=u
        for j in range(u+1,v+1):
            if j==v or k[j]!=k[s]:
                l,m=px(s)+1,px(j)-1; print('second dip figure:',k[s],round((j-s)*180/N,1),'deg'); fit_=k[s]=='fits'
                o.append("<rect x='%.1f' y='%.1f' width='%.1f' height='24' rx='4' fill='%s' fill-opacity='%s' stroke='%s' stroke-width='%s'/>"%(l,y,m-l,FACE if fit_ else col[k[s]],1 if fit_ else .35,INK if fit_ else col[k[s]],2 if fit_ else 1))
                if fit_: o.append(text((l+m)/2,y-7,"it fits",14,INK,w=600))
                s=j
    X0=x0; y+=48
    for n,t,wd in(('T','first cut',95),('V','both cuts',100),('H','height',80)):
        if n in k: o+=["<rect x='%d' y='%d' width='14' height='14' rx='3' fill='%s' fill-opacity='.35' stroke='%s'/>"%(X0,y,col[n],col[n]),text(X0+20,y+12,t,13,SOFT,'start')]; X0+=wd
    P_=shapes()[5][4]; room,x,g,put=fit(K,P_); assert room>.004 and (W[int(round(((-x-pi/4)%pi)*N/pi))]<0); mid=(np.min(P_,0)+np.max(P_,0))/2; sc=560; at=(765-sc*mid[0],150+sc*mid[1]); o+=[poly(P_,at,sc,fill=PALE,stroke=BLUE,stroke_width=2,stroke_linejoin='round'),poly(put,at,sc,fill=ORANGE,fill_opacity=.18,stroke=ORANGE,stroke_width=2.5,stroke_linejoin='round'),text(765,280,"in its second dip, with room to spare",13,SOFT)]
    save('second_dip',900,max(y+30,300),'A rectangle that is stopped all through one dip of its width, and fits in the other',o); print('room',round(room,4))
if __name__=="__main__": covers(); curves(); dip(); second_dip()
