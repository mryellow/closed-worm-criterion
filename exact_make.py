"""exact_make.py <p deg> <sa> <sb> <out>: makes a table for exact.py. Needs numpy and scipy. Nothing here is trusted."""
from onedip_make import *
import seven,exact
if __name__=="__main__":
    pd,sa,sb=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]); p=rad(float(pd)); z=seven.worst(p)[1]['z']-exact.DOWN; d0,ta=best_dip(p,z); H=hand(p,z,rad(d0),ta); F,N=facts(p,z); G,Q=long_facts(p,z)
    L=["P %s %r %r %r %r"%(pd,float(d0),float(ta),sa,sb)]+cover(F,N,rad(2*d0),rad(sa),rad(4),True)+cover(F,N,rad(sb),H['s1']+1e-4,rad(4),True)+cover(G,Q,H['top']/2-1e-4,H['top']+1e-4,rad(8),False); open(sys.argv[4],'w').write('\n'.join(L)+'\n')
