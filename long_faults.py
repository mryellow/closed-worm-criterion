"""long_faults.py long.txt: plants faults in the sets of weights. long.py must refuse each."""
import sys
from long import check
L=open(sys.argv[1]).read().strip().split('\n'); check('\n'.join(L)); bad=0
def no(name,M):
    global bad
    try: check('\n'.join(M),say=False); print('NOT REFUSED: '+name); bad=1
    except AssertionError as e: print('refused: %-46s %s'%(name,str(e)[:75]))
def times(pref,f): return L[:1]+[' '.join([l.split()[0]]+['%s:%d'%(x.split(':')[0],round(int(x.split(':')[1])*(f if x.startswith(pref) else 1))) for x in l.split()[1:]]) for l in L[1:]]
for i in range(1,len(L)): no('set %d left out'%i,L[:i]+L[i+1:])
no('a negative weight for an inequality',L[:1]+[L[1].replace(' XH:',' XH:-')]+L[2:])
for k,f in(('XH',2),('XW',2),('T',3),('E',1.5),('C',.5)): no('the weights of %s times %g'%(k,f),times(k,f))
no('a larger cut angle than the steps allow',['P 23 22.5 35']+L[1:]); no('a turned step smaller than the cut angle',['P 22.5 20 35']+L[1:]); no('the sets of case W used for case H',[l for l in L if l[0]!='H']+['H '+l[2:] for l in L if l[0]=='W'])
print('all faults refused' if not bad else 'FAILED'); sys.exit(bad)
