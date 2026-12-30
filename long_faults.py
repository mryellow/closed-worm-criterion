"""long_faults.py long.txt: plants faults in a list of weights. long.py must refuse each."""
import sys
from long import check
text=open(sys.argv[1]).read(); L=text.strip().split('\n'); check(text)
def refused(name,lines):
    try: check('\n'.join(lines),say=False)
    except AssertionError as e: print('refused: %-46s %s'%(name,str(e)[:70])); return
    raise SystemExit('NOT REFUSED: '+name)
def edit(i,f): return L[:i]+[f(L[i])]+L[i+1:]
def find(pred): return next(i for i in range(2,len(L)) if pred(L[i].split()))
refused('a cell is missing',L[:5]+L[6:])
i=find(lambda t:int(t[4])>=4); refused('a cell cut in fewer parts',edit(i,lambda l:' '.join(l.split()[:4]+['1']+l.split()[5:])))
i=find(lambda t:any(x.startswith('C') for x in t[5:])); 
def neg(l):
    t=l.split(); k=next(j for j in range(5,len(t)) if t[j].startswith('C')); n,w=t[k].split(':'); t[k]='%s:%d'%(n,-int(w)); return ' '.join(t)
refused('a negative weight for an inequality',edit(i,neg))
def scale(pref,f):
    def g(l):
        t=l.split()
        for j in range(5,len(t)):
            n,w=t[j].split(':')
            if n.startswith(pref): t[j]='%s:%d'%(n,round(int(w)*f))
        return ' '.join(t)
    return g
i=find(lambda t:any(x.startswith('XH') for x in t[5:])); refused('the weight of the case H doubled',edit(i,scale('XH',2)))
i=find(lambda t:any(x.startswith('T') for x in t[5:])); refused('the weights of T* times 3',edit(i,scale('T',3)))
i=find(lambda t:any(x.startswith('E') for x in t[5:])); refused('the weights of the widths a times 1.5',edit(i,scale('E',1.5)))
refused('a larger cut angle than the steps allow',['P 23 '+' '.join(L[0].split()[2:])]+L[1:])
refused('a turned step smaller than the cut angle',['P 22.5 20 35']+L[1:])
i=find(lambda t:True); refused('a cell moved',edit(i,lambda l:' '.join([l.split()[0],'%g'%(float(l.split()[1])+8)]+l.split()[2:])))
i=find(lambda t:t[0]=='W'); refused('the weights of case W used for case H',edit(i,lambda l:'H '+l[2:]))
print('all faults refused')
