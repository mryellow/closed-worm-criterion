"""Planted faults: even.py must refuse each."""
import even as E; bad=0
t=open('even/4.txt').read(); L=t.strip().split('\n'); E.check(t); i=[k for k,l in enumerate(L) if l[0]=='M']; h=[k for k,l in enumerate(L) if l[0]=='H']; b=[k for k,l in enumerate(L) if l[0]=='B']
def no(name,M):
    global bad
    try: E.check('\n'.join(M),False); print('NOT REFUSED',name); bad=1
    except AssertionError as x: print('refused:',name,'(%s)'%x)
no('a pattern left out',L[:i[7]]+L[i[8]:]); no('an H range left out',L[:h[1]]+L[h[2]:]); no('the last B left out',L[:b[-1]]); w=L[i[3]].split(); no('a pattern weight set to 0',L[:i[3]]+[' '.join(w[:5]+['0']+w[6:])]+L[i[3]+1:])
no('weights of 22.5 used at 15',['Q 6 10']+[l for l in open('even/6.txt').read().split('\n') if l[:1]=='M']+[L[k] for k in h+b]); no('45 with the patterns of 22.5',['Q 2 10']+L[h[0]:])
k=E.c; E.c=k*.99; no('width a 1% smaller',L); E.c=k; k=E.b; E.b=k*.98; no('b 2% smaller',L)
raise SystemExit(bad)
