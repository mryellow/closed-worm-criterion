"""Step 2 of ARGUMENT.md on random numbers: if each of four directions is too wide, or stopped by the cut, their sum is positive. A wrong weight must break it."""
import random,math
def least(k,n=1500000):
    R=random.Random(3);low=9;m=0
    for _ in range(n):
        f=[R.uniform(-1,1) for _ in range(4)]
        if all(f[i]>0 or f[i]+f[(i+2)%4]+k*min(f[i-1],f[(i+1)%4])>0 for i in range(4)): m+=1; low=min(low,sum(f))
    return m,low
a,b=least(math.sqrt(2)),least(2.5); print("weight sqrt 2: %d cases, least sum %.5f; planted weight 2.5: %.5f"%(*a,b[1])); raise SystemExit(a[1]<=0 or b[1]>=0)
