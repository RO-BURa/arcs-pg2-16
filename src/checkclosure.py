import sys
from gf16 import MUL
for fn in sys.argv[1:]:
    S=set(tuple(map(int,l.split())) for l in open(fn))
    bad=0
    for p in S:
        for lam in range(1,16):
            for b in range(16):
                for fr in range(4):  # Frobenius power
                    q=[0]*17; q[16]=p[16]
                    for c in range(16):
                        cc=c
                        for _ in range(fr): cc=MUL[cc][cc]
                        q[MUL[lam][cc]^b]=p[c]
                    if tuple(q) not in S: bad+=1
    print(fn,len(S),"closure failures (AGammaL(1,16)):",bad)
