# Regression for the pattern enumerator: union of t disjoint Baer subplanes is a t-fold blocking set of 21t points.
# Prints local patterns at every point of B in enumerator coordinates (max-excess line at infinity).
import sys
from pg216 import PTS, LINES, singer_partition
from gf16 import MUL, INV
t=int(sys.argv[1]); parts=singer_partition()
for P in parts:
    for L in LINES: assert len(L & set(P)) in (1,5)
B=set().union(*parts[:t]); N=len(B)
inter=[len(L&B) for L in LINES]; assert min(inter)>=t, min(inter)
pats=set()
for P in B:
    p=PTS[P]
    Ls=[i for i,L in enumerate(LINES) if P in L]
    # coordinate on pencil: choose two other points to parametrize: lines through P <-> points of a line not through P
    # pick a line M not through P, param M = {A + c*Bv} ∪ {Bv}
    M=next(i for i,L in enumerate(LINES) if P not in L)
    Mp=sorted(LINES[M]); A=PTS[Mp[0]]; Bv=PTS[Mp[1]]
    from pg216 import norm, PIDX
    e={}
    for c in range(16):
        X=norm(tuple(A[k]^MUL[c][Bv[k]] for k in range(3)))
        L=next(i for i in Ls if PIDX[X] in LINES[i]); e[c]=inter[L]-t
    L=next(i for i in Ls if PIDX[norm(Bv)] in LINES[i]); e[16]=inter[L]-t
    # move a max entry to infinity by an affine-projective map: if max at c0 != 16, use c -> 1/(c - c0) style
    mxv=max(e.values()); 
    c0=[k for k in e if e[k]==mxv][0]
    f={}
    for k in e:
        if c0==16: f[k]=e[k]; continue
        if k==c0: f[16]=e[k]
        elif k==16: f[0]=e[k]
        else: f[INV[k^c0]]=e[k]
    pats.add((mxv,tuple(f[k] for k in range(17))))
print("N",N,"distinct local patterns",len(pats))
for E,pt in sorted(pats): print(E," ".join(map(str,pt)))
