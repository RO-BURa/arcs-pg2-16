# Independent check of the dual-hyperoval branch of the E = 6 cases by a mod 4 argument (F2 linear algebra).
# In that branch every direction D in B has v_D = w_D + e_{g_D}, w_D in the E = 7 list, and mod 4
#   w_D = eps_D * 1 + 2 * 1_{S_D}(c)   (eps_D = 1 for the all-ones type, S_D = positions = 2 mod 4, a 6-set or empty).
# Point sums are 7 or 23 (= 3 mod 4), the extra lines cover each affine point n(Q) in {0,2} times, so
#   m(Q) := #{D : c_D(Q) in S_D} = (3 - a - n(Q))/2 mod 2, a = sum eps_D (odd),
# i.e. m = h or m = 1 + h with h(Q) = n(Q)/2. But m lies in the F2-span of the ridge functions of the 6-sets of the
# directions in B. If neither h nor 1+h lies in that span, the configuration is impossible.
# usage: mod4hyp.py ext1,ext2,... [t N] -> prints how many of the dual hyperoval representatives survive
import sys
from gf16 import MUL
ext=set(int(x) for x in sys.argv[1].split(','))
E7=[tuple(map(int,l.split()[:16])) for l in open('pat_t5_N92_E7.txt')]
# sanity: mod 4 shape of every E7 vector
sets=set()
for w in E7:
    r=[x%4 for x in w]
    if all(x==1 for x in r): continue
    assert all(x in (0,2) for x in r), w
    S=tuple(c for c in range(16) if r[c]==2)
    if S: sets.add(S)
def cidx(d,x,y): return x if d==16 else (y^MUL[d][x])
def ridge(d,S):
    v=0
    for x in range(16):
        for y in range(16):
            if cidx(d,x,y) in S: v|=1<<(16*x+y)
    return v
gens=[ridge(d,S) for d in range(17) if d not in ext for S in sets]+[(1<<256)-1]
basis={}
def reduce(v):
    while v:
        p=v.bit_length()-1
        if p in basis: v^=basis[p]
        else: return v
    return 0
for g in gens:
    v=reduce(g)
    if v: basis[v.bit_length()-1]=v
print("ext",sorted(ext),"6-sets per direction",len(sets),"span dim (with constant)",len(basis))
surv=0; total=0
for line in open('dualhyp_reps.txt'):
    g=list(map(int,line.split())); total+=1
    n=[0]*256
    for d in range(17):
        for x in range(16):
            for y in range(16):
                if cidx(d,x,y)==g[d]: n[16*x+y]+=1
    assert set(n)<= {0,2}
    h=sum(1<<q for q in range(256) if n[q]==2)
    if reduce(h)==0: surv+=1
print("dual hyperoval representatives",total,"surviving the mod 4 test",surv)
