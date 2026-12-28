# Domain file for the E = 6 case with prescribed extra lines gamma_D (one per direction):
# direction in B: vectors w + e_{gamma_D} (w in the E = 7 list, entries <= 6), which are exactly the E = 6 patterns
# whose decomposition has extra line gamma_D; direction outside B: the unit vector at gamma_D.
# usage: mkdom_gamma.py E7file E6file "g0 ... g16" ext1 ext2 ...
import sys
E7=[tuple(map(int,l.split()[:16])) for l in open(sys.argv[1])]
E6=set(tuple(map(int,l.split()[:16])) for l in open(sys.argv[2]))
g=list(map(int,sys.argv[3].split())); ext=set(map(int,sys.argv[4:])); assert len(g)==17
out=[]
for d in range(17):
    if d in ext:
        V=[tuple(1 if c==g[d] else 0 for c in range(16))]
    else:
        V=[]
        for w in E7:
            v=list(w); v[g[d]]+=1
            if max(v)<=6:
                v=tuple(v); assert v in E6; V.append(v)
    out.append("DIR %d %d %d"%(d,len(V),0 if d in ext else 1)); out+=[" ".join(map(str,v)) for v in V]
print("\n".join(out))
