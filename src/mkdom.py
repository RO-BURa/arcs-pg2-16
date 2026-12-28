# Build the per-direction candidate file for one case.
# usage: mkdom.py patfile E ext1 ext2 ... > dom.txt
# Directions 0..15 = slopes, 16 = vertical. Output: line "DIR d k" then k lines of 16 ints.
import sys
pat=sys.argv[1]; E=int(sys.argv[2]); ext=set(map(int,sys.argv[3:]))
P=[l.split()[:16] for l in open(pat)]
for l in open(pat): assert int(l.split()[16])==E
s0=7  # point-outside-B excess sum for (t,N)=(5,92)
r=s0-E
out=[]
for d in range(17):
    if d in ext:
        if r==0: V=[["0"]*16]
        elif r==1: V=[["1" if i==c else "0" for i in range(16)] for c in range(16)]
        else: raise SystemExit("unsupported")
    else: V=P
    out.append("DIR %d %d %d"%(d,len(V),0 if d in ext else 1))
    out+= [" ".join(v) for v in V]
print("\n".join(out))
