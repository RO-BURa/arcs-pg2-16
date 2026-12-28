# Driver for the E = 6 cases with program L.
# usage: runL_E6.py t N tag ext1,ext2,...   (writes runsL/<tag>.log)
# Branch 1: the 17 extra lines concurrent (translated to the origin): gamma = 0 everywhere, D1 normalised by homotheties.
# Branch 2: the 17 extra lines form a dual hyperoval with L_inf: one representative per class under translations and
#           homotheties (dualhyp_reps.txt, from dualhyp.c), no further normalisation.
import sys, subprocess, os
t,N,tag,ext=sys.argv[1],sys.argv[2],sys.argv[3],[int(x) for x in sys.argv[4].split(',')]
os.makedirs('runsL',exist_ok=True)
B=[d for d in range(17) if d not in ext]; order=B+ext
keys='runsL/keys_%s.txt'%tag
if not os.path.exists(keys):
    subprocess.run(['python3','mkkeysL.py',keys,'pat_t5_N92_E7.txt',','.join(map(str,ext))]+list(map(str,order)),check=True,stderr=subprocess.DEVNULL)
reps=[l.strip() for l in open('dualhyp_reps.txt')]
cfgs=[('conc','0 '*16+'0','hom')]+[('hyp%d'%i,r,'none') for i,r in enumerate(reps)]
log=open('runsL/%s.log'%tag,'w'); tot=0
dom='/tmp/dom_%s.txt'%tag
for name,g,norm in cfgs:
    with open(dom,'w') as f:
        subprocess.run(['python3','mkdom_gamma.py','pat_t5_N92_E7.txt','pat_t5_N92_E6.txt',g]+list(map(str,ext)),stdout=f,check=True)
    r=subprocess.run(['./searchL',dom,keys,t,N,'6'],capture_output=True,text=True,env=dict(os.environ,NORM=norm))
    out=r.stdout.strip().split('\n')
    sol=[l for l in out if l.startswith('SOLUTION')]
    nl=[l for l in out if l.startswith('nodes')][0]; sl=[l for l in out if l.startswith('solutions')][0]
    if r.returncode!=0: raise SystemExit("error "+name+r.stderr)
    log.write("%s gamma=[%s] norm=%s | %s | %s\n"%(name,g,norm,nl,sl)); 
    for l in sol: log.write(l+"\n")
    tot+=len(sol)
log.write("TOTAL solutions %d over %d configurations\n"%(tot,len(cfgs))); log.close()
print(tag,"total solutions",tot)
