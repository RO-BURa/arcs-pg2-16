# positive controls for programs A and B (and L) with small candidate lists, NORM=none
mkdir -p ctlab
for s in 11 12 13 14 15 16; do
  t=5; [ $s -ge 15 ] && t=8
  python3 control16.py $s $t 1 ctlab/s$s sub > ctlab/s$s.gen
  N=$(awk '/^N/{print $2}' ctlab/s$s.info); E=$(awk '/^N/{print $6}' ctlab/s$s.info)
  ORD=$(python3 -c "
L=[l.split() for l in open('ctlab/s$s.dom') if l.startswith('DIR')]
B=[int(x[1]) for x in L if x[3]=='1']; X=[int(x[1]) for x in L if x[3]=='0']
print(' '.join(map(str,B+X)))")
  python3 mkkeysL.py ctlab/s$s.keys --dom ctlab/s$s.dom $ORD 2>/dev/null
  NORM=none timeout 1200 ./searchL ctlab/s$s.dom ctlab/s$s.keys $t $N $E > ctlab/s$s.L 2>&1
  NORM=none timeout 1200 ./searchA ctlab/s$s.dom $t $N $E > ctlab/s$s.A 2>&1
  NORM=none timeout 1200 ./searchB ctlab/s$s.dom $t $N $E > ctlab/s$s.B 2>&1
  for p in L A B; do python3 checkctl.py ctlab/s$s.info ctlab/s$s.$p; done >> ctlab/summary.txt
done
echo DONE > ctlab/DONE
