# positive controls with normalisation on (lists closed under c -> l c + b: the orbit of the true vector)
mkdir -p ctln
for s in 21 22 23; do
  t=5; [ $s -eq 23 ] && t=8
  python3 control16.py $s $t 0 ctln/s$s orbit > ctln/s$s.gen
  N=$(awk '/^N/{print $2}' ctln/s$s.info); E=$(awk '/^N/{print $6}' ctln/s$s.info)
  ORD=$(python3 -c "
L=[l.split() for l in open('ctln/s$s.dom') if l.startswith('DIR')]
B=[int(x[1]) for x in L if x[3]=='1']; X=[int(x[1]) for x in L if x[3]=='0']
print(' '.join(map(str,B+X)))")
  python3 mkkeysL.py ctln/s$s.keys --dom ctln/s$s.dom $ORD 2>/dev/null
  timeout 3600 ./searchL ctln/s$s.dom ctln/s$s.keys $t $N $E > ctln/s$s.L 2>&1
  timeout 3600 ./searchA ctln/s$s.dom $t $N $E > ctln/s$s.A 2>&1
  timeout 3600 ./searchB ctln/s$s.dom $t $N $E > ctln/s$s.B 2>&1
  for p in L A B; do python3 checkctl.py ctln/s$s.info ctln/s$s.$p; done >> ctln/summary.txt
done
echo DONE > ctln/DONE
