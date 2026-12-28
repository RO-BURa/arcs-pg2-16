# positive control for program L (and A, B): usage ctlL.sh seed t ndec
mkdir -p ctl; s=$1; t=$2; k=$3
python3 control16.py $s $t $k ctl/s$s sub > ctl/s$s.gen
N=$(awk '/^N/{print $2}' ctl/s$s.info); E=$(awk '/^N/{print $6}' ctl/s$s.info)
ORD=$(python3 -c "
import sys
L=[l.split() for l in open('ctl/s$s.dom') if l.startswith('DIR')]
B=[int(x[1]) for x in L if x[3]=='1']; X=[int(x[1]) for x in L if x[3]=='0']
print(' '.join(map(str,B+X)))")
python3 mkkeysL.py ctl/s$s.keys --dom ctl/s$s.dom $ORD 2>/dev/null
NORM=none timeout 3000 ./searchL ctl/s$s.dom ctl/s$s.keys $t $N $E > ctl/s$s.L 2>&1
python3 checkctl.py ctl/s$s.info ctl/s$s.L
