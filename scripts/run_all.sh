#!/bin/sh
# Full reproduction. Run from an empty work directory:
#   mkdir work && cp src/* lists/* scripts/* work/ && cd work && sh run_all.sh
# Needs gcc and Python 3 with numpy. Outputs go to ./logs and ./runs. Runs everything one after another;
# total about 3 hours on one core (enumerations about 1 hour, program B on the m9 case with longest secant 15
# is the longest search).
set -e
mkdir -p logs runs
gcc -O3 -march=native -o enum16 enum16.c
gcc -O3 -march=native -o enumB enumB.c
gcc -O3 -march=native -o searchA searchA.c
gcc -O3 -march=native -o searchB searchB.c
gcc -O3 -march=native -o searchL searchL.c
gcc -O2 -o dualhyp dualhyp.c
# 1. pattern lists (two enumerators), closure, Baer regression
for E in 1 2 3 4 5 6 7 12; do ./enum16 5 92 $E pat_t5_N92_E$E.txt; done > logs/enum16_t5.log 2>&1
for E in 1 2 3 4 5 6 7 9; do ./enum16 8 143 $E pat_t8_N143_E$E.txt; done > logs/enum16_t8.log 2>&1
for a in "5 92 12" "5 92 7" "5 92 6" "8 143 9" "8 143 7" "8 143 6"; do set -- $a; ./enumB $1 $2 $3 B_t$1_N$2_E$3.txt; done > logs/enumB.log 2>&1
for f in pat_t5_N92_E6.txt pat_t5_N92_E7.txt pat_t8_N143_E6.txt pat_t8_N143_E7.txt; do b=B_${f#pat_}; echo "$f $(sort $f | sha256sum | cut -c1-16) $b $(sort $b | sha256sum | cut -c1-16)"; done > logs/enum_compare.txt
for E in 2 3 4 5 6 7; do cmp pat_t5_N92_E$E.txt pat_t8_N143_E$E.txt && echo "E=$E: t=5 and t=8 lists identical"; done >> logs/enum_compare.txt
python3 checkclosure.py pat_t5_N92_E2.txt pat_t5_N92_E3.txt pat_t5_N92_E4.txt pat_t5_N92_E5.txt pat_t5_N92_E6.txt pat_t5_N92_E7.txt > logs/closure.log
for t in 1 2; do ./enum16 $t $((21*t)) 4 enum_t${t}_N$((21*t))_E4.txt; python3 baerctl.py $t > baer${t}_pats.txt; done > logs/baer_enum.log 2>&1
# 2. cases (orbits of the points of L_inf outside B) and dual hyperovals
python3 cases16.py 5 6 > cases.txt
./dualhyp > dualhyp.txt 2> logs/dualhyp.log
python3 mkreps.py dualhyp.txt > dualhyp_reps.txt 2>> logs/dualhyp.log
# 3. the 14 cases: tag, t, N, E, points of L_inf outside B
cat > caselist.txt <<'X'
m12_E7_c0 5 92 7 0,1,2,3,4
m12_E7_c1 5 92 7 0,1,2,3,8
m12_E7_c2 5 92 7 0,1,2,3,16
m12_E7_c3 5 92 7 0,1,2,10,13
m12_c4 5 92 6 0,1,2,3,4,5
m12_c5 5 92 6 0,1,2,3,4,6
m12_c6 5 92 6 0,1,2,3,4,7
m12_c7 5 92 6 0,1,2,3,8,10
m12_c8 5 92 6 0,1,2,3,8,11
m12_c9 5 92 6 0,1,2,3,8,13
m12_c10 5 92 6 0,1,2,3,8,14
m12_c11 5 92 6 0,1,2,3,8,15
m9_E7 8 143 7 0,1
m9_E6 8 143 6 0,1,2
X
while read tag t N E ext; do
  X=$(echo $ext | tr ',' ' ')
  B=$(python3 -c "e=set(map(int,'$ext'.split(','))); print(' '.join(str(d) for d in range(17) if d not in e))")
  if [ $E = 7 ]; then
    python3 mkdom.py pat_t5_N92_E7.txt 7 $X > runs/$tag.dom
    python3 mkkeysL.py runs/keys_$tag.txt pat_t5_N92_E7.txt $ext $B $X 2>/dev/null
    ./searchL runs/$tag.dom runs/keys_$tag.txt $t $N 7 > logs/L_$tag.out 2>&1
    TYPES=types_t5_N92.txt ./searchA runs/$tag.dom $t $N 7 > logs/A_$tag.out 2>&1
    ./searchB runs/$tag.dom $t $N 7 > logs/B_$tag.out 2>&1
  else
    python3 mod4hyp.py $ext > logs/mod4hyp_$tag.txt
    python3 runL_E6.py $t $N $tag $ext          # writes runsL/<tag>.log (concurrent branch + all dual hyperoval classes)
    python3 mkdom_gamma.py pat_t5_N92_E7.txt pat_t5_N92_E6.txt "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0" $X > runs/${tag}_conc.dom
    NORM=hom TYPES=types_t5_N92.txt ./searchA runs/${tag}_conc.dom $t $N 6 > logs/A_${tag}_conc.out 2>&1
    NORM=hom ./searchB runs/${tag}_conc.dom $t $N 6 > logs/B_${tag}_conc.out 2>&1
  fi
done < caselist.txt
grep -H "^solutions" logs/*_*.out; grep -H TOTAL runsL/*.log; grep -H surviving logs/mod4hyp_*.txt
