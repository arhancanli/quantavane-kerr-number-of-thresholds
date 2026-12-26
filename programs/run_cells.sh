#!/bin/bash
# Usage: ./run_cells.sh first|second [GROUP NUMBER_OF_GROUPS]
# Runs the pieces of pieces_first.txt with cells.py, or those of pieces_second.txt with cells2.cpp (compiled here), and writes logs and lists to the folder first or second.
# With GROUP only every NUMBER_OF_GROUPS-th line is run, so that several machines can share the work. Afterwards: ./run_and_check.sh python3 cover.py, or cover2.py.
# Succeeds only if every piece ends with RESULT ALL CLOSED and the piece "neg" ends with RESULT LEFT OPEN with a rectangle that was not closed at the smallest width (not only for time). LIMIT = seconds for one piece; a piece that needs longer ends with RESULT LEFT OPEN.
which=$1; group=${2:-0}; groups=${3:-1}; LIMIT=${LIMIT:-900}; PY=${PYTHON:-python3}
case "$which" in first|second) ;; *) echo "usage: run_cells.sh first|second [GROUP NUMBER_OF_GROUPS]"; exit 2;; esac
mkdir -p "$which"
if [ "$which" = second ]; then
  hash=$("$PY" -c "import hashlib;print(hashlib.sha256(open('cells2.cpp','rb').read()).hexdigest()[:16])")
  ${CXX:-g++} -std=c++17 -O2 -ffp-contract=off -DSRC="\"$hash\"" -o second/cells2 cells2.cpp || exit 1
fi
bad=0; i=0
while read -r n a b c d e f g h mw; do
  [ -z "$n" ] && continue
  k=$((i % groups)); i=$((i + 1)); [ "$k" -ne "$group" ] && continue
  log=$which/$n.log; want="RESULT ALL CLOSED"; [ "$n" = neg ] && want="RESULT LEFT OPEN"
  if [ "$which" = second ]; then second/cells2 $a $b $c $d $e $f $g $h "$LIMIT" second/$n.txt $mw < /dev/null > "$log" 2>&1
  else "$PY" cells.py $a/$b $c/$d first/$n.txt "$LIMIT" $e/$f $g/$h $mw < /dev/null > "$log" 2>&1; fi
  last=$(tail -1 "$log"); [ "$n" = neg ] && grep -q 'smallest width 0,' "$log" && last="$last, but only for time"
  echo "$n: $(grep -o 'closed A.*for time [0-9]*)' "$log") $(grep -o '[0-9.]* s$' "$log" | tail -1) $last"
  [ "$last" = "$want" ] || { echo "$n is not as wanted"; bad=1; }
done < "pieces_$which.txt"
exit $bad
