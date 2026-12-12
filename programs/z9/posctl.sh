#!/bin/sh
while read a b c d; do
  r=$(timeout 300 ./pre9b 30 1 $a $b $c $d)
  case "$r" in FOUND*) echo "$a $b $c $d -> $r"; echo POSDONE; exit 0;; esac
  echo "$a $b $c $d -> none (${r##*secs=}s)"
done < pre4.txt
echo "POSDONE (no 30-set found in any case: would indicate a bug)"
