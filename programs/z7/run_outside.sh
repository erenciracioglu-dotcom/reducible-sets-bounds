#!/bin/sh
K=/home/claude/astra_lrat/proof7
for i in 11 10 09 08 07 06 05 04 03 02 01; do
  s=$(date +%s); /home/claude/tools/lrat-trim/lrat-trim $K/case$i.cnf $K/case$i.lrat > lt_$i.txt 2>&1; e=$?
  echo "lrat-trim case$i exit=$e $(grep -m1 '^s ' lt_$i.txt) ($(( $(date +%s)-s ))s)"
done
for i in 11 10 09 08 07 06 05 04 03 02 01; do
  s=$(date +%s); /home/claude/tools/cake_lpr/cake_lpr --CML_HEAP_SIZE=5000 --CML_STACK_SIZE=1000 $K/case$i.cnf $K/case$i.lrat > cl_$i.txt 2>&1; e=$?
  echo "cake_lpr  case$i exit=$e $(grep -m1 -E '^s |^c ' cl_$i.txt) ($(( $(date +%s)-s ))s)"
done
echo ALLDONE
