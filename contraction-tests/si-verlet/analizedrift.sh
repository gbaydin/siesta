#!/bin/bash

dir1=reference/si_primitive.ANI
#dir2=reference/si_contracted.ANI
dir2=contracted/si8.ANI

rm -r compare
mkdir compare
paste $dir1 $dir2 > compare/test.txt

cd compare

for i in $(seq 1 8)
do
  if [ $i == 8 ]
  then
    j=0
  else
    j=`echo "$i+2" | bc`
  fi
  awk -v myv=$j 'NR%10 == myv' test.txt | awk '{ print sqrt( ($2 - $6)^2 + ($3 - $7)^2 + ($4 - $8)^2 ) }' > drift$i

  if [ $i == 2 ]
  then
    paste drift1 drift2 > alldrifts
  elif [ $i -gt 2 ] 
  then
    paste alldrifts drift$i > tmp
    mv tmp alldrifts
  fi
done

awk '{sum = 0; for (i = 1; i <= NF; i++) sum += $i; sum /= NF; print sum}' alldrifts > avgdrift

