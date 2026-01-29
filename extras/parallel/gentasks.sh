#!/bin/sh

HFB3POINTS="/ccc/scratch/cont001/ocre/newsomej/nuc-study/HFB3-Points"
RUNSCRIPT="/ccc/scratch/cont001/ocre/newsomej/nuc-study/run.sh"

for filename in $HFB3POINTS/*.msg.gz; do
    name=$(basename "$filename" .msg.gz)

    # write the task
    printf "1-64 '$RUNSCRIPT' '$name' \n" >> tasklist.txt
done

