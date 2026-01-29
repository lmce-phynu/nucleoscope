#!/bin/sh

echo "⚙️ Generating tasks for $HFB3POINTS"
c=0
for filename in $HFB3POINTS/*.msg.gz; do
    name=$(basename "$filename" .msg.gz)

    # write the task
    printf "1-$CPUPERTASK '$RUNSCRIPT' '$name' \n" >> $JOBDIR/tasklist.txt
    c=$((c+1))
done

# cat $JOBDIR/tasklist.txt
echo "✅ Wrote $JOBDIR/tasklist.txt ($c tasks)"
