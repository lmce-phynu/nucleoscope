#!/bin/bash

LIST=false
while getopts "hl" arg; do
  case $arg in
    h)
      echo "usage"
      ;;
    l)
      LIST=true
      ;;
  esac
done

echo "🔎 Checking progress"

a=0
b=0
c=0
for filename in $HFB3POINTS/*.msg.gz; do
    name=$(basename "$filename" .msg.gz)
    a=$((a+1))

    isdiscrete=false
    if [ -f "$NUCLEOSCOPE_INPUTDIR/$name/u_n.csv" ]; then
        b=$((b+1))
	isdiscrete=true
    fi

    isfinished=false
    if [ -f "$NUCLEOSCOPE_OUTPUTDIR/$name/observables_0" ]; then
        c=$((c+1))
	isfinished=true
    fi

    if $LIST ; then
        if [ "$isfinished" = true ]; then
	  echo ✅ $name
	elif [ "$isdiscrete" = true ]; then
	  echo 📦 $name
	else
	  echo 📃 $name
	fi
    fi

done

echo "  📃 Tasks:    $a"
echo "  📦 Discrete: $b"
echo "  ✅ Finished: $c"
