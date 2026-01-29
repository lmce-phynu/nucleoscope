#!/bin/bash

name=$1

mypoint="$HFB3POINTS/$name.msg.gz"
myinput="$NUCLEOSCOPE_INPUTDIR/$name"
myoutput="$NUCLEOSCOPE_OUTPUTDIR/$name"
log="$NUCLEOSCOPE_LOGDIR/$name"

export OMP_NUM_THREADS=$CPUPERTASK
export OMP_DISPLAY_ENV=TRUE
#export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Create logdir and then redirect all output to it
mkdir -p "$NUCLEOSCOPE_LOGDIR"
{

# 0. setup dirs
echo "📁 Create folder structure"
mkdir -p "$myinput"
mkdir -p "$myoutput"

# 1. generate the config
echo "⚙️ Generate config"
python3 "$CONFIGURATOR" "$myinput" "$myoutput"

# 2. put the mesh inside the directory (?)
echo "📦 Copy mesh"
cp "$MESHFILE" "$myinput/mesh.csv"

# 3. recap all options for easier debugging
echo "📋 Config options"
echo "HFBPoint: $mypoint"
echo "Nucleoscope input dir: $myinput"
echo "Nucleoscope output dir: $myoutput"
echo "--- cfg.yaml ---"
cat "$myinput/cfg.yaml"
echo "--- mesh.csv ---"
cat "$myinput/mesh.csv"

# 4. convert the state using hfb3_to_nucleoscope
echo "⚙️ Convert the state"
if [ -f "$myinput/finished.flag" ]; then
	echo "  ⏭️ Skipping... State already created"
else
	if "$HFB3_TO_NUCLEOSCOPE" "$MESHFILE" "$mypoint" "$myinput"; then
		echo "  ✅ State converted"
		touch "$myinput/finished.flag"
	else
		echo "  ❌ An error occured"
	fi
fi

# 5. run the sampler
echo "⚙️ Run nucleoscope"
if [ -f "$myoutput/finished.flag" ]; then
	echo "  ⏭️ Skipping... Observables already calculated"
else
	if "$NUCLEOSCOPE" "$myinput/cfg.yaml"; then
		echo "  ✅ Finished"
		touch "$myoutput/finished.flag"
	else
		echo "  ❌ An error occured"
	fi
fi

} &> "$log"
# output redirect to logfile
