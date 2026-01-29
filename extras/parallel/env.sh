# Data directories
export JOBDIR="/ccc/scratch/cont001/ocre/newsomej/nuc-study"
export HFB3POINTS=$JOBDIR"/HFB3-Points"
export NUCLEOSCOPE_INPUTDIR=$JOBDIR"/input"
export NUCLEOSCOPE_OUTPUTDIR=$JOBDIR"/output"
export NUCLEOSCOPE_LOGDIR=$JOBDIR"/log/"
export MESHFILE=$JOBDIR"/mesh.csv"

# Programs
export NUCLEOSCOPEDIR="/ccc/scratch/cont001/ocre/newsomej/nucleoscope/"
export RUNSCRIPT=$NUCLEOSCOPEDIR"/tools/parallel/run.sh"
export HFB3_TO_NUCLEOSCOPE=$NUCLEOSCOPEDIR"/tools/hfb3_to_nucleoscope/hfb3-to-nucleoscope"
export NUCLEOSCOPE=$NUCLEOSCOPEDIR"/bin/sampler"
export CONFIGURATOR=$NUCLEOSCOPEDIR"/tools/parallel/gencfg.py"

# Run config
export CPUPERTASK=1

echo "🖥️ Nucleoscope: $NUCLEOSCOPEDIR"
echo "📁 Current job: $JOBDIR"
