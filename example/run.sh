#!/bin/bash -l
#SBATCH -p elephant
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=10M
#SBATCH -t 24:00:00
#SBATCH --mail-type=begin
#SBATCH --mail-type=end
#SBATCH --mail-user=bschroe4@gwdg.de

module load compiler/latest
module load mkl/latest
module load gcc-dev10

echo "Running on: $HOSTNAME"

# SETUP DIRECTORIES
XDIR="/home/$LOGNAME/NucVib/bin"
if test "x${SLURM_JOB_ID}" != x ; then 
  RDIR=$SLURM_SUBMIT_DIR
  TDIR="/scratch/$LOGNAME/nucvib_$SLURM_JOB_ID"
else
  RDIR=`pwd`
  TDIR="/scratch/$LOGNAME/nucvib_$$"
fi
mkdir -p $TDIR
if test "x$?" != x0; then
  echo "!!!ERROR!!! Could not create scratch directory: $TDIR"
  echo "Aborting ..."
  exit
fi  
#
cd $RDIR
if [ -f "fit.out" ] || [ -f "vib.out" ]; then
  i=1
  for (( ; ; )); do
    if test ! -d "out_$i" ; then
      arcd="out_$i"
      break
    fi
    i=$((i+1)) 
  done
  echo "Old output detected... archiving run to: $arcd"
  mkdir $arcd
  for suf in fit.out vib.out *.pot dens_*; do
    cp $suf $arcd/$suf 2>/dev/null
    rm $suf
  done
fi

if [ ! -f "fit.vor" ]; then
  echo "!!!ERROR!!! No input for NucFit found."
  echo "Aborting ..."
  exit
fi
if [ ! -f "vib.vor" ]; then
  echo "!!!ERROR!!! No input for NucVib found."
  echo "Aborting ..."
  exit
fi

cp -r $RDIR/* $TDIR/.
cd $TDIR
cat fit.vor pot.dat > fit.inp
$XDIR/nucfit.x < fit.inp > fit.out
if test "x$?" != x0; then
  echo "!!!ERROR!!! NucFit did not finish properly."
  echo "Aborting ..."
  cp -rn $TDIR/* $RDIR/.
  exit
fi  
rm fit.inp

nc=`cat nmode.pot | wc -l`
snc=`printf "%-10.1f\n" "$nc"`
l=`cat vib.vor | wc -l`
head -n 3 vib.vor | sed "s/XXXXXXXXXX/${snc}/" > vib.inp
cat nmode.pot >> vib.inp
tail -n $((l-3)) vib.vor >> vib.inp
$XDIR/nucvib.x < vib.inp > vib.out
if test "x$?" != x0; then
  echo "!!!ERROR!!! NucFit did not finish properly."
  echo "Aborting ..."
  cp -rn $TDIR/* $RDIR/.
  exit
fi  
rm vib.inp

cp -rn $TDIR/* $RDIR/.
cd $RDIR
rm -r $TDIR

exit
