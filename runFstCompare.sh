#!/bin/bash
# Run the same DAQ file through bfc.C once per FST cluster algorithm, each in its
# own folder (bfc names the output after the input, so runs would overwrite each other).
#
# Usage (in a star-sw environment, from the folder that holds bfc.C):
#   ./runFstCompare.sh /path/to/st_fwd_23072034_raw_5500027.daq 100 ["<chain options>"] ["default scanorig scan group"]
#
#   default  : chain default, FSTCLU_ALGO unset
#   scanorig : StFstScanRadiusClusterAlgo, original behaviour (merge across r)
#   scan     : StFstScanRadiusClusterAlgo, no merge across r
#   group    : StFstStripGroupClusterAlgo (cuts from FSTCLU_* variables, else class defaults)
# "scanorig"/"scan" need the modified StFstScanRadiusClusterAlgo built in star-sw.
#
# The default chain is defChain from bfc.C without ",Display" (assumption: replace it
# with the chain that produced your MuDst if that differs).
set -u
DAQ=$(readlink -f "$1")
NEV=${2:-100}
CHAIN=${3:-"B2022a,BAna,ppOpt,trgd,ZDCvtx,fcs,fst,ftt,fstMuRawHit,-ITTF,-TpcIT,-iTpcIT,-tpx,-tpcx,-TpcHitMover,BEmcChkStat,-EventQA,-picoWrite"}
ALGOS=${4:-"default scanorig scan group"}
BFC=$(readlink -f bfc.C)

for a in $ALGOS; do
   mkdir -p "fstclu_$a"
   (
      cd "fstclu_$a" || exit 1
      if [ "$a" = default ]; then unset FSTCLU_ALGO; else export FSTCLU_ALGO=$a; fi
      echo "=== $a -> $(pwd)/bfc.log"
      root4star -b -q -l "$BFC(1,$NEV,\"$CHAIN\",\"$DAQ\")" > bfc.log 2>&1
      echo "    exit code $?; FST lines:"; grep -E "ConfigureFstClusterAlgo|FST clustering algorithm" bfc.log | head -3
   )
done
