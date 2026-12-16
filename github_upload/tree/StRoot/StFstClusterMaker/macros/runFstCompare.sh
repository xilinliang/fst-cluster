#!/bin/bash
# Run the same DAQ file through bfc.C once per FST cluster algorithm, each in its
# own directory (bfc names the outputs after the input, so runs would overwrite
# each other). Uses the FSTCLU_ALGO hook in StRoot/macros/bfc.C.
#
# Usage, from the top of a star-sw checkout built with cons (after starver/setup):
#   StRoot/StFstClusterMaker/macros/runFstCompare.sh /path/to/st_fwd_xxx.daq 100 ["<chain>"] ["default scanorig scan group"]
#
#   default  : chain default, FSTCLU_ALGO unset
#   scanorig : StFstScanRadiusClusterAlgo, original behaviour (merge across r)
#   scan     : StFstScanRadiusClusterAlgo, no merge across r
#   group    : StFstStripGroupClusterAlgo (cuts from FSTCLU_* variables, else class defaults)
#
# Each run directory gets links to the checkout's StRoot and .$STAR_HOST_SYS, so the
# locally built libraries and macros (STAR's relative library/macro paths) are used.
# The default chain is an assumption (2022 FST/FTT chain with fstMuRawHit): pass the
# chain that produced your data as the third argument.
set -u
TOP=$(pwd)
DAQ=$(readlink -f "$1")
NEV=${2:-100}
CHAIN=${3:-"B2022a,BAna,ppOpt,trgd,ZDCvtx,fcs,fst,ftt,fstMuRawHit,-ITTF,-TpcIT,-iTpcIT,-tpx,-tpcx,-TpcHitMover,BEmcChkStat,-EventQA,-picoWrite"}
ALGOS=${4:-"default scanorig scan group"}

[ -d "$TOP/StRoot" ] || { echo "run this from the top of your star-sw checkout"; exit 1; }
[ -f "$DAQ" ]        || { echo "no such file: $1"; exit 1; }

for a in $ALGOS; do
   d="$TOP/fstclu_$a"
   mkdir -p "$d"
   ln -sfn "$TOP/StRoot" "$d/StRoot"
   [ -n "${STAR_HOST_SYS:-}" ] && [ -d "$TOP/.$STAR_HOST_SYS" ] && ln -sfn "$TOP/.$STAR_HOST_SYS" "$d/.$STAR_HOST_SYS"
   (
      cd "$d" || exit 1
      if [ "$a" = default ]; then unset FSTCLU_ALGO; else export FSTCLU_ALGO=$a; fi
      echo "=== $a -> $d/bfc.log"
      root4star -b -q -l "bfc.C(1,$NEV,\"$CHAIN\",\"$DAQ\")" > bfc.log 2>&1
      echo "    exit code $?; FST lines:"; grep -E "ConfigureFstClusterAlgo|FST clustering algorithm" bfc.log | head -3
   )
done
