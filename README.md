# fst-cluster

Development area for a new cluster algorithm for the STAR Forward Silicon Tracker (FST):
`StFstStripGroupClusterAlgo`, meant to replace `StFstScanRadiusClusterAlgo` in
`StRoot/StFstClusterMaker` (star-sw, branch `akio202607` of jdbrice/star-sw-1).

## Layout

| Path | What |
|---|---|
| `StFstStripGroupClusterAlgo.h/.cxx` | New strip-group algorithm (clustering type 3): contiguous hit φ strips at one r strip |
| `StFstScanRadiusClusterAlgo.h/.cxx` | Scan-radius algorithm with `setMergeAcrossR()` (default: no merging across r) |
| `runFstStripGroupCluster.C` | bfc macro: swap the algorithm before `Init()` (algo 0-3) |
| `bfc.C`, `runFstCompare.sh` | Local bfc.C with the `FSTCLU_ALGO` hook, and a script running one DAQ file per algorithm |
| `toy_test.cxx`, `test_scanradius.cxx`, `toy_stubs/` | Logic tests with stand-in STAR classes (no STAR needed) |
| `data_test/` | Run all algorithms on the FST raw hits stored in a MuDst and compare (see its README) |
| `qa/` | QA of two MuDsts made with the old and new cluster maker: `fstQA.C` (ROOT) and `fstQA.py` (uproot), see its README |
| `github_upload/` | Patches against star-sw `akio202607` and the same files in `StRoot/` layout |

## Toy tests

```bash
cp StFstStripGroupClusterAlgo.h toy_stubs/StFstClusterMaker/
g++ -std=c++11 -Itoy_stubs toy_test.cxx StFstStripGroupClusterAlgo.cxx toy_stubs/StFstIClusterAlgo.cxx -o toy_test && ./toy_test
rm toy_stubs/StFstClusterMaker/StFstStripGroupClusterAlgo.h
g++ -std=c++11 -Itoy_stubs -I. test_scanradius.cxx StFstScanRadiusClusterAlgo.cxx toy_stubs/StFstScanRadiusOrig.cxx toy_stubs/StFstIClusterAlgo.cxx -o test_scanradius && ./test_scanradius
```

## Status

- Toy tests pass; both algorithms compile against the real StEvent/StFstUtil headers.
- On st_fwd_23072034_raw_5500027 (100 events) the original algorithm reproduces the MuDst FstHits 8800/8800.
- Split counters (2026-12-17): `StFstStripGroupClusterAlgo` prints one `FstSplitStats event N: ...` line per event
  (this event and running totals: strip groups, split candidates, valleys split / not split). Clusters unchanged.
  On the 100-event file: 10534 strip groups, 166 with >= 2 seed peaks, 457 valleys tested, 31 split, 426 not split,
  25 events with a split. Summarise a log with: `grep "FstSplitStats event" log | tail -1`
- Not yet built with cons in star-sw or run in root4star.
