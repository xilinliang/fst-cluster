Run the FST cluster algorithms on raw hits stored in a MuDst (no STAR needed).
  A = original StFstScanRadiusClusterAlgo (toy_stubs/StFstScanRadiusOrig.*)
  B = modified StFstScanRadiusClusterAlgo, default (no merge across r)
  C = StFstStripGroupClusterAlgo, default cuts
StFstClusterMaker defaults are used (time bin = UCHAR_MAX, split flag on).

From fst-cluster/data_test/:
  python3 export_mudst.py /path/to/file.MuDst.root           # writes rawhits.txt, fsthits.txt
  mkdir -p stubs_run && cp -r ../toy_stubs/. stubs_run/ && cp ../StFstStripGroupClusterAlgo.h ../StFstScanRadiusClusterAlgo.h stubs_run/StFstClusterMaker/
  g++ -std=c++11 -O2 -Istubs_run -I.. run_data.cxx ../StFstScanRadiusClusterAlgo.cxx ../StFstStripGroupClusterAlgo.cxx stubs_run/StFstScanRadiusOrig.cxx stubs_run/StFstIClusterAlgo.cxx -o run_data
  ./run_data                                                  # writes clusters_A/B/C.txt
  python3 compare.py

Check: A must reproduce the MuDst FstHits exactly when the MuDst was made with the default scan-radius algorithm.
st_fwd_23072034_raw_5500027 (100 events, 2026-12-15): 8800 / 8800 identical.
