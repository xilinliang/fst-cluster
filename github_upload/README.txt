FST clustering changes, prepared for star-sw (base: jdbrice/star-sw-1, branch akio202607, d3884d6)
=============================================================================================

Contents
  0001-StFstClusterMaker-strip-group-clustering.patch   commit 1 (StRoot/StFstClusterMaker)
  0002-bfc-FSTCLU_ALGO-hook.patch                      commit 2 (StRoot/macros/bfc.C)
  0003-OPTIONAL-define-StFstIClusterAlgo-destructor.patch   NOT applied by default, see below
  0004-rename-StFstRunClusterAlgo-to-StFstStripGroupClusterAlgo.patch
                                                       only for a branch that already has the OLD 0001 (see below)
  tree/                                                the same changed files in repo layout (copy instead of patching)

0001-0003 were checked with "git apply --check" against akio202607 (d3884d6); 0004 against
akio202607 + the old 0001, with and without the old 0002.

Target: all branches and pushes go to xilinliang/star-sw ("origin").
Nothing is pushed to, or opened against, jdbrice/star-sw-1 (read-only source of the base code).

Steps (in your own star-sw clone, origin = xilinliang/star-sw)
  git fetch origin akio202607:refs/remotes/origin/akio202607
  git checkout -b fst-run-cluster-algo origin/akio202607
  git apply /path/to/0001-StFstClusterMaker-strip-group-clustering.patch
  cons                                                  # build; see "Not yet done" below
  git add StRoot/StFstClusterMaker
  git commit -F - <<'EOF'
FST: add StFstStripGroupClusterAlgo; scan-radius no longer merges across r

- New StFstStripGroupClusterAlgo (clustering type 3): per (sensor, r strip)
  groups of contiguous phi strips (strip groups) containing a seed, optional neighbour/seed S/N cuts,
  split at local minima, seed time-bin window, charge-weighted float phi,
  quadrature charge error. All cuts have setters; defaults apply no extra cut.
- StFstScanRadiusClusterAlgo: new setMergeAcrossR(), default false = no merging
  of different r strips (step 1) and phi merging only within the same r strip
  (step 2); true restores the original behaviour. Also fixes the use-after-free
  in step 1, the max-ADC pick, and iterator handling after erase in step 2.
  Public destructor and ClassDef added so macros can create/configure it.
- macros/runFstStripGroupCluster.C (algo 0-3) and macros/runFstCompare.sh for
  old-vs-new comparisons on the same DAQ file.
EOF
  git apply /path/to/0002-bfc-FSTCLU_ALGO-hook.patch
  git add StRoot/macros/bfc.C
  git commit -F - <<'EOF'
bfc.C: optional FSTCLU_ALGO hook to choose the FST clustering algorithm

Reads FSTCLU_ALGO (group | scan | scanorig; "run" = old name of group),
FSTCLU_SPLIT and FSTCLU_* cut
variables after Instantiate() and before Init(). Does nothing when they are
unset, so default bfc behaviour is unchanged.
EOF
  git push -u origin fst-run-cluster-algo

Rename (2026-12-16): "run" -> "strip group", StFstRunClusterAlgo -> StFstStripGroupClusterAlgo
  The algorithm is unchanged; only names changed: class, file names, enum
  kFstStripGroupClusterAlgo (still clustering type 3), macro runFstStripGroupCluster.C,
  bfc hook value FSTCLU_ALGO=group ("run" still accepted), runFstCompare.sh folder fstclu_group.
  Branch that already has the OLD 0001 committed (e.g. fst-run-cluster-algo on starsub):
    git apply $UP/0004-rename-StFstRunClusterAlgo-to-StFstStripGroupClusterAlgo.patch
    git add -A StRoot/StFstClusterMaker
    git commit -F $UP/COMMIT_MSG_0004.txt
    cons      # rebuild: the library now holds StFstStripGroupClusterAlgo
  0004 does not touch bfc.C: apply the NEW 0002 if you want the hook in StRoot/macros/bfc.C.

Decisions for you before pushing
  * 0002 changes the shared StRoot/macros/bfc.C (inert unless FSTCLU_* is set).
    If you'd rather not touch bfc.C, skip 0002: runFstStripGroupCluster.C does the same
    job without it (runFstCompare.sh needs 0002).
  * 0003: ~StFstIClusterAlgo() is declared pure virtual (StFstIClusterAlgo.h:23)
    but defined nowhere, so deleting any algorithm needs a symbol that does not
    exist (an issue today too: StFstClusterMaker's destructor deletes the algorithm).
    0003 adds an inline empty definition in the header; StFstIClusterAlgo.cxx stays
    unchanged. Apply it only if you agree to touch the base-class header.
  * Default behaviour change: StFstScanRadiusClusterAlgo is the chain default
    (StFstClusterMaker.cxx:97), so with 0001 the standard FST hits change (no
    r merging) for everyone using the branch. To keep the old default, set the
    constructor's mMergeAcrossR to true.

Checked so far
  * Both algorithms compile against the real StEvent/StFstUtil headers of
    akio202607 (ROOT and logger classes stubbed).
  * Toy tests (fst-cluster/toy_test.cxx, test_scanradius.cxx): all pass.
  * Data: on st_fwd_23072034_raw_5500027 (100 events) the original algorithm
    reproduces the MuDst FstHits 8800/8800 (fst-cluster/data_test).

Not yet done
  * cons build in star-sw (ROOT dictionary generation for the ClassDef classes).
  * root4star run of bfc.C / the macros.
  * StFstHitMaker still truncates phi to int and sets no position error.
The toy tests, stubs and data_test scripts stay in fst-cluster/ (not part of the push).

Split counters (2026-12-17): 0005-StFstStripGroupClusterAlgo-split-counters.patch
  Diagnostic only: the clusters do not change (100-event check: identical output).
  Adds one LOG_INFO line per event, "FstSplitStats event N: ... | total: ...", with
  seeded strip groups, groups with >= 2 seed peaks, valleys tested / split / not split,
  groups cut at least once, events with >= 1 split. The last such line in a log is the
  job total. setPrintSplitStats(false) turns it off.
  On a branch that already has 0001 (and 0004 if needed):
    git apply $UP/0005-StFstStripGroupClusterAlgo-split-counters.patch
    git add StRoot/StFstClusterMaker
    git commit -F $UP/COMMIT_MSG_0005.txt
    cons
  Or copy tree/StRoot/StFstClusterMaker/StFstStripGroupClusterAlgo.* over the branch files.
