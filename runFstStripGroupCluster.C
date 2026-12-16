// Test macro: run the standard BFC chain, but swap the FST clustering algorithm
// before Init(). No change to bfc.C or to the default chain is needed.
//
// Usage (from a star-sw checkout where StFstClusterMaker has been built with cons):
//   root4star -b -q 'StRoot/StFstClusterMaker/macros/runFstStripGroupCluster.C(100, "st_fwd_xxx.daq", "<your usual FST chain options>", 1)'
//
//   algo = 0 : chain default (StFstClusterMaker creates StFstScanRadiusClusterAlgo)
//   algo = 1 : StFstStripGroupClusterAlgo (cuts from the arguments below)
//   algo = 2 : StFstScanRadiusClusterAlgo, setMergeAcrossR(true)  (original behaviour)
//   algo = 3 : StFstScanRadiusClusterAlgo, setMergeAcrossR(false) (no merging across r)
//
// Run each choice on the same input in its own directory (output names follow the
// input), or use macros/runFstCompare.sh with the FSTCLU_ALGO hook in bfc.C.
// In StFstHitCollection the clustering type is 2 (scan-radius) or 3 (strip-group).

class StBFChain;
class StMaker;

void runFstStripGroupCluster(int         nEvents     = 100,
                      const char *inFile      = "input.daq",
                      const char *chainOpts   = "",      // your usual FST/forward chain string
                      int         algo        = 1,
                      bool        split       = true,    // split at local minima
                      float       neighborSnr = 0.,      // 0 = keep all ZS strips
                      float       seedSnr     = 0.,      // 0 = raw-hit seed flag only
                      int         tbMin       = 0,       // in-time window for the seed max time bin
                      int         tbMax       = 255,     // [0,255] = no timing cut
                      float       valleyFrac  = 0.6,
                      int         maxTbDiff   = -1)      // -1 = off
{
   gROOT->LoadMacro("bfc.C");
   bfc(-1, chainOpts, inFile);          // Last < 0: makers are created but not initialised
   StBFChain *ch = (StBFChain *) gROOT->ProcessLine("chain;");

   StMaker *clu = ch->GetMaker("fst_cluster");
   if (!clu) { cout << "runFstStripGroupCluster: no fst_cluster maker in this chain" << endl; return; }

   gROOT->ProcessLine(Form("((StFstClusterMaker*)%p)->setClusterSplitFlag(%d);", (void *) clu, split ? 1 : 0));

   if (algo == 1) {
      gROOT->ProcessLine(Form(
         "{ StFstStripGroupClusterAlgo *a = new StFstStripGroupClusterAlgo();"
         "  a->setNeighborSnrCut(%f); a->setSeedSnrCut(%f);"
         "  a->setTimeWindow(%d, %d); a->setSplitValleyFraction(%f); a->setMaxTimeBinDiff(%d);"
         "  ((StFstClusterMaker*)%p)->setClusterAlgo(a); }",
         neighborSnr, seedSnr, tbMin, tbMax, valleyFrac, maxTbDiff, (void *) clu));
      cout << "runFstStripGroupCluster: using StFstStripGroupClusterAlgo" << endl;
   }
   else if (algo == 2 || algo == 3) {
      gROOT->ProcessLine(Form(
         "{ StFstScanRadiusClusterAlgo *a = new StFstScanRadiusClusterAlgo(); a->setMergeAcrossR(%d);"
         "  ((StFstClusterMaker*)%p)->setClusterAlgo(a); }",
         algo == 2 ? 1 : 0, (void *) clu));
      cout << "runFstStripGroupCluster: using StFstScanRadiusClusterAlgo, merge across r = " << (algo == 2) << endl;
   }
   else if (algo == 0) {
      cout << "runFstStripGroupCluster: using the chain default (StFstScanRadiusClusterAlgo)" << endl;
   }
   else {
      cout << "runFstStripGroupCluster: unknown algo " << algo << " (use 0-3)" << endl;
      return;
   }

   if (ch->Init() >= kStEOF) { cout << "runFstStripGroupCluster: Init failed" << endl; return; }
   ch->EventLoop(1, nEvents);
   ch->Finish();
}
