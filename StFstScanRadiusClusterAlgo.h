#ifndef StFstScanRadiusClusterAlgo_hh
#define StFstScanRadiusClusterAlgo_hh

#include "Rtypes.h"
#include "StFstClusterMaker/StFstIClusterAlgo.h"

class StFstCollection;
class StFstRawHitCollection;
class StFstClusterCollection;


/**
 * Concrete implementation of a simple algorithm for clustering of the raw hits
 * registered by the 2D FST sensors. The clustering is done sequentially--first
 * in phistrips and then the phistrip-wise proto-clusters are grouped in neighboring
 * phistrips.
 *
 * 1) Reads all raw hits per wedge (three sensors) and groups into vectors
 * (each vector corresponds to a sensor phistrip).
 * 2) Does clustering in individual phistrip.
 * 3) Does clustering in neighboring phistrips.
 * 4) Fill hit collections.
 *
 * Merge-across-r switch (setMergeAcrossR):
 *  false (default): every raw hit is its own proto-cluster in step 2 (no
 *         merging of different r strips in one phistrip), and step 3 merges
 *         neighbouring phistrips only if they have the same r strip.
 *  true : original behaviour (all r strips of a phistrip merged, step-3
 *         cut |dr| < 3.5 r strips).
 *
 * \author Shenghui Zhang \date Sep 2021
 */
class StFstScanRadiusClusterAlgo : public StFstIClusterAlgo
{
public:
   StFstScanRadiusClusterAlgo() : mMergeAcrossR(false) {}
   virtual ~StFstScanRadiusClusterAlgo() {}

   /// true = original behaviour (merge all r strips of one phistrip)
   void setMergeAcrossR(bool merge = false) { mMergeAcrossR = merge; }

protected:
   enum {kFstScanRadiusClusterAlgo = 2};

   virtual Int_t doClustering(const StFstCollection &fstCollection, StFstRawHitCollection &rawHits, StFstClusterCollection &clusters );

private:
   bool mMergeAcrossR;

   ClassDef(StFstScanRadiusClusterAlgo, 0)   // dictionary, so macros can create/configure it
};

#endif
