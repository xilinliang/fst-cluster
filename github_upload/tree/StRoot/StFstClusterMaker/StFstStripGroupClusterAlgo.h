#ifndef StFstStripGroupClusterAlgo_hh
#define StFstStripGroupClusterAlgo_hh

#include "Rtypes.h"
#include "StFstClusterMaker/StFstIClusterAlgo.h"

class StFstCollection;
class StFstRawHit;
class StFstRawHitCollection;
class StFstClusterCollection;


/**
 * Strip-group FST clustering (replacement candidate for StFstScanRadiusClusterAlgo).
 * Called once per wedge by StFstIClusterAlgo::doClustering(StFstCollection&).
 *
 * 1) Sort    raw hits by (sensor, r strip) inside the wedge; never merge across
 *            r segments or across sensors.
 * 2) Group   sort strips by phi and form strip groups: contiguous strips (|dphi| = 1)
 *            that passed zero suppression (and the optional neighbour cut).
 * 3) Seed    keep strip groups with >= 1 seed strip; optionally split a group at local
 *            minima between two seed peaks (controlled by setSplitFlag(), which
 *            StFstClusterMaker sets, default true).
 * 4) Time    require the cluster seed's max time bin to be in [tbMin, tbMax].
 * 5) Output  charge-weighted phi strip (float), r strip index (the hit maker
 *            converts it to the segment centre), charge error summed in
 *            quadrature. Clustering type = 3.
 *
 * All cuts default to values that reproduce "no extra cut", so the default
 * behaviour differs from scan-radius only by steps 1, 2, 3 and 5.
 */
class StFstStripGroupClusterAlgo : public StFstIClusterAlgo
{
public:
   StFstStripGroupClusterAlgo();
   virtual ~StFstStripGroupClusterAlgo() {}

   /// keep the base-class wedge loop visible (otherwise hidden by the override)
   using StFstIClusterAlgo::doClustering;

   /// A strip joins a strip group only if charge/chargeErr (at its own max time bin)
   /// >= snr. Seed strips always pass. Default 0 = keep every ZS strip.
   void setNeighborSnrCut(float snr)            { mNeighborSnrCut = snr; }
   /// Extra seed requirement on top of the raw-hit seed flag: charge/chargeErr
   /// >= snr at the strip's max time bin. Default 0 = seed flag only.
   void setSeedSnrCut(float snr)                { mSeedSnrCut = snr; }
   /// In-time window for the seed's max time bin (inclusive). Default [0,255] = off.
   void setTimeWindow(int tbMin, int tbMax)     { mTbMin = tbMin; mTbMax = tbMax; }
   /// Split two seed peaks if the lowest strip between them is below
   /// frac * min(peak1, peak2). Default 0.6. Only used if the split flag is on.
   void setSplitValleyFraction(float frac)      { mSplitValleyFrac = frac; }
   /// Neighbour strips whose max time bin differs from the seed's by more than
   /// this are dropped from the cluster. Default -1 = off.
   void setMaxTimeBinDiff(int d)                { mMaxTbDiff = d; }

   enum {kFstStripGroupClusterAlgo = 3};

protected:
   virtual Int_t doClustering(const StFstCollection &fstCollection,
                              StFstRawHitCollection &rawHits,
                              StFstClusterCollection &clusters);

private:
   bool  isSeed(const StFstRawHit *hit) const;
   float peakCharge(const StFstRawHit *hit) const;   ///< charge at its own max time bin

   float mNeighborSnrCut;
   float mSeedSnrCut;
   int   mTbMin, mTbMax;
   float mSplitValleyFrac;
   int   mMaxTbDiff;

   ClassDef(StFstStripGroupClusterAlgo, 0)
};

#endif
