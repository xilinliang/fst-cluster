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
 *
 * Split counters (diagnostic only, they do not change the clustering). After the
 * last wedge of every event one LOG_INFO line starting with "FstSplitStats event"
 * gives this event's counts and the running totals:
 *   groups       seeded strip groups
 *   cand         groups with >= 2 seed peaks, i.e. where a split was tried
 *   valleys      valleys tested (one per pair of neighbouring peaks)
 *   split        valleys below frac * min(peaks): the group was cut there
 *   notSplit     valleys above it: the two peaks stay in one cluster
 *   splitGroups  groups cut at least once
 * The totals also count events and events with >= 1 split. The last line of a job
 * is therefore the job total. setPrintSplitStats(false) turns the lines off.
 * Counts are made before the time window (step 4), which can still drop a piece.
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
   /// One "FstSplitStats event" LOG_INFO line per event (default true).
   void setPrintSplitStats(bool on)             { mPrintSplitStats = on; }

   /// Split counters (see the class comment), totals over all finished events
   enum ESplitStat {kGroups = 0, kCand, kValleys, kSplit, kNotSplit, kSplitGroups, kNSplitStat};
   Long64_t getSplitStat(int which) const       { return (which >= 0 && which < kNSplitStat) ? mStatTotal[which] : 0; }
   Long64_t getNEvents() const                  { return mNEvents; }
   Long64_t getNEventsWithSplit() const         { return mNEventsWithSplit; }
   /// print the totals with LOG_INFO ("FstSplitStats total: ...")
   void printSplitStats() const;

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
   bool  mPrintSplitStats;

   Long64_t mStatEvent[kNSplitStat];   //! counters of the current event
   Long64_t mStatTotal[kNSplitStat];   //! counters of all finished events
   Long64_t mNEvents;                  //! finished events
   Long64_t mNEventsWithSplit;         //! finished events with >= 1 split

   ClassDef(StFstStripGroupClusterAlgo, 0)
};

#endif
