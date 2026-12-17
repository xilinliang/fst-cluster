#include "StFstClusterMaker/StFstStripGroupClusterAlgo.h"

#include "St_base/StMessMgr.h"
#include "StEvent/StEnumerations.h"
#include "StEvent/StFstConsts.h"
#include "StEvent/StFstRawHit.h"
#include "StFstUtil/StFstCollection.h"
#include "StFstUtil/StFstRawHitCollection.h"
#include "StFstUtil/StFstCluster.h"
#include "StFstUtil/StFstClusterCollection.h"

#include <cmath>
#include <map>
#include <vector>


StFstStripGroupClusterAlgo::StFstStripGroupClusterAlgo() :
   mNeighborSnrCut(0.), mSeedSnrCut(0.), mTbMin(0), mTbMax(255),
   mSplitValleyFrac(0.6), mMaxTbDiff(-1), mPrintSplitStats(true),
   mNEvents(0), mNEventsWithSplit(0)
{
   for (int i = 0; i < kNSplitStat; ++i) mStatEvent[i] = mStatTotal[i] = 0;
   // the base class has no constructor; StFstClusterMaker::Make() sets these
   // before every call, but give them sane values anyway
   mSplitCluster = true;
   mTimeBin      = 255;
}


void StFstStripGroupClusterAlgo::printSplitStats() const
{
   const Long64_t *t = mStatTotal;
   LOG_INFO << "FstSplitStats total: events " << mNEvents << " eventsWithSplit " << mNEventsWithSplit
            << " groups " << t[kGroups] << " cand " << t[kCand] << " valleys " << t[kValleys]
            << " split " << t[kSplit] << " notSplit " << t[kNotSplit] << " splitGroups " << t[kSplitGroups]
            << " (valley fraction " << mSplitValleyFrac << ", split flag " << (mSplitCluster ? "on" : "off") << ")" << endm;
}


float StFstStripGroupClusterAlgo::peakCharge(const StFstRawHit *hit) const
{
   int tb = hit->getMaxTimeBin();
   if (tb < 0 || tb >= kFstNumTimeBins) tb = StFstRawHit::getDefaultTimeBin();
   return hit->getCharge(tb);
}


bool StFstStripGroupClusterAlgo::isSeed(const StFstRawHit *hit) const
{
   if (hit->getSeedhitflag() != 1) return false;
   if (mSeedSnrCut <= 0) return true;

   int tb = hit->getMaxTimeBin();
   if (tb < 0 || tb >= kFstNumTimeBins) tb = StFstRawHit::getDefaultTimeBin();
   const float err = hit->getChargeErr(tb);
   return err > 0 && hit->getCharge(tb) / err >= mSeedSnrCut;
}


Int_t StFstStripGroupClusterAlgo::doClustering(const StFstCollection &fstCollection,
                                        StFstRawHitCollection &rawHits,
                                        StFstClusterCollection &clusters)
{
   const int nTimeBins = fstCollection.getNumTimeBins();

   // split counters: StFstIClusterAlgo::doClustering(StFstCollection&) calls this for
   // wedges 0..35 in order, so wedge 0 starts an event and wedge 35 ends it
   if (&rawHits == fstCollection.getRawHitCollection(0))
      for (int i = 0; i < kNSplitStat; ++i) mStatEvent[i] = 0;
   const bool lastWedge = (&rawHits == fstCollection.getRawHitCollection(kFstNumWedges - 1));

   //---------------------------------------------------------------------------
   // Step 1: group by (sensor, r strip). r strip is 0-7 across the wedge
   // (0-3 inner sensor, 4-7 outer), phi strip 0-127. Raw hits are only read,
   // never copied or deleted.
   //---------------------------------------------------------------------------
   static const int kNPhi = kFstNumPhiSegPerSensor;
   std::vector<const StFstRawHit *> grid(kFstNumSensorsPerWedge * kFstNumRStripsPerWedge * kNPhi, nullptr);
   auto cell = [&](int s, int r, int p) -> const StFstRawHit *& {
      return grid[(s * kFstNumRStripsPerWedge + r) * kNPhi + p];
   };

   for (const StFstRawHit *hit : rawHits.getRawHitVec()) {
      if (!hit) continue;
      const int s = hit->getSensor(), r = hit->getRStrip(), p = hit->getPhiStrip();
      if (s < 0 || s >= kFstNumSensorsPerWedge || r < 0 || r >= kFstNumRStripsPerWedge || p < 0 || p >= kNPhi) {
         LOG_WARN << "StFstStripGroupClusterAlgo: raw hit out of range sensor " << s << " r " << r << " phi " << p << endm;
         continue;
      }
      const StFstRawHit *&c = cell(s, r, p);
      if (!c || peakCharge(hit) > peakCharge(c)) c = hit;   // duplicates should not happen
   }

   // strip accepted into a strip group: seed, or passes the optional neighbour cut
   auto accept = [&](const StFstRawHit *hit) -> bool {
      if (!hit) return false;
      if (mNeighborSnrCut <= 0 || isSeed(hit)) return true;
      int tb = hit->getMaxTimeBin();
      if (tb < 0 || tb >= kFstNumTimeBins) tb = StFstRawHit::getDefaultTimeBin();
      const float err = hit->getChargeErr(tb);
      return err > 0 && hit->getCharge(tb) / err >= mNeighborSnrCut;
   };

   struct Segment { int first, last; float wFirst, wLast; };

   int clusterLabel = 0;

   for (int s = 0; s < kFstNumSensorsPerWedge; ++s) {
      for (int r = 0; r < kFstNumRStripsPerWedge; ++r) {

         //---------------------------------------------------------------------
         // Step 2: strip groups = contiguous accepted strips in phi
         //---------------------------------------------------------------------
         int p = 0;
         while (p < kNPhi) {
            if (!accept(cell(s, r, p))) { ++p; continue; }

            std::vector<const StFstRawHit *> group;
            while (p < kNPhi && accept(cell(s, r, p))) group.push_back(cell(s, r, p++));

            const int n = group.size();
            std::vector<float> q(n);
            std::vector<bool>  seed(n);
            bool anySeed = false;
            for (int i = 0; i < n; ++i) {
               q[i] = peakCharge(group[i]);
               seed[i] = isSeed(group[i]);
               anySeed = anySeed || seed[i];
            }

            //------------------------------------------------------------------
            // Step 3: seed requirement and split at local minima
            //------------------------------------------------------------------
            if (!anySeed) continue;
            ++mStatEvent[kGroups];

            std::vector<Segment> segments;
            segments.push_back({0, n - 1, 1.f, 1.f});

            if (mSplitCluster && n >= 3) {
               std::vector<int> peaks;   // seed strips that are local maxima
               for (int i = 0; i < n; ++i) {
                  if (!seed[i]) continue;
                  if (i > 0     && !(q[i] >  q[i - 1])) continue;
                  if (i < n - 1 && !(q[i] >= q[i + 1])) continue;
                  peaks.push_back(i);
               }

               if (peaks.size() >= 2) {
                  ++mStatEvent[kCand];
                  segments.clear();
                  int   start  = 0;
                  float wStart = 1.f;
                  int   a      = peaks[0];

                  for (size_t k = 1; k < peaks.size(); ++k) {
                     const int b = peaks[k];
                     int v = a + 1;
                     for (int i = a + 1; i < b; ++i) if (q[i] < q[v]) v = i;

                     ++mStatEvent[kValleys];
                     if (v < b && q[v] < mSplitValleyFrac * std::min(q[a], q[b])) {
                        ++mStatEvent[kSplit];
                        // share the valley strip between the two clusters in
                        // proportion to the two peak heights
                        const float wLeft = q[a] / (q[a] + q[b]);
                        segments.push_back({start, v, wStart, wLeft});
                        start  = v;
                        wStart = 1.f - wLeft;
                        a      = b;
                     }
                     else {
                        ++mStatEvent[kNotSplit];
                        if (q[b] > q[a]) a = b;   // no split: keep the higher peak as reference
                     }
                  }
                  segments.push_back({start, n - 1, wStart, 1.f});
                  if (segments.size() > 1) ++mStatEvent[kSplitGroups];
               }
            }

            //------------------------------------------------------------------
            // Steps 4 and 5: time window and output, one cluster per segment
            //------------------------------------------------------------------
            for (const Segment &seg : segments) {
               auto weight = [&](int i) {
                  float w = 1.f;
                  if (i == seg.first) w *= seg.wFirst;
                  if (i == seg.last)  w *= seg.wLast;
                  return w;
               };

               // cluster seed = highest (weighted) seed strip in the segment
               int iSeed = -1;
               for (int i = seg.first; i <= seg.last; ++i)
                  if (seed[i] && (iSeed < 0 || weight(i) * q[i] > weight(iSeed) * q[iSeed])) iSeed = i;
               if (iSeed < 0) continue;

               const StFstRawHit *seedHit = group[iSeed];
               int seedTb = seedHit->getMaxTimeBin();
               if (seedTb < 0 || seedTb >= nTimeBins) seedTb = StFstRawHit::getDefaultTimeBin();

               if (seedTb < mTbMin || seedTb > mTbMax) continue;   // step 4

               const int usedTb = (mTimeBin < nTimeBins) ? mTimeBin : seedTb;

               float sumQ = 0., sumW = 0., sumQPhi = 0., sumErr2 = 0.;
               int   nStrips = 0;
               std::map<unsigned short, float> truthCharge;

               for (int i = seg.first; i <= seg.last; ++i) {
                  const StFstRawHit *hit = group[i];
                  if (mMaxTbDiff >= 0 && i != iSeed &&
                      std::abs((int)hit->getMaxTimeBin() - seedTb) > mMaxTbDiff) continue;

                  const float w   = weight(i);
                  const float c   = w * hit->getCharge(usedTb);
                  const float err = w * hit->getChargeErr(usedTb);
                  const float cw  = c > 0 ? c : 0.f;

                  sumQ    += c;
                  sumW    += cw;
                  sumQPhi += cw * hit->getPhiStrip();
                  sumErr2 += err * err;
                  ++nStrips;
                  truthCharge[hit->getIdTruth()] += cw;
               }

               const float meanPhi = sumW > 0 ? sumQPhi / sumW : (float)seedHit->getPhiStrip();

               // dominant MC contributor (0 = background / data)
               unsigned short idTruth = 0;
               float best = -1.;
               for (const auto &kv : truthCharge)
                  if (kv.first != 0 && kv.second > best) { best = kv.second; idTruth = kv.first; }

               const int wedge = seedHit->getWedge();
               StFstCluster *cl = new StFstCluster(wedge * 10000 + clusterLabel, seedHit->getDisk(), wedge, s,
                                                   seedHit->getApv(), (float)r, meanPhi, sumQ, std::sqrt(sumErr2),
                                                   kFstStripGroupClusterAlgo);
               cl->setNRawHits(nStrips);
               cl->setNRawHitsR(1);
               cl->setNRawHitsPhi(nStrips);
               cl->setMaxTimeBin(seedTb);
               cl->setIdTruth(idTruth);
               clusters.getClusterVec().push_back(cl);
               ++clusterLabel;
            }
         } // strip groups
      } // r strip
   } // sensor

   if (lastWedge) {
      const Long64_t *e = mStatEvent, *t = mStatTotal;
      ++mNEvents;
      if (e[kSplit] > 0) ++mNEventsWithSplit;
      for (int i = 0; i < kNSplitStat; ++i) mStatTotal[i] += e[i];
      if (mPrintSplitStats)
         LOG_INFO << "FstSplitStats event " << mNEvents << ": groups " << e[kGroups] << " cand " << e[kCand]
                  << " valleys " << e[kValleys] << " split " << e[kSplit] << " notSplit " << e[kNotSplit]
                  << " splitGroups " << e[kSplitGroups] << " | total: events " << mNEvents
                  << " eventsWithSplit " << mNEventsWithSplit << " groups " << t[kGroups] << " cand " << t[kCand]
                  << " valleys " << t[kValleys] << " split " << t[kSplit] << " notSplit " << t[kNotSplit]
                  << " splitGroups " << t[kSplitGroups] << endm;
      for (int i = 0; i < kNSplitStat; ++i) mStatEvent[i] = 0;
   }

   return kStOk;
}

ClassImp(StFstStripGroupClusterAlgo)
