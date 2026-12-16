// Run FST cluster algorithms on raw hits exported from a MuDst (stub STAR classes).
//   A = original StFstScanRadiusClusterAlgo (akio202607, use-after-free lines removed)
//   B = modified StFstScanRadiusClusterAlgo, default (no merge across r)
//   C = StFstStripGroupClusterAlgo, default cuts
// Build (from fst-cluster/): see README.txt
// Input : rawhits.txt  (ev channelId geoId seedflag maxTb idTruth q[9] err[9])
// Output: clusters_A.txt, clusters_B.txt, clusters_C.txt
//         (ev wedge sensor r phi q err n nR nPhi maxTb apv type)
#include "StFstScanRadiusClusterAlgo.h"
#include "StFstScanRadiusOrig.h"
#include "StFstStripGroupClusterAlgo.h"
#include "StFstUtil/StFstCollection.h"
#include <cstdio>
#include <vector>
#include <map>
StFstIClusterAlgo::~StFstIClusterAlgo() {}

int main()
{
   FILE *in = fopen("rawhits.txt", "r");
   std::map<int, std::vector<StFstRawHit *> > events;
   int ev, ch, geo, seed, mtb, truth;
   while (fscanf(in, "%d %d %d %d %d %d", &ev, &ch, &geo, &seed, &mtb, &truth) == 6) {
      StFstRawHit *h = new StFstRawHit;
      for (int t = 0; t < 9; t++) if (fscanf(in, "%f", &h->q[t]) != 1) return 1;
      for (int t = 0; t < 9; t++) if (fscanf(in, "%f", &h->e[t]) != 1) return 1;
      // decoding as in StEvent/StFstRawHit.cxx (getDisk/getWedge/getPhiStrip/getRStrip/getApv/getSensor)
      const int stripsPerWedge = 1 * 512 + 2 * 256;
      h->disk  = 1 + geo / (stripsPerWedge * 12);
      h->wedge = 1 + geo / stripsPerWedge;
      h->phi   = (geo % stripsPerWedge) % 128;
      h->r     = (geo % stripsPerWedge) / 128;
      h->apv   = ((ch % (3 * 2048)) % 2048) / 128;
      int strip = ch % stripsPerWedge;
      h->sensor = (strip < 512) ? strip / 512 : strip / 256 - 1;
      h->geo = geo;
      h->seedflag = seed; h->maxTb = mtb; h->truth = truth;
      events[ev].push_back(h);
   }
   fclose(in);

   const char *names[3] = {"A", "B", "C"};
   for (int a = 0; a < 3; a++) {
      char fn[64]; sprintf(fn, "clusters_%s.txt", names[a]);
      FILE *out = fopen(fn, "w");
      for (std::map<int, std::vector<StFstRawHit *> >::iterator it = events.begin(); it != events.end(); ++it) {
         StFstIClusterAlgo *algo;
         if (a == 0) algo = new StFstScanRadiusOrig;
         else if (a == 1) algo = new StFstScanRadiusClusterAlgo;
         else algo = new StFstStripGroupClusterAlgo;
         algo->setUsedTimeBin(255);   // StFstClusterMaker default mTimeBin = UCHAR_MAX
         algo->setSplitFlag(true);    // StFstClusterMaker default mSplitCluster = true

         StFstCollection *c = new StFstCollection; c->ntb = 3;
         for (size_t i = 0; i < it->second.size(); i++) c->raw[it->second[i]->wedge - 1].v.push_back(it->second[i]);
         algo->doClustering(*c);
         for (int w = 0; w < 36; w++)
            for (size_t i = 0; i < c->clu[w].v.size(); i++) {
               StFstCluster *cl = c->clu[w].v[i];
               fprintf(out, "%d %d %d %.4f %.4f %.4f %.4f %d %d %d %d %d %d\n", it->first, cl->wedge, cl->sensor, cl->r, cl->phi,
                       cl->q, cl->e, cl->n, cl->nr, cl->np, cl->tb, cl->apv, cl->type);
            }
      }
      fclose(out);
   }
   return 0;
}
