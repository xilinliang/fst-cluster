// Toy test of the modified StFstScanRadiusClusterAlgo (stub STAR classes, no STAR needed).
// From this folder:
//   g++ -std=c++11 -Itoy_stubs -I. test_scanradius.cxx StFstScanRadiusClusterAlgo.cxx toy_stubs/StFstScanRadiusOrig.cxx toy_stubs/StFstIClusterAlgo.cxx -o test_scanradius && ./test_scanradius
// toy_stubs/StFstScanRadiusOrig.* is the original akio202607 code (class renamed, use-after-free
// delete lines removed so it can run), used only as the reference for setMergeAcrossR(true).
#include "StFstScanRadiusClusterAlgo.h"
#include "StFstScanRadiusOrig.h"
#include "StFstUtil/StFstCollection.h"
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <tuple>
#include <algorithm>
StFstIClusterAlgo::~StFstIClusterAlgo() {}

int nFail = 0;
int gUsedTb = 255;
#define CHECK(c) do { if (!(c)) { printf("   FAIL: %s\n", #c); ++nFail; } } while (0)

StFstRawHit *mk(int s, int r, int p, float q, bool seed, int maxTb = 1, float noise = 10, int apv = 0)
{
   StFstRawHit *h = new StFstRawHit; h->sensor = s; h->r = r; h->phi = p; h->seedflag = seed; h->maxTb = maxTb; h->apv = apv;
   for (int t = 0; t < 3; t++) { h->q[t] = (t == maxTb) ? q : 0.5f * q; h->e[t] = noise; }
   return h;
}

std::vector<StFstCluster *> run(StFstIClusterAlgo &a, std::vector<StFstRawHit *> hits, bool print = true)
{
   StFstCollection *c = new StFstCollection; c->raw[0].v = hits;
   a.setSplitFlag(true); a.setUsedTimeBin(gUsedTb); a.doClustering(*c);
   std::vector<StFstCluster *> v = c->clu[0].v;
   std::sort(v.begin(), v.end(), [](StFstCluster *x, StFstCluster *y) {
      return std::make_tuple(x->sensor, x->r, x->phi) < std::make_tuple(y->sensor, y->r, y->phi); });
   if (print) for (auto *cl : v)
      printf("   cl s=%d r=%.0f phi=%.3f q=%.1f e=%.2f n=%d nR=%d nPhi=%d\n", cl->sensor, cl->r, cl->phi, cl->q, cl->e, cl->n, cl->nr, cl->np);
   return v;
}

int main()
{
   // heap objects: the algorithm destructor is private (as in STAR); leaked on purpose
   StFstScanRadiusClusterAlgo &nw  = *new StFstScanRadiusClusterAlgo;   // default: no merge across r
   StFstScanRadiusClusterAlgo &old = *new StFstScanRadiusClusterAlgo; old.setMergeAcrossR(true);

   puts("A slide example (r0 41 seed, r3 41 non-seed, r1 44 seed, r3 45 seed)");
   puts("  new: expect 3 clusters r0/41, r1/44, r3/45; r3/41 dropped (no seed)");
   { auto v = run(nw, {mk(0,0,41,100,1), mk(0,3,41,30,0), mk(0,1,44,100,1), mk(0,3,45,100,1)});
     CHECK(v.size() == 3); if (v.size() == 3) { CHECK(v[0]->r == 0 && v[0]->q == 100); CHECK(v[1]->r == 1); CHECK(v[2]->r == 3 && v[2]->phi == 45); } }
   puts("  old mode: expect 2 clusters (41 merged in r -> r3 q130; 44+45 merged)");
   { auto v = run(old, {mk(0,0,41,100,1), mk(0,3,41,30,0), mk(0,1,44,100,1), mk(0,3,45,100,1)});
     CHECK(v.size() == 2); }

   puts("B same r, neighbouring phi: expect 1 cluster phi 10.333, nPhi 2");
   { auto v = run(nw, {mk(0,2,10,60,1), mk(0,2,11,30,1)});
     CHECK(v.size() == 1); if (v.size() == 1) { CHECK(fabs(v[0]->phi - 10.3333) < 1e-3); CHECK(v[0]->np == 2 && v[0]->nr == 1 && v[0]->n == 2); } }

   puts("C different r, neighbouring phi: expect 2 clusters (old mode: 1)");
   { auto v = run(nw, {mk(0,2,10,60,1), mk(0,3,11,30,1)}); CHECK(v.size() == 2); }
   { auto v = run(old, {mk(0,2,10,60,1), mk(0,3,11,30,1)}, false); CHECK(v.size() == 1); }

   puts("D chain of 3 phi strips, same r: expect 1 cluster nPhi 3, q 300");
   { auto v = run(nw, {mk(1,5,5,100,1), mk(1,5,6,100,1), mk(1,5,7,100,1)});
     CHECK(v.size() == 1); if (v.size() == 1) { CHECK(v[0]->np == 3 && v[0]->q == 300 && v[0]->phi == 6); } }

   puts("E two tracks at r0 and r2 over phi 5-6: expect 2 clusters, each nPhi 2");
   { auto v = run(nw, {mk(0,0,5,100,1), mk(0,2,5,100,1), mk(0,0,6,100,1), mk(0,2,6,100,1)});
     CHECK(v.size() == 2); if (v.size() == 2) { CHECK(v[0]->r == 0 && v[0]->np == 2); CHECK(v[1]->r == 2 && v[1]->np == 2); } }

   puts("F r0 phi5, r2 phi5-6: expect r0 single + r2 pair");
   { auto v = run(nw, {mk(0,0,5,100,1), mk(0,2,5,100,1), mk(0,2,6,50,1)});
     CHECK(v.size() == 2); if (v.size() == 2) { CHECK(v[0]->r == 0 && v[0]->np == 1); CHECK(v[1]->r == 2 && v[1]->np == 2 && v[1]->q == 150); } }

   puts("G non-seed neighbour still dropped (unchanged behaviour): expect 1 cluster n 1");
   { auto v = run(nw, {mk(0,0,5,100,1), mk(0,0,6,40,0)}); CHECK(v.size() == 1 && v[0]->n == 1); }

   puts("H outer sensors 1 and 2 at phi 63/64, same r: expect 2 clusters");
   { auto v = run(nw, {mk(1,5,63,100,1), mk(2,5,64,100,1)}); CHECK(v.size() == 2); }

   puts("I single hit: r = its own r strip, error = its own error (10)");
   { auto v = run(nw, {mk(0,3,20,80,1)}); CHECK(v.size() == 1 && v[0]->r == 3 && fabs(v[0]->e - 10) < 1e-4); }

   // Random events: setMergeAcrossR(true) must give the same clusters as the
   // original code (with only its use-after-free lines removed so it can run).
   for (int pass = 0; pass < 2; pass++) {
   gUsedTb = pass == 0 ? 1 : 255;
   printf("R%d used time bin %s\n", pass, pass == 0 ? "fixed at 1: must match exactly" : "from max-ADC hit: differs only where the max-ADC pick was wrong");
   puts("R random events: old mode vs original code (count, r, phi, charge, sizes)");
   srand(12345);
   int nEv = 2000, nDiff = 0, nCl = 0;
   for (int ev = 0; ev < nEv; ev++) {
      std::vector<StFstRawHit *> h1, h2;
      int nh = 1 + rand() % 40;
      std::vector<int> used;
      for (int i = 0; i < nh; i++) {
         int s = rand() % 3, r = (s == 0 ? 0 : 4) + rand() % 4, p = (s == 0) ? 40 + rand() % 12 : (s == 1 ? 58 + rand() % 6 : 64 + rand() % 6);
         int id = (s * 8 + r) * 128 + p;
         if (std::find(used.begin(), used.end(), id) != used.end()) continue;
         used.push_back(id);
         float q = 20 + rand() % 200; bool seed = rand() % 2; int tb = rand() % 3;
         h1.push_back(mk(s, r, p, q, seed, tb)); h2.push_back(mk(s, r, p, q, seed, tb));
      }
      StFstScanRadiusClusterAlgo &a = *new StFstScanRadiusClusterAlgo; a.setMergeAcrossR(true);
      StFstScanRadiusOrig        b;
      auto va = run(a, h1, false), vb = run(b, h2, false);
      bool same = va.size() == vb.size();
      for (size_t i = 0; same && i < va.size(); i++)
         same = va[i]->sensor == vb[i]->sensor && va[i]->r == vb[i]->r && fabs(va[i]->phi - vb[i]->phi) < 1e-3 &&
                fabs(va[i]->q - vb[i]->q) < 1e-2 && va[i]->n == vb[i]->n && va[i]->nr == vb[i]->nr && va[i]->np == vb[i]->np;
      if (!same) ++nDiff;
      nCl += va.size();
   }
   printf("   %d events, %d clusters, %d events differ\n", nEv, nCl, nDiff);
   if (pass == 0) CHECK(nDiff == 0);
   }

   puts(nFail ? "SOME CHECKS FAILED" : "ALL PASSED");
   return nFail != 0;
}
