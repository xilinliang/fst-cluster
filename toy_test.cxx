// Standalone logic test with stub STAR classes (no STAR needed). From this folder:
//   cp StFstStripGroupClusterAlgo.h toy_stubs/StFstClusterMaker/
//   g++ -std=c++11 -Itoy_stubs toy_test.cxx StFstStripGroupClusterAlgo.cxx toy_stubs/StFstIClusterAlgo.cxx -o toy_test && ./toy_test
#include "StFstClusterMaker/StFstStripGroupClusterAlgo.h"
#include "StFstUtil/StFstCollection.h"
#include <cstdio>
#include <cmath>
#include <cassert>
StFstIClusterAlgo::~StFstIClusterAlgo() {}

std::vector<StFstRawHit*> pool;
StFstRawHit* mk(int s,int r,int p,float q,bool seed,int maxTb=1,float noise=10,unsigned short truth=0){
  auto*h=new StFstRawHit; h->sensor=s;h->r=r;h->phi=p;h->seedflag=seed;h->maxTb=maxTb;h->truth=truth;
  for(int t=0;t<3;t++){h->q[t]= (t==maxTb)?q:0.5f*q; h->e[t]=noise;} pool.push_back(h); return h;}

std::vector<StFstCluster*> run(StFstStripGroupClusterAlgo& a, std::vector<StFstRawHit*> hits, bool split=true){
  StFstCollection c; c.raw[0].v=hits; a.setSplitFlag(split); a.setUsedTimeBin(255); a.doClustering(c);
  for(auto*cl:c.clu[0].v) printf("   cl s=%d r=%.0f phi=%.3f q=%.1f e=%.2f n=%d tb=%d truth=%d\n",cl->sensor,cl->r,cl->phi,cl->q,cl->e,cl->n,cl->tb,cl->truth);
  return c.clu[0].v;}

int main(){
  {puts("1 slide example: expect 3 clusters (r0 41, r1 44, r3 45)"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,0,41,100,1),mk(0,3,41,30,0),mk(0,1,44,100,1),mk(0,3,45,100,1)}); assert(v.size()==3);}
  {puts("2 two-strip shared: expect phi 10.333, e=sqrt(200)=14.14"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,0,10,60,1),mk(0,0,11,30,0)}); assert(v.size()==1&&fabs(v[0]->phi-10.3333)<1e-3);}
  {puts("3 two particles with valley: expect split at 22"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,2,20,100,1,1,10,1),mk(0,2,21,40,0,1,10,1),mk(0,2,22,10,0),mk(0,2,23,50,0,1,10,2),mk(0,2,24,120,1,1,10,2)});
   assert(v.size()==2 && fabs(v[0]->q+v[1]->q-320)<1e-3 && v[0]->truth==1 && v[1]->truth==2);}
  {puts("3b same with split flag off: expect 1 cluster"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,2,20,100,1),mk(0,2,21,40,0),mk(0,2,22,10,0),mk(0,2,23,50,0),mk(0,2,24,120,1)},false); assert(v.size()==1);}
  {puts("4 shallow valley: expect 1 cluster"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,0,5,80,1),mk(0,0,6,70,1),mk(0,0,7,90,1)}); assert(v.size()==1);}
  {puts("5 out-of-time seed (maxTb 0), window [1,2]: expect 0"); StFstStripGroupClusterAlgo a; a.setTimeWindow(1,2);
   auto v=run(a,{mk(0,0,5,140,1,0)}); assert(v.size()==0);}
  {puts("6 neighbour cut 3: S/N 2 strip breaks the strip group -> 2 clusters"); StFstStripGroupClusterAlgo a; a.setNeighborSnrCut(3);
   auto v=run(a,{mk(0,0,5,100,1),mk(0,0,6,20,0),mk(0,0,7,100,1)}); assert(v.size()==2);}
  {puts("6b no neighbour cut: same strips -> split since valley 20 < 60"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,0,5,100,1),mk(0,0,6,20,0),mk(0,0,7,100,1)}); assert(v.size()==2);}
  {puts("7 outer sensors 1 and 2 at phi 63/64: expect 2 clusters"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(1,5,63,100,1),mk(2,5,64,100,1)}); assert(v.size()==2);}
  {puts("8 strip group with no seed: expect 0"); StFstStripGroupClusterAlgo a;
   auto v=run(a,{mk(0,0,5,30,0),mk(0,0,6,30,0)}); assert(v.size()==0);}
  {puts("9 max-tb-diff 0: neighbour with maxTb 0 dropped"); StFstStripGroupClusterAlgo a; a.setMaxTimeBinDiff(0);
   auto v=run(a,{mk(0,0,5,100,1,1),mk(0,0,6,50,0,0)}); assert(v.size()==1&&v[0]->n==1);}
  puts("ALL PASSED");
}
