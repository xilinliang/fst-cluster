#include "StEvent.h"
#include "StEvent/StEnumerations.h"
#include "StMessMgr.h"
#include "StFstScanRadiusClusterAlgo.h"
#include "StFstUtil/StFstCollection.h"
#include "StFstUtil/StFstRawHitCollection.h"
#include "StEvent/StFstRawHit.h"
#include "StFstUtil/StFstClusterCollection.h"
#include "StFstUtil/StFstCluster.h"
#include "StEvent/StFstConsts.h"

#include <math.h>
#include <iostream>
#include <iterator>
#include <vector>
#include <algorithm>


Int_t StFstScanRadiusClusterAlgo::doClustering(const StFstCollection &fstCollection, StFstRawHitCollection &rawHitsOriginal, StFstClusterCollection &clusters )
{
  StFstCluster *newCluster = 0;
  StFstRawHit *rawHitMaxAdcTemp = 0;
  Int_t clusterType = kFstScanRadiusClusterAlgo;
  Int_t maxTb = -1, usedTb = -1;
  Int_t disk = 0, wedge = 0, sensor = -1, apv = -1;
  Float_t meanRStrip = -1., maxRStrip = -1, meanPhiStrip = -1;
  Float_t totCharge = 0., totChargeErr = 0.;
  Int_t clusterSize = 0, clusterSizeR = 0, clusterSizePhi = 0;
  unsigned short idTruth = 0;

  //get number of time bin used in this event
  Int_t nTimeBins = fstCollection.getNumTimeBins();

  //sort raw hits in increasing order by geometry ID
  rawHitsOriginal.sortByGeoId();

  //group raw hit pointers by (sensor, phistrip). The raw hits are only read,
  //never copied or deleted here (the collection owns them).
  std::vector<StFstRawHit *>  rawHitsVec[kFstNumSensorsPerWedge][kFstNumPhiSegPerSensor];
  std::vector<StFstCluster *> clustersVec[kFstNumSensorsPerWedge][kFstNumPhiSegPerSensor];
  std::vector<StFstRawHit *>  rawHitsToMerge;

  for (int sensorIdx = 0; sensorIdx < kFstNumSensorsPerWedge; sensorIdx++) {
    for (int phiIdx = 0; phiIdx < kFstNumPhiSegPerSensor; phiIdx++) {
      rawHitsVec[sensorIdx][phiIdx].reserve(kFstNumRStripsPerSensor);
      clustersVec[sensorIdx][phiIdx].reserve(kFstNumRStripsPerSensor);
    }
  }

  rawHitsToMerge.reserve(kFstNumRStripsPerSensor);

  for (std::vector< StFstRawHit * >::iterator rawHitPtr = rawHitsOriginal.getRawHitVec().begin(); rawHitPtr != rawHitsOriginal.getRawHitVec().end(); ++rawHitPtr) {
    int sensorIndex = (int)(*rawHitPtr)->getSensor();
    int phiIndex = (int)(*rawHitPtr)->getPhiStrip();
    if (sensorIndex < 0 || sensorIndex >= kFstNumSensorsPerWedge || phiIndex < 0 || phiIndex >= kFstNumPhiSegPerSensor) {
      LOG_WARN << "StFstScanRadiusClusterAlgo: raw hit out of range, sensor " << sensorIndex << " phistrip " << phiIndex << endm;
      continue;
    }
    rawHitsVec[sensorIndex][phiIndex].push_back( *rawHitPtr );
  }

  //do clustering
  int clusterLabel = 0;

  for (int sensorIdx = 0; sensorIdx < kFstNumSensorsPerWedge; sensorIdx++)
  {
    //step 1: do clustering for each phi
    //  mMergeAcrossR = true : all raw hits of this phistrip form one proto-cluster (original)
    //  mMergeAcrossR = false: each raw hit (one r strip) is its own proto-cluster
    for (int phiIdx = 0; phiIdx < kFstNumPhiSegPerSensor; phiIdx++)
    {
      std::vector<StFstRawHit *> &hitsInPhi = rawHitsVec[sensorIdx][phiIdx];
      size_t nextHit = 0;

      while ( nextHit < hitsInPhi.size() )
      {
        rawHitsToMerge.clear();
        if (mMergeAcrossR) {
          rawHitsToMerge.assign(hitsInPhi.begin() + nextHit, hitsInPhi.end());
          nextHit = hitsInPhi.size();
        }
        else {
          rawHitsToMerge.push_back(hitsInPhi[nextHit]);
          ++nextHit;
        }

        int nToMerge = rawHitsToMerge.size();

        //raw hit with the largest charge at its own max time bin
        rawHitMaxAdcTemp = rawHitsToMerge[0];
        for (int i = 1; i < nToMerge; i++) {
          StFstRawHit *h = rawHitsToMerge[i];
          if ( h->getCharge(h->getMaxTimeBin()) > rawHitMaxAdcTemp->getCharge(rawHitMaxAdcTemp->getMaxTimeBin()) )
            rawHitMaxAdcTemp = h;
        }

        //used time bin index (raw hits with maximum ADC holds the time-bin priority)
        maxTb   = rawHitMaxAdcTemp->getMaxTimeBin();
        idTruth = rawHitMaxAdcTemp->getIdTruth();

        if (maxTb < 0 || maxTb >= nTimeBins)         maxTb  = rawHitMaxAdcTemp->getDefaultTimeBin();

        if (mTimeBin < nTimeBins)                    usedTb = mTimeBin;
        else                                         usedTb = maxTb;

        disk            = rawHitMaxAdcTemp->getDisk();
        wedge           = rawHitMaxAdcTemp->getWedge();
        sensor          = rawHitMaxAdcTemp->getSensor(); // = sensorIdx
        apv             = rawHitMaxAdcTemp->getApv();
        meanPhiStrip    = (float)rawHitMaxAdcTemp->getPhiStrip(); // = phiIdx
        clusterSize     = nToMerge;
        clusterSizeR    = nToMerge;
        clusterSizePhi  = 1;

        float tempSumCharge = 0, tempSumChargeErrSquare = 0.;
        //count number to seed hit
        int nToSeedhit = 0;
        maxRStrip = 0;

        for (int i = 0; i < nToMerge; i++) {
          StFstRawHit *h = rawHitsToMerge[i];
          float err = h->getChargeErr(usedTb);
          tempSumCharge          += h->getCharge(usedTb);
          tempSumChargeErrSquare += err * err;
          if ( (float)h->getRStrip() > maxRStrip ) maxRStrip = (float)h->getRStrip();
          if ( h->getSeedhitflag() == 1 ) ++nToSeedhit;
        }

        meanRStrip   = maxRStrip;   // single hit: its own r strip
        totCharge    = tempSumCharge;
        totChargeErr = sqrt(tempSumChargeErrSquare / nToMerge);   // unchanged (RMS); = err for one hit

        if(nToSeedhit>0) {
          newCluster = new StFstCluster((int)wedge * 10000 + clusterLabel, disk, wedge, sensor, apv, meanRStrip, meanPhiStrip, totCharge, totChargeErr, clusterType);
          newCluster->setNRawHits(clusterSize);
          newCluster->setNRawHitsR(clusterSizeR);
          newCluster->setNRawHitsPhi(clusterSizePhi);
          newCluster->setMaxTimeBin(maxTb);
          newCluster->setIdTruth(idTruth);

          clustersVec[sensorIdx][phiIdx].push_back(newCluster);
          clusterLabel++;
        }
      }//end current phi raw hits loop
      rawHitsToMerge.clear();
    }//end current sensor raw hits loop

    //step 2: do clustering for neighboring phistrips
    //  mMergeAcrossR = true : merge if |dr| < 3.5 r strips (original)
    //  mMergeAcrossR = false: merge only clusters in the same r strip
    const float maxRStripDistance = mMergeAcrossR ? 3.5 : 0.5;

    for (int phiIdx1 = 0; phiIdx1 < kFstNumPhiSegPerSensor - 1; phiIdx1++) {
      int phiIdx2 = phiIdx1 + 1;
      std::vector<StFstCluster *> &vec1 = clustersVec[sensorIdx][phiIdx1];
      std::vector<StFstCluster *> &vec2 = clustersVec[sensorIdx][phiIdx2];

      size_t i1 = 0;
      while (i1 < vec1.size()) {
        StFstCluster *c1 = vec1[i1];
        StFstCluster *c2 = 0;

        for (size_t i2 = 0; i2 < vec2.size(); i2++) {
          float rstripDistance = c1->getMeanRStrip() - vec2[i2]->getMeanRStrip();
          if (fabs(rstripDistance) < maxRStripDistance) { c2 = vec2[i2]; break; }
        }

        if (!c2) { ++i1; continue; }

        // merge c1 into c2 (c2 keeps going to the next phistrip)
        maxTb   = c1->getMaxTimeBin();
        idTruth = c1->getIdTruth();
        apv     = c1->getApv();
        if(c1->getTotCharge() < c2->getTotCharge()) {
          maxTb   = c2->getMaxTimeBin();
          idTruth = c2->getIdTruth();
          apv     = c2->getApv();
        }

        totCharge      = c1->getTotCharge() + c2->getTotCharge();
        totChargeErr   = sqrt((c1->getTotChargeErr() * c1->getTotChargeErr() * c1->getNRawHits() + c2->getTotChargeErr() * c2->getTotChargeErr() * c2->getNRawHits()) / (c1->getNRawHits() + c2->getNRawHits()));
        clusterSize    = c1->getNRawHits() + c2->getNRawHits();
        int maxClusterR1 = c1->getMeanRStrip();
        int minClusterR1 = c1->getMeanRStrip() - c1->getNRawHitsR() + 1;
        int maxClusterR2 = c2->getMeanRStrip();
        int minClusterR2 = c2->getMeanRStrip() - c2->getNRawHitsR() + 1;
        int maxClusterR = maxClusterR1 > maxClusterR2 ? maxClusterR1 : maxClusterR2;
        int minClusterR = minClusterR1 < minClusterR2 ? minClusterR1 : minClusterR2;
        clusterSizeR   = maxClusterR - minClusterR + 1;
        clusterSizePhi = c1->getNRawHitsPhi() + c2->getNRawHitsPhi();
        meanRStrip     = c1->getMeanRStrip();
        if (c2->getMeanRStrip() > c1->getMeanRStrip())
          meanRStrip  = c2->getMeanRStrip();
        meanPhiStrip = c1->getMeanPhiStrip() * c1->getTotCharge() / totCharge + c2->getMeanPhiStrip() * c2->getTotCharge() / totCharge;

        c2->setMeanRStrip(meanRStrip);
        c2->setMeanPhiStrip(meanPhiStrip);
        c2->setTotCharge(totCharge);
        c2->setTotChargeErr(totChargeErr);
        c2->setNRawHits(clusterSize);
        c2->setNRawHitsR(clusterSizeR);
        c2->setNRawHitsPhi(clusterSizePhi);
        c2->setIdTruth(idTruth);
        c2->setApv(apv);

        delete c1;
        vec1.erase(vec1.begin() + i1);   // do not advance i1: the next cluster moved into slot i1
      }//end clusters vector 1 loop
    }//end current sensor cluster loop
  }//end all sensor clustering loop

  //fill output container
  std::vector<StFstCluster *>::iterator clusterIt;

  for (int sensorIdx = 0; sensorIdx < kFstNumSensorsPerWedge; sensorIdx++) {
    for (int phiIdx = 0; phiIdx < kFstNumPhiSegPerSensor; phiIdx++) {
      if (clustersVec[sensorIdx][phiIdx].size() <= 0) continue;

      for (clusterIt = clustersVec[sensorIdx][phiIdx].begin(); clusterIt != clustersVec[sensorIdx][phiIdx].end(); ++clusterIt)
        clusters.getClusterVec().push_back(*clusterIt);

      rawHitsVec[sensorIdx][phiIdx].clear();
      clustersVec[sensorIdx][phiIdx].clear();
    }
  }

  return kStOk;
}

ClassImp(StFstScanRadiusClusterAlgo)
