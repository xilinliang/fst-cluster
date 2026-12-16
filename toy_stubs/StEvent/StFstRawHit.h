#pragma once
#include "StEvent/StFstConsts.h"
struct StFstRawHit {
  int sensor=0, r=0, phi=0, seedflag=0, disk=1, wedge=1, apv=0; unsigned short truth=0; unsigned char maxTb=1;
  float q[kFstNumTimeBins]={0}, e[kFstNumTimeBins]={0};
  int getSensor() const {return sensor;} int getRStrip() const {return r;} int getPhiStrip() const {return phi;}
  int getSeedhitflag() const {return seedflag;} unsigned char getMaxTimeBin() const {return maxTb;}
  float getCharge(int tb) const {return q[tb];} float getChargeErr(int tb) const {return e[tb];}
  static unsigned char getDefaultTimeBin(){return 2;}  // STAR: StFstRawHit::mDefaultTimeBin = 2
  int getDisk() const {return disk;} int getWedge() const {return wedge;} int getApv() const {return apv;}
  unsigned short getIdTruth() const {return truth;}
  int geo=-1;  // real mGeoId when known
  int geoId() const {return geo>=0 ? geo : (sensor*8+r)*128+phi;}
};
