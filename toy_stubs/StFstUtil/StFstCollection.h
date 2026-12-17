#pragma once
#include "StFstUtil/StFstRawHitCollection.h"
#include "StFstUtil/StFstClusterCollection.h"
struct StFstCollection { StFstRawHitCollection raw[36]; StFstClusterCollection clu[36]; int ntb=3;
 unsigned char getNumTimeBins() const {return ntb;}
 StFstRawHitCollection* getRawHitCollection(int w){return &raw[w];} const StFstRawHitCollection* getRawHitCollection(int w) const {return &raw[w];} StFstClusterCollection* getClusterCollection(int w){return &clu[w];} };
