#pragma once
#include <vector>
#include <algorithm>
#include "StEvent/StFstRawHit.h"
struct StFstRawHitCollection { std::vector<StFstRawHit*> v; std::vector<StFstRawHit*>& getRawHitVec(){return v;}
 void sortByGeoId(){ std::sort(v.begin(),v.end(),[](StFstRawHit*a,StFstRawHit*b){return a->geoId()<b->geoId();}); } };
