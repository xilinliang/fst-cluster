#pragma once
#include <vector>
#include "StFstUtil/StFstCluster.h"
struct StFstClusterCollection { std::vector<StFstCluster*> v; std::vector<StFstCluster*>& getClusterVec(){return v;} };
