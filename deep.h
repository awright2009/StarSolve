#pragma once
#include "sky.h"
namespace sky {
struct DeepResult {
    Catalog stars;
    Solution solution;
    size_t patterns=0;
};
DeepResult solveDeep(const std::string& file,const Observations& obs,int width,int height,bool mirror);
}
