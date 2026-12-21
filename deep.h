/**
 * @file deep.h
 * @brief Narrow-field search interface and result ownership.
 *
 * DeepResult keeps the local catalog with the solution so callers can resolve each
 * match without retaining the complete deep index.
 */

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
