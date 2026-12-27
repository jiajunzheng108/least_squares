#ifndef CUBIC_BSPLINE_KNOT_SELECTION_PIPELINE_H
#define CUBIC_BSPLINE_KNOT_SELECTION_PIPELINE_H

#include "core/CubicBSplineKnotSelection.h"

#include <string>

// 读取 x,y 两列 CSV，执行三次 B 样条节点选择，打印候选表，
// 写出拟合点 CSV（Xf,Yf）和候选汇总 CSV。
CubicBSplineSelectionResult runCubicBSplineKnotSelectionPipeline(
    const std::string& inputCsv,
    const std::string& fittedCsv,
    const std::string& summaryCsv,
    const CubicBSplineSelectionConfig& config);

#endif
