#ifndef CUBIC_BSPLINE_FIT_PIPELINE_H
#define CUBIC_BSPLINE_FIT_PIPELINE_H

#include "core/CubicBSplineFit.h"

#include <string>

// 从 inputPath 的 inputSheet 中按表头名读取 x/y 两列，做三次 B 样条拟合
// (均匀 clamped 节点)，把段表、控制点和整体精度打印到控制台，
// 并写入新工作表“三次B样条”(段表 + 控制点表)。
// controlPointCount 为整条曲线的控制点数，默认 14。
CubicBSplineFitResult runCubicBSplineFitPipeline(
    const std::string& inputPath,
    const std::string& inputSheet,
    const std::string& xHeader,
    const std::string& yHeader,
    double dt,
    int controlPointCount = 14);

#endif
