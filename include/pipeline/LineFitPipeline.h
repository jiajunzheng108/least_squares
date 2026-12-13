#ifndef LINE_FIT_PIPELINE_H
#define LINE_FIT_PIPELINE_H

#include "core/LineFit.h"

#include <cstddef>
#include <vector>

struct LineFitSummary {
    std::size_t pointCount;
    LineFitResult uniform;
    LineFitResult orthogonal;
};

// 对给定的 x / y 点集做直线拟合，并把结果打印到控制台。
LineFitSummary runLineFitPipeline(const std::vector<double>& x,
                                  const std::vector<double>& y);

#endif
