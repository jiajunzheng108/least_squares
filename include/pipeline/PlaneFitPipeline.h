#ifndef PLANE_FIT_PIPELINE_H
#define PLANE_FIT_PIPELINE_H

#include "core/PlaneFit.h"

#include <vector>

// 对给定的三维点做正交距离平面拟合，并把汇总参数打印到控制台。
PlaneFitResult runPlaneFitPipeline(const std::vector<double>& x,
                                   const std::vector<double>& y,
                                   const std::vector<double>& z);

#endif
