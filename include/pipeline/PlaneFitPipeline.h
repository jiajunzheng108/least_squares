#ifndef PLANE_FIT_PIPELINE_H
#define PLANE_FIT_PIPELINE_H

#include "core/PlaneFit.h"

#include <string>
#include <vector>

// 对给定的三维点做正交距离平面拟合，并把汇总参数打印到控制台。
// outputCsv 非空时，另将全精度结果写成单行 CSV
// （列：nx,ny,nz,d,cx,cy,cz,sv1,sv2,sv3,sse）。
PlaneFitResult runPlaneFitPipeline(const std::vector<double>& x,
                                   const std::vector<double>& y,
                                   const std::vector<double>& z,
                                   const std::string& outputCsv = "");

#endif
