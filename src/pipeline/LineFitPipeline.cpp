// 直线拟合的操作封装函数
#include "pipeline/LineFitPipeline.h"

#include <cstddef>
#include <iostream>
#include <vector>

LineFitSummary runLineFitPipeline(const std::vector<double>& x,
                                  const std::vector<double>& y) {
    LineFitSummary summary;
    summary.pointCount = x.size();
    summary.uniform = uniformLineFit(x, y);
    // summary.orthogonal = orthogonalLineFit(x, y);
    // summary.orthogonal = orthogonalFitResidual(x, y);

    std::cout << "points = " << summary.pointCount << "\n";
    std::cout << "[uniform]    k=" << summary.uniform.k
              << "  b=" << summary.uniform.b << "  Xb=" << summary.uniform.Xb
              << "  d=" << summary.uniform.d << "  sse=" << summary.uniform.sse
              << "\n";
    for (std::size_t i = 0; i < summary.uniform.xFit.size(); ++i) {
        std::cout << "  [" << i << "] xFit=" << summary.uniform.xFit[i]
                  << "  yFit=" << summary.uniform.yFit[i]
                  << "  residual=" << summary.uniform.residual[i] << "\n";
    }

    return summary;
}
