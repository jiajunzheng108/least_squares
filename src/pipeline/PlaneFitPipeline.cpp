// 平面拟合操作封装函数
#include "pipeline/PlaneFitPipeline.h"

#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>

PlaneFitResult runPlaneFitPipeline(const std::vector<double>& x,
                                   const std::vector<double>& y,
                                   const std::vector<double>& z) {
    const std::size_t n = x.size();
    if (y.size() != n || z.size() != n)
        throw std::runtime_error("x / y / z 点数不一致");

    const PlaneFitResult r = fitPlaneOrthogonal(x, y, z);

    std::cout << "points = " << n << "\n";
    std::cout << "centroid = (" << r.cx << ", " << r.cy << ", " << r.cz
              << ")\n";
    std::cout << "normal = (" << r.nx << ", " << r.ny << ", " << r.nz << ")\n";
    std::cout << "d = " << r.d << "\n";
    std::cout << "singular values = (" << r.sv1 << ", " << r.sv2 << ", "
              << r.sv3 << ")\n";
    std::cout << "sse = " << r.sse << "\n";

    return r;
}
