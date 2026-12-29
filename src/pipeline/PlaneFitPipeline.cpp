// 平面拟合操作封装函数
#include "pipeline/PlaneFitPipeline.h"

#include "utils/CsvWriter.h"

#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

PlaneFitResult runPlaneFitPipeline(const std::vector<double>& x,
                                   const std::vector<double>& y,
                                   const std::vector<double>& z,
                                   const std::string& outputCsv) {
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

    if (!outputCsv.empty()) {
        const std::vector<std::string> headers = {
            "nx", "ny", "nz", "d", "cx", "cy", "cz", "sv1", "sv2", "sv3", "sse"};
        const std::vector<double> values = {
            r.nx, r.ny, r.nz, r.d, r.cx, r.cy, r.cz, r.sv1, r.sv2, r.sv3, r.sse};
        std::vector<std::vector<double>> columns;
        columns.reserve(values.size());
        for (double value : values)
            columns.push_back({value});
        writeCsvColumns(outputCsv, headers, columns);
    }

    return r;
}
