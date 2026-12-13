// 三次 B 样条拟合的操作封装函数
#include "pipeline/CubicBSplineFitPipeline.h"

#include "utils/XlsxReader.h"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

double roundTo6(double value) {
    if (std::isnan(value))
        return value;
    return std::round(value * 1.0e6) / 1.0e6;
}

}  // namespace

CubicBSplineFitResult runCubicBSplineFitPipeline(
    const std::string& inputPath, const std::string& inputSheet,
    const std::string& xHeader, const std::string& yHeader, double dt,
    int controlPointCount) {
    std::vector<double> x;
    std::vector<double> y;
    readPointsFromXlsx(inputPath, inputSheet, xHeader, yHeader, x, y);

    const CubicBSplineFitResult result =
        fitCubicBSpline(x, y, dt, controlPointCount);

    std::cout << "=== CubicBSpline: " << inputPath << " / "
              << inputSheet << " (" << xHeader << ", " << yHeader
              << ") ===\n";
    std::cout << "points = " << result.pointCount << "  dt = " << result.dt
              << " s  controlPoints = " << result.controlPointCount
              << "  interiorKnots = " << result.interiorKnotCount
              << "  spans = " << result.spanCount << "\n\n";

    std::cout << "[spans] local u in [-1,1], q(u)=a*u^3+b*u^2+c*u+d, "
                 "h = half span\n";
    std::cout << " span  points      n   h(ms)"
                 "          aX           bX           cX           dX"
                 "          aY           bY           cY           dY"
                 "      RMSE_X      RMSE_Y\n";
    std::cout << std::fixed << std::setprecision(6);
    for (const CubicBSplineSpanResult& span : result.spans) {
        std::cout << std::setw(5) << span.index << "  " << std::setw(5)
                  << span.startPoint << "-" << std::setw(4)
                  << span.endPoint << "  " << std::setw(5)
                  << span.pointCount << "  " << std::setw(6)
                  << std::setprecision(2) << span.halfSpan * 1000.0 << "  "
                  << std::setprecision(6) << std::setw(12)
                  << span.coeffX[0] << "  " << std::setw(12)
                  << span.coeffX[1] << "  " << std::setw(12)
                  << span.coeffX[2] << "  " << std::setw(12)
                  << span.coeffX[3] << "  " << std::setw(12)
                  << span.coeffY[0] << "  " << std::setw(12)
                  << span.coeffY[1] << "  " << std::setw(12)
                  << span.coeffY[2] << "  " << std::setw(12)
                  << span.coeffY[3] << "  " << std::setw(10)
                  << span.rmseX << "  " << std::setw(10) << span.rmseY
                  << "\n";
    }

    std::cout << "\n[control points] Greville parameter u in [0,1]\n";
    std::cout << " index           u       t(ms)            X            Y\n";
    for (const CubicBSplineControlPoint& point : result.controlPoints) {
        std::cout << std::setw(6) << point.index << "  " << std::setw(11)
                  << std::setprecision(6) << point.u << "  " << std::setw(11)
                  << std::setprecision(3) << point.t * 1000.0 << "  "
                  << std::setprecision(6) << std::setw(12) << point.x
                  << "  " << std::setw(12) << point.y << "\n";
    }

    std::cout << "\n[overall]\n";
    std::cout << std::setprecision(6);
    std::cout << "  X: SSE=" << result.sseX << "  RMSE=" << result.rmseX
              << "  max|res|=" << result.maxAbsResidualX << "\n";
    std::cout << "  Y: SSE=" << result.sseY << "  RMSE=" << result.rmseY
              << "  max|res|=" << result.maxAbsResidualY << "\n";
    std::cout << "  total: SSE=" << result.sseX + result.sseY
              << "  RMSE=" << std::sqrt(
                     (result.sseX + result.sseY) /
                     static_cast<double>(result.pointCount))
              << "\n";

    // 写入新工作表：段表 + 控制点表。
    const std::string outputSheet = "三次B样条";
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::size_t rowCount = result.spans.size() + 1;
    const std::size_t columnCount = 16;
    std::vector<std::vector<double>> columns(
        columnCount, std::vector<double>(rowCount, 0.0));

    for (std::size_t k = 0; k < result.spans.size(); ++k) {
        const CubicBSplineSpanResult& span = result.spans[k];
        const double h = span.halfSpan;

        // 局部 u 系数 -> 段内时间 t(秒) 系数：
        // u = t/h - 1，q(t)=a*t^3+b*t^2+c*t+d。
        const double aX = span.coeffX[0] / (h * h * h);
        const double bX =
            (-3.0 * span.coeffX[0] + span.coeffX[1]) / (h * h);
        const double cX =
            (3.0 * span.coeffX[0] - 2.0 * span.coeffX[1] +
             span.coeffX[2]) / h;
        const double dX = -span.coeffX[0] + span.coeffX[1] -
                          span.coeffX[2] + span.coeffX[3];

        const double aY = span.coeffY[0] / (h * h * h);
        const double bY =
            (-3.0 * span.coeffY[0] + span.coeffY[1]) / (h * h);
        const double cY =
            (3.0 * span.coeffY[0] - 2.0 * span.coeffY[1] +
             span.coeffY[2]) / h;
        const double dY = -span.coeffY[0] + span.coeffY[1] -
                          span.coeffY[2] + span.coeffY[3];

        columns[0][k] = static_cast<double>(span.index);
        columns[1][k] = static_cast<double>(span.startPoint);
        columns[2][k] = static_cast<double>(span.endPoint);
        columns[3][k] = static_cast<double>(span.pointCount);
        columns[4][k] = roundTo6(span.halfSpan * 1000.0);
        columns[5][k] = roundTo6(aX);
        columns[6][k] = roundTo6(bX);
        columns[7][k] = roundTo6(cX);
        columns[8][k] = roundTo6(dX);
        columns[9][k] = roundTo6(aY);
        columns[10][k] = roundTo6(bY);
        columns[11][k] = roundTo6(cY);
        columns[12][k] = roundTo6(dY);
        columns[13][k] = roundTo6(span.sseX);
        columns[14][k] = roundTo6(span.sseY);
        columns[15][k] = roundTo6(span.sseX + span.sseY);
    }

    // 合计行：段号 0，系数列留空，SSE 用 111 个点各算一次的结果。
    const std::size_t totalRow = result.spans.size();
    columns[0][totalRow] = 0.0;
    for (std::size_t c = 1; c <= 12; ++c)
        columns[c][totalRow] = nan;
    columns[13][totalRow] = roundTo6(result.sseX);
    columns[14][totalRow] = roundTo6(result.sseY);
    columns[15][totalRow] = roundTo6(result.sseX + result.sseY);

    const std::vector<std::string> headers = {
        "段号(0=合计)",
        "起始点",
        "结束点",
        "点数",
        "半宽h(ms)",
        "X三次项aX(t^3)",
        "X二次项bX(t^2)",
        "X一次项cX(t)",
        "X常数项dX",
        "Y三次项aY(t^3)",
        "Y二次项bY(t^2)",
        "Y一次项cY(t)",
        "Y常数项dY",
        "X残差平方和",
        "Y残差平方和",
        "残差平方和合计"};

    const int spanHeaderRow = writeColumnsToXlsx(
        inputPath, outputSheet, headers, columns, true);
    std::cout << "\n[write] " << inputPath << " / " << outputSheet
              << ": span table at rows " << spanHeaderRow << "-"
              << spanHeaderRow + static_cast<int>(rowCount) << "\n";

    // 控制点表：追加到段表下方(空一行)。
    std::vector<std::vector<double>> controlColumns(
        5, std::vector<double>(result.controlPoints.size(), 0.0));
    for (std::size_t j = 0; j < result.controlPoints.size(); ++j) {
        const CubicBSplineControlPoint& point = result.controlPoints[j];
        controlColumns[0][j] = static_cast<double>(point.index);
        controlColumns[1][j] = roundTo6(point.u);
        controlColumns[2][j] = roundTo6(point.t * 1000.0);
        controlColumns[3][j] = roundTo6(point.x);
        controlColumns[4][j] = roundTo6(point.y);
    }
    const std::vector<std::string> controlHeaders = {
        "控制点号", "参数u", "t(ms)", "X", "Y"};
    const int controlHeaderRow = writeColumnsToXlsx(
        inputPath, outputSheet, controlHeaders, controlColumns, false,
        kAppendBlockRow);
    std::cout << "[write] " << inputPath << " / " << outputSheet
              << ": control points at rows " << controlHeaderRow << "-"
              << controlHeaderRow +
                     static_cast<int>(result.controlPoints.size())
              << "\n";

    return result;
}
