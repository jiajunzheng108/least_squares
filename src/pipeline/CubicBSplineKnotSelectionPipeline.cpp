// 三次 B 样条节点选择的操作封装
#include "pipeline/CubicBSplineKnotSelectionPipeline.h"

#include "utils/CsvReader.h"
#include "utils/CsvWriter.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

std::string joinKnots(const std::vector<double>& knots) {
    std::ostringstream os;
    os << std::setprecision(6);
    for (std::size_t i = 0; i < knots.size(); ++i) {
        if (i > 0)
            os << ';';
        os << knots[i];
    }
    return os.str();
}

void writeSummaryCsv(const std::string& path,
                     const CubicBSplineSelectionResult& result) {
    std::ofstream out(path);
    if (!out)
        throw std::runtime_error("无法写入汇总 CSV: " + path);
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    out << "k,control_points,nodes,RSS_X,RSS_Y,RSS_total,delta_RSS,"
           "avg_cost,marginal_cost,AIC,BIC,EBIC0,F_X,p_X,F_Y,p_Y,"
           "F_combined,p_combined,selected\n";

    for (const CubicBSplineCandidate& candidate : result.candidates) {
        out << candidate.knotCount << ',' << candidate.controlPointCount << ','
            << joinKnots(candidate.knots) << ',' << candidate.rssX << ','
            << candidate.rssY << ',' << candidate.rssTotal << ','
            << candidate.deltaRss << ',';
        if (std::isfinite(candidate.avgCost))
            out << candidate.avgCost;
        out << ',';
        if (std::isfinite(candidate.marginalCost))
            out << candidate.marginalCost;
        out << ',' << candidate.aic << ',' << candidate.bic << ','
            << candidate.ebic0 << ',' << candidate.fX << ',' << candidate.pX
            << ',' << candidate.fY << ',' << candidate.pY << ','
            << candidate.fCombined << ',' << candidate.pCombined << ','
            << (candidate.selected ? 1 : 0) << '\n';
    }

    if (!out)
        throw std::runtime_error("写入汇总 CSV 时发生错误: " + path);
}

}  // namespace

CubicBSplineSelectionResult runCubicBSplineKnotSelectionPipeline(
    const std::string& inputCsv, const std::string& fittedCsv,
    const std::string& summaryCsv,
    const CubicBSplineSelectionConfig& config) {
    std::vector<std::vector<double>> columns;
    readCsvColumns(inputCsv, {"x", "y"}, columns);

    const std::size_t pointCount = columns[0].size();
    std::vector<double> t(pointCount);
    for (std::size_t i = 0; i < pointCount; ++i)
        t[i] = static_cast<double>(i);

    const CubicBSplineSelectionResult result =
        selectCubicBSplineKnots(t, columns[0], columns[1], config);

    std::cout << "=== CubicBSplineKnotSelection: " << inputCsv << " ===\n";
    std::cout << "points = " << result.pointCount
              << "  degree = " << result.degree << "  t = [" << result.tMin
              << ", " << result.tMax << "]  initialKnots = "
              << result.initialKnotCount << "\n\n";

    std::cout << "  k  ctrl  nodes"
                 "                              RSS_X      RSS_Y"
                 "     total     delta       avg      marg"
                 "       AIC       BIC     EBIC0    F_comb    p_comb  sel\n";
    std::cout << std::fixed << std::setprecision(6);
    for (const CubicBSplineCandidate& candidate : result.candidates) {
        std::cout << std::setw(3) << candidate.knotCount << "  "
                  << std::setw(4) << candidate.controlPointCount << "  "
                  << std::left << std::setw(34)
                  << joinKnots(candidate.knots) << std::right << "  "
                  << std::setw(10) << candidate.rssX << "  " << std::setw(10)
                  << candidate.rssY << "  " << std::setw(10)
                  << candidate.rssTotal << "  " << std::setw(9)
                  << candidate.deltaRss << "  ";
        if (std::isfinite(candidate.avgCost))
            std::cout << std::setw(9) << candidate.avgCost;
        else
            std::cout << std::setw(9) << "-";
        std::cout << "  ";
        if (std::isfinite(candidate.marginalCost))
            std::cout << std::setw(9) << candidate.marginalCost;
        else
            std::cout << std::setw(9) << "-";
        std::cout << "  " << std::setw(10) << candidate.aic << "  "
                  << std::setw(10) << candidate.bic << "  " << std::setw(10)
                  << candidate.ebic0 << "  " << std::setw(9)
                  << candidate.fCombined << "  " << std::setw(9)
                  << candidate.pCombined << "  "
                  << (candidate.selected ? " *" : "  ") << "\n";
    }
    std::cout << std::defaultfloat;

    const CubicBSplineCandidate& selected =
        result.candidates[static_cast<std::size_t>(result.selectedKnotCount)];
    std::cout << "\n[selected] k = " << result.selectedKnotCount
              << "  controlPoints = " << selected.controlPointCount
              << "  nodes = " << joinKnots(result.selectedKnots) << "\n";
    std::cout << std::setprecision(6);
    std::cout << "  RSS_X = " << selected.rssX
              << "  RSS_Y = " << selected.rssY
              << "  total = " << selected.rssTotal << "\n";
    std::cout << "  AIC = " << selected.aic << "  BIC = " << selected.bic
              << "  EBIC0 = " << selected.ebic0 << "\n";
    std::cout << "  F_X = " << selected.fX << "  p_X = " << selected.pX
              << "  F_Y = " << selected.fY << "  p_Y = " << selected.pY
              << "  F_comb = " << selected.fCombined
              << "  p_comb = " << selected.pCombined << "\n";

    std::cout << "  controlX =";
    for (double value : result.controlX)
        std::cout << " " << value;
    std::cout << "\n  controlY =";
    for (double value : result.controlY)
        std::cout << " " << value;
    std::cout << "\n";

    writeCsvColumns(fittedCsv, {"Xf", "Yf"}, {result.xFit, result.yFit});
    std::cout << "[write] " << fittedCsv << ": " << result.pointCount
              << " rows\n";

    writeSummaryCsv(summaryCsv, result);
    std::cout << "[write] " << summaryCsv << ": "
              << result.candidates.size() << " rows\n";

    return result;
}
