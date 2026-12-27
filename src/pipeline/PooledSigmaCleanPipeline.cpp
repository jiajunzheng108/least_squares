// 合并 σ 离群点清洗的操作封装
#include "pipeline/PooledSigmaCleanPipeline.h"

#include "utils/CsvReader.h"
#include "utils/CsvWriter.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

PooledSigmaResult runPooledSigmaCleanPipeline(
    const std::string& inputCsv, const std::string& outputCsv,
    const PooledSigmaConfig& config) {
    std::vector<std::vector<double>> columns;
    readCsvColumns(inputCsv, {"point", "sample", "x", "y"}, columns);

    const std::size_t rowCount = columns[0].size();
    if (rowCount == 0)
        throw std::runtime_error("输入 CSV 没有数据行");

    int maxPoint = 0;
    int maxSample = 0;
    for (std::size_t row = 0; row < rowCount; ++row) {
        const double point = columns[0][row];
        const double sample = columns[1][row];
        if (!std::isfinite(point) || std::floor(point) != point || point < 1.0)
            throw std::runtime_error("point 必须是 >=1 的整数");
        if (!std::isfinite(sample) || std::floor(sample) != sample ||
            sample < 1.0)
            throw std::runtime_error("sample 必须是 >=1 的整数");
        if (!std::isfinite(columns[2][row]) ||
            !std::isfinite(columns[3][row]))
            throw std::runtime_error("x / y 必须是有限数值");
        maxPoint = std::max(maxPoint, static_cast<int>(point));
        maxSample = std::max(maxSample, static_cast<int>(sample));
    }
    if (maxSample < 2)
        throw std::runtime_error("样本数至少为 2");

    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::vector<double>> x(
        static_cast<std::size_t>(maxPoint),
        std::vector<double>(static_cast<std::size_t>(maxSample), nan));
    std::vector<std::vector<double>> y(
        static_cast<std::size_t>(maxPoint),
        std::vector<double>(static_cast<std::size_t>(maxSample), nan));
    std::vector<std::vector<char>> seen(
        static_cast<std::size_t>(maxPoint),
        std::vector<char>(static_cast<std::size_t>(maxSample), 0));

    for (std::size_t row = 0; row < rowCount; ++row) {
        const int point = static_cast<int>(columns[0][row]) - 1;
        const int sample = static_cast<int>(columns[1][row]) - 1;
        if (seen[static_cast<std::size_t>(point)]
                [static_cast<std::size_t>(sample)])
            throw std::runtime_error(
                "输入 CSV 中存在重复的 (point, sample) 组合");
        seen[static_cast<std::size_t>(point)]
            [static_cast<std::size_t>(sample)] = 1;
        x[static_cast<std::size_t>(point)][static_cast<std::size_t>(sample)] =
            columns[2][row];
        y[static_cast<std::size_t>(point)][static_cast<std::size_t>(sample)] =
            columns[3][row];
    }

    for (int p = 0; p < maxPoint; ++p) {
        for (int s = 0; s < maxSample; ++s) {
            if (!seen[static_cast<std::size_t>(p)]
                     [static_cast<std::size_t>(s)])
                throw std::runtime_error(
                    "输入 CSV 缺少 point " + std::to_string(p + 1) +
                    " / sample " + std::to_string(s + 1) + " 的观测");
        }
    }

    const PooledSigmaResult result = cleanPooledSigma(x, y, config);

    std::cout << "=== PooledSigmaClean: " << inputCsv << " ===\n";
    std::cout << "points = " << result.pointCount
              << "  samples = " << result.sampleCount << "  k = " << config.k
              << "  rule = "
              << (config.bothDirections ? "both directions"
                                        : "any direction")
              << "\n";
    std::cout << "sigma_X = " << result.sigmaX
              << "  threshold_X = " << result.thresholdX << "\n";
    std::cout << "sigma_Y = " << result.sigmaY
              << "  threshold_Y = " << result.thresholdY << "\n";
    std::cout << "outliers = " << result.outliers.size() << "\n";

    if (!result.outliers.empty()) {
        std::cout << "  point  sample         dx         dy         zx"
                     "         zy\n";
        std::cout << std::fixed << std::setprecision(6);
        for (const PooledSigmaOutlier& outlier : result.outliers) {
            std::cout << "  " << std::setw(5) << outlier.point << "  "
                      << std::setw(6) << outlier.sample << "  "
                      << std::setw(10) << outlier.dx << "  "
                      << std::setw(10) << outlier.dy << "  "
                      << std::setw(10) << outlier.zx << "  "
                      << std::setw(10) << outlier.zy << "\n";
        }
        std::cout.unsetf(std::ios::floatfield);
        std::cout << std::defaultfloat;
    }

    std::cout << "\n[flagged per sample]\n";
    for (std::size_t s = 0; s < result.flaggedPerSample.size(); ++s) {
        std::cout << "  sample " << (s + 1) << ": "
                  << result.flaggedPerSample[s] << "\n";
    }

    std::map<int, int> retainedCounts;
    std::vector<int> flaggedPerPoint(static_cast<std::size_t>(maxPoint), 0);
    for (const PooledSigmaOutlier& outlier : result.outliers)
        ++flaggedPerPoint[static_cast<std::size_t>(outlier.point - 1)];
    for (int count : result.retained)
        ++retainedCounts[count];

    std::cout << "\n[retained per point]\n";
    for (const auto& entry : retainedCounts)
        std::cout << "  retained=" << entry.first << ": " << entry.second
                  << " points\n";

    int affectedPoints = 0;
    for (int count : flaggedPerPoint)
        if (count > 0)
            ++affectedPoints;
    std::cout << "affected points = " << affectedPoints << "\n";
    if (!result.fallbackPoints.empty()) {
        std::cout << "[warn] all samples flagged at points:";
        for (int point : result.fallbackPoints)
            std::cout << " " << point;
        std::cout << "（已退回中位数）\n";
    }

    std::vector<std::vector<double>> output(5);
    for (int i = 0; i < maxPoint; ++i) {
        output[0].push_back(static_cast<double>(i + 1));
        output[1].push_back(result.cleanedX[static_cast<std::size_t>(i)]);
        output[2].push_back(result.cleanedY[static_cast<std::size_t>(i)]);
        output[3].push_back(
            static_cast<double>(flaggedPerPoint[static_cast<std::size_t>(i)]));
        output[4].push_back(
            static_cast<double>(result.retained[static_cast<std::size_t>(i)]));
    }
    writeCsvColumns(outputCsv, {"point", "x0", "y0", "flagged", "retained"},
                    output);
    std::cout << "[write] " << outputCsv << ": " << maxPoint << " rows\n";

    return result;
}
