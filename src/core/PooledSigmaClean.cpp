// 合并 σ 离群点判定与等权平均清洗
#include "core/PooledSigmaClean.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace {

double medianOf(std::vector<double> values) {
    if (values.empty())
        return 0.0;
    const std::size_t mid = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + mid, values.end());
    const double upper = values[mid];
    if (values.size() % 2 == 1)
        return upper;
    std::nth_element(values.begin(), values.begin() + mid - 1,
                     values.begin() + mid);
    return 0.5 * (upper + values[mid - 1]);
}

double toZ(double deviation, double sigma) {
    if (sigma > 0.0)
        return deviation / sigma;
    if (deviation == 0.0)
        return 0.0;
    return std::copysign(std::numeric_limits<double>::infinity(), deviation);
}

}  // namespace

PooledSigmaResult cleanPooledSigma(const std::vector<std::vector<double>>& x,
                                   const std::vector<std::vector<double>>& y,
                                   const PooledSigmaConfig& config) {
    if (x.size() != y.size())
        throw std::invalid_argument("x 与 y 的点数不一致");
    const std::size_t pointCount = x.size();
    if (pointCount == 0)
        throw std::invalid_argument("没有可处理的点");
    const std::size_t sampleCount = x[0].size();
    if (sampleCount < 2)
        throw std::invalid_argument("样本数至少为 2");
    for (std::size_t i = 0; i < pointCount; ++i) {
        if (x[i].size() != sampleCount || y[i].size() != sampleCount)
            throw std::invalid_argument("各点的样本数不一致");
    }
    if (!(config.k > 0.0))
        throw std::invalid_argument("k 必须大于 0");

    PooledSigmaResult result;
    result.pointCount = static_cast<int>(pointCount);
    result.sampleCount = static_cast<int>(sampleCount);
    result.meanX.resize(pointCount);
    result.meanY.resize(pointCount);
    result.cleanedX.resize(pointCount);
    result.cleanedY.resize(pointCount);
    result.retained.resize(pointCount);
    result.flaggedPerSample.assign(sampleCount, 0);

    double sseX = 0.0;
    double sseY = 0.0;
    for (std::size_t i = 0; i < pointCount; ++i) {
        double sumX = 0.0;
        double sumY = 0.0;
        for (std::size_t j = 0; j < sampleCount; ++j) {
            sumX += x[i][j];
            sumY += y[i][j];
        }
        const double meanX = sumX / static_cast<double>(sampleCount);
        const double meanY = sumY / static_cast<double>(sampleCount);
        result.meanX[i] = meanX;
        result.meanY[i] = meanY;
        for (std::size_t j = 0; j < sampleCount; ++j) {
            const double dx = x[i][j] - meanX;
            const double dy = y[i][j] - meanY;
            sseX += dx * dx;
            sseY += dy * dy;
        }
    }

    const double degreesOfFreedom =
        static_cast<double>(pointCount * (sampleCount - 1));
    result.sigmaX = std::sqrt(sseX / degreesOfFreedom);
    result.sigmaY = std::sqrt(sseY / degreesOfFreedom);
    result.thresholdX = config.k * result.sigmaX;
    result.thresholdY = config.k * result.sigmaY;

    for (std::size_t i = 0; i < pointCount; ++i) {
        int kept = 0;
        double sumX = 0.0;
        double sumY = 0.0;
        std::vector<double> allX;
        std::vector<double> allY;
        allX.reserve(sampleCount);
        allY.reserve(sampleCount);

        for (std::size_t j = 0; j < sampleCount; ++j) {
            const double dx = x[i][j] - result.meanX[i];
            const double dy = y[i][j] - result.meanY[i];
            const bool outX = std::fabs(dx) > result.thresholdX;
            const bool outY = std::fabs(dy) > result.thresholdY;
            const bool isOutlier =
                config.bothDirections ? (outX && outY) : (outX || outY);

            allX.push_back(x[i][j]);
            allY.push_back(y[i][j]);

            if (isOutlier) {
                PooledSigmaOutlier outlier;
                outlier.point = static_cast<int>(i) + 1;
                outlier.sample = static_cast<int>(j) + 1;
                outlier.dx = dx;
                outlier.dy = dy;
                outlier.zx = toZ(dx, result.sigmaX);
                outlier.zy = toZ(dy, result.sigmaY);
                result.outliers.push_back(outlier);
                ++result.flaggedPerSample[j];
            } else {
                sumX += x[i][j];
                sumY += y[i][j];
                ++kept;
            }
        }

        result.retained[i] = kept;
        if (kept > 0) {
            result.cleanedX[i] = sumX / static_cast<double>(kept);
            result.cleanedY[i] = sumY / static_cast<double>(kept);
        } else {
            // 极端情况：所有样本都被判为离群，退回逐维中位数。
            result.cleanedX[i] = medianOf(allX);
            result.cleanedY[i] = medianOf(allY);
            result.fallbackPoints.push_back(static_cast<int>(i) + 1);
        }
    }

    return result;
}
