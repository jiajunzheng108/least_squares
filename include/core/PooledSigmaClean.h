#ifndef POOLED_SIGMA_CLEAN_H
#define POOLED_SIGMA_CLEAN_H

#include <vector>

// 合并 σ 离群点判定与清洗的参数。
struct PooledSigmaConfig {
    double k = 3.0;             // 阈值倍数
    bool bothDirections = true; // true: X、Y 同时超限；false: 任一方向超限
};

// 一个被判为离群的观测。
struct PooledSigmaOutlier {
    int point;   // 点号(1-based)
    int sample;  // 样本号(1-based)
    double dx;   // 观测 X - 该点均值 X
    double dy;   // 观测 Y - 该点均值 Y
    double zx;   // dx / sigma_x
    double zy;   // dy / sigma_y
};

struct PooledSigmaResult {
    int pointCount = 0;
    int sampleCount = 0;
    double sigmaX = 0.0;      // 合并 σ
    double sigmaY = 0.0;
    double thresholdX = 0.0;  // k * sigmaX
    double thresholdY = 0.0;

    std::vector<double> meanX;     // 全部样本的逐点均值
    std::vector<double> meanY;
    std::vector<double> cleanedX;  // 剔除离群后剩余样本的等权平均
    std::vector<double> cleanedY;
    std::vector<int> retained;     // 每点保留的样本数

    std::vector<PooledSigmaOutlier> outliers;
    std::vector<int> flaggedPerSample; // 每个样本被标的次数
    std::vector<int> fallbackPoints;   // 所有样本都被剔除、退回中位数的点(1-based)
};

// 对 x[point][sample] / y[point][sample] 做合并 σ 离群判定与清洗。
// 要求：点数和样本数非空、各点样本数一致、sampleCount >= 2、k > 0。
PooledSigmaResult cleanPooledSigma(const std::vector<std::vector<double>>& x,
                                   const std::vector<std::vector<double>>& y,
                                   const PooledSigmaConfig& config);

#endif
