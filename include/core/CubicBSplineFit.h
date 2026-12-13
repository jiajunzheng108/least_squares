#ifndef CUBIC_BSPLINE_FIT_H
#define CUBIC_BSPLINE_FIT_H

#include <vector>

// 单个控制点的结果。
// 参数 u 为归一化时间 [0,1] 上的 Greville 参数；t 为对应物理时间(秒)。
struct CubicBSplineControlPoint {
    int index;  // 控制点号(1-based)
    double u;   // Greville 参数(归一化 [0,1])
    double t;   // 物理时间(秒)
    double x;   // X 坐标
    double y;   // Y 坐标
};

// 单个多项式段(span)的结果。
// 段内局部坐标 u 归一化到 [-1,1]，坐标为 q(u)=a*u^3+b*u^2+c*u+d。
struct CubicBSplineSpanResult {
    int index;        // 段号(1-based)
    int startPoint;   // 起始点号(1-based)
    int endPoint;     // 结束点号(1-based)
    int pointCount;   // 段内点数
    double startU;    // 起始归一化参数
    double endU;      // 结束归一化参数
    double halfSpan;  // 半宽(秒)
    double coeffX[4]; // X 的 [a, b, c, d]
    double coeffY[4]; // Y 的 [a, b, c, d]
    double sseX;      // 段内 X 残差平方和
    double sseY;      // 段内 Y 残差平方和
    double rmseX;     // sqrt(sseX / pointCount)
    double rmseY;     // sqrt(sseY / pointCount)
};

// 三次 B 样条(均匀 clamped 节点)拟合的完整结果。
// 曲线 S(u)=sum P_j*N_{j,3}(u)，控制点数 M，内部节点数 M-4，段数 M-3。
struct CubicBSplineFitResult {
    int pointCount;        // 原始点数
    double dt;             // 时间步长(秒)
    int controlPointCount; // 控制点数
    int interiorKnotCount; // 内部节点数
    int spanCount;         // 多项式段数

    std::vector<double> knots; // 完整 clamped 节点向量(归一化，长度 M+4)
    std::vector<CubicBSplineControlPoint> controlPoints;
    std::vector<CubicBSplineSpanResult> spans;

    std::vector<double> xFit;       // 各点 X 拟合值
    std::vector<double> yFit;       // 各点 Y 拟合值
    std::vector<double> xResidual;  // X 残差 = 观测 - 拟合
    std::vector<double> yResidual;  // Y 残差
    std::vector<int> pointSpan;     // 各点所属段号(1-based)

    double sseX;  // X 残差平方和
    double sseY;  // Y 残差平方和
    double rmseX; // sqrt(sseX / pointCount)
    double rmseY; // sqrt(sseY / pointCount)
    double maxAbsResidualX; // X 最大绝对残差
    double maxAbsResidualY; // Y 最大绝对残差
};

// 三次 B 样条最小二乘拟合(均匀 clamped 节点，简单节点处 C2 连续)。
// controlPointCount 为整条曲线的控制点数 M，默认 14；
// 要求 4 <= M <= 点数-1。所有观测点等权，无额外约束。
CubicBSplineFitResult fitCubicBSpline(
    const std::vector<double>& x,
    const std::vector<double>& y,
    double dt,
    int controlPointCount = 14);

#endif
