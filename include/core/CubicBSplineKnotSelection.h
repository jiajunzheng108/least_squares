#ifndef CUBIC_BSPLINE_KNOT_SELECTION_H
#define CUBIC_BSPLINE_KNOT_SELECTION_H

#include <vector>

// 三次 B 样条节点选择参数。
struct CubicBSplineSelectionConfig {
    int degree = 3;             // 样条次数（固定为三次）
    int initialStepPoints = 10; // 初始内部节点间隔（点）
    int forcedKnots = -1;       // >=0 时强制内部节点数；-1 使用 RSS 拐点
};

// 某个内部节点数 k 下的最优候选模型。
struct CubicBSplineCandidate {
    int knotCount = 0;         // 内部节点数 k
    int controlPointCount = 0; // k + degree + 1
    std::vector<double> knots; // 内部节点（t 值）

    double rssX = 0.0;
    double rssY = 0.0;
    double rssTotal = 0.0;
    double deltaRss = 0.0;     // 相对满模型
    double avgCost = 0.0;      // 累计平均代价
    double marginalCost = 0.0; // 相对 k+1 的边际代价
    double aic = 0.0;
    double bic = 0.0;
    double ebic0 = 0.0;

    double fX = 0.0;
    double pX = 0.0;
    double fY = 0.0;
    double pY = 0.0;
    double fCombined = 0.0;
    double pCombined = 0.0;

    bool valid = false;
    bool selected = false;
};

struct CubicBSplineSelectionResult {
    int pointCount = 0;
    int degree = 3;
    int initialKnotCount = 0;
    double tMin = 0.0;
    double tMax = 0.0;

    std::vector<CubicBSplineCandidate> candidates; // k = 0..initialKnotCount

    int selectedKnotCount = -1;
    std::vector<double> selectedKnots;
    std::vector<double> controlX;
    std::vector<double> controlY;
    std::vector<double> xFit;
    std::vector<double> yFit;
};

// 对 t/x/y 做三次 B 样条拟合，穷举初始内部节点的全部子集，
// 按 RSS 拐点选择模型（或使用 forcedKnots 强制）。
CubicBSplineSelectionResult selectCubicBSplineKnots(
    const std::vector<double>& t,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const CubicBSplineSelectionConfig& config);

#endif
