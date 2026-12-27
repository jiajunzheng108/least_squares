// 三次 B 样条节点选择：穷举初始内部节点子集 + RSS 拐点
#include "core/CubicBSplineKnotSelection.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

int countBits(std::size_t mask) {
    int count = 0;
    while (mask != 0) {
        count += static_cast<int>(mask & 1u);
        mask >>= 1u;
    }
    return count;
}

// 找到 t 所在的节点区间下标（The NURBS Book 的 FindSpan）。
int findSpan(const std::vector<double>& U, int degree, double t,
             int controlCount) {
    const int last = controlCount - 1;
    if (t <= U[static_cast<std::size_t>(degree)])
        return degree;
    if (t >= U[static_cast<std::size_t>(last + 1)])
        return last;
    int low = degree;
    int high = last + 1;
    int mid = (low + high) / 2;
    while (t < U[static_cast<std::size_t>(mid)] ||
           t >= U[static_cast<std::size_t>(mid + 1)]) {
        if (t < U[static_cast<std::size_t>(mid)])
            high = mid;
        else
            low = mid;
        const int next = (low + high) / 2;
        if (next == mid)
            break;
        mid = next;
    }
    return mid;
}

// 计算 t 处的非零基函数，写入 row（长度 controlCount）。
void basisRow(const std::vector<double>& U, int degree, double t,
              int controlCount, std::vector<double>& row) {
    row.assign(static_cast<std::size_t>(controlCount), 0.0);
    const int span = findSpan(U, degree, t, controlCount);
    std::vector<double> N(static_cast<std::size_t>(controlCount) + 1, 0.0);
    N[static_cast<std::size_t>(span)] = 1.0;

    for (int d = 1; d <= degree; ++d) {
        for (int j = span - d; j <= span; ++j) {
            double left = 0.0;
            double right = 0.0;
            const double denomL =
                U[static_cast<std::size_t>(j + d)] -
                U[static_cast<std::size_t>(j)];
            const double denomR =
                U[static_cast<std::size_t>(j + d + 1)] -
                U[static_cast<std::size_t>(j + 1)];
            if (denomL > 0.0)
                left = (t - U[static_cast<std::size_t>(j)]) / denomL *
                       N[static_cast<std::size_t>(j)];
            if (denomR > 0.0)
                right = (U[static_cast<std::size_t>(j + d + 1)] - t) / denomR *
                        N[static_cast<std::size_t>(j + 1)];
            N[static_cast<std::size_t>(j)] = left + right;
        }
    }

    for (int i = 0; i < controlCount; ++i)
        row[static_cast<std::size_t>(i)] = N[static_cast<std::size_t>(i)];
}

std::vector<double> makeKnotVector(double tMin, double tMax,
                                   const std::vector<double>& internal,
                                   int degree) {
    std::vector<double> U;
    U.reserve(internal.size() + 2 * static_cast<std::size_t>(degree + 1));
    for (int i = 0; i <= degree; ++i)
        U.push_back(tMin);
    U.insert(U.end(), internal.begin(), internal.end());
    for (int i = 0; i <= degree; ++i)
        U.push_back(tMax);
    return U;
}

std::vector<double> makeBasisMatrix(const std::vector<double>& t,
                                    const std::vector<double>& U, int degree,
                                    int controlCount) {
    const std::size_t n = t.size();
    const std::size_t m = static_cast<std::size_t>(controlCount);
    std::vector<double> B(n * m, 0.0);
    std::vector<double> row;
    for (std::size_t i = 0; i < n; ++i) {
        basisRow(U, degree, t[i], controlCount, row);
        for (std::size_t j = 0; j < m; ++j)
            B[i * m + j] = row[j];
    }
    return B;
}

// Householder QR 最小二乘：解 min ||B c - y||。
std::vector<double> solveLeastSquares(const std::vector<double>& B, int n,
                                      int m, const std::vector<double>& y) {
    std::vector<double> A = B;
    std::vector<double> b = y;
    std::vector<double> v(static_cast<std::size_t>(n), 0.0);

    for (int k = 0; k < m; ++k) {
        double norm = 0.0;
        for (int i = k; i < n; ++i) {
            const double value =
                A[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
                  static_cast<std::size_t>(k)];
            norm += value * value;
        }
        norm = std::sqrt(norm);
        if (!(norm > 1e-14))
            throw std::runtime_error("B-spline 基矩阵秩亏");

        const double diagonal =
            A[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) +
              static_cast<std::size_t>(k)];
        const double alpha = (diagonal >= 0.0) ? -norm : norm;
        const double v0 = diagonal - alpha;

        int vCount = 0;
        v[static_cast<std::size_t>(vCount++)] = v0;
        double vNorm2 = v0 * v0;
        for (int i = k + 1; i < n; ++i) {
            const double value =
                A[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
                  static_cast<std::size_t>(k)];
            v[static_cast<std::size_t>(vCount++)] = value;
            vNorm2 += value * value;
        }

        if (!(vNorm2 > 1e-28)) {
            A[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) +
              static_cast<std::size_t>(k)] = alpha;
            continue;
        }

        for (int j = k; j < m; ++j) {
            double dot = 0.0;
            for (int i = 0; i < vCount; ++i) {
                dot += v[static_cast<std::size_t>(i)] *
                       A[(static_cast<std::size_t>(k + i)) *
                             static_cast<std::size_t>(m) +
                         static_cast<std::size_t>(j)];
            }
            const double factor = 2.0 * dot / vNorm2;
            for (int i = 0; i < vCount; ++i) {
                A[(static_cast<std::size_t>(k + i)) *
                      static_cast<std::size_t>(m) +
                  static_cast<std::size_t>(j)] -=
                    factor * v[static_cast<std::size_t>(i)];
            }
        }

        double dotB = 0.0;
        for (int i = 0; i < vCount; ++i)
            dotB += v[static_cast<std::size_t>(i)] *
                    b[static_cast<std::size_t>(k + i)];
        const double factorB = 2.0 * dotB / vNorm2;
        for (int i = 0; i < vCount; ++i)
            b[static_cast<std::size_t>(k + i)] -=
                factorB * v[static_cast<std::size_t>(i)];

        for (int i = k + 1; i < n; ++i)
            A[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
              static_cast<std::size_t>(k)] = 0.0;
        A[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) +
          static_cast<std::size_t>(k)] = alpha;
    }

    std::vector<double> c(static_cast<std::size_t>(m), 0.0);
    for (int i = m - 1; i >= 0; --i) {
        double sum = b[static_cast<std::size_t>(i)];
        for (int j = i + 1; j < m; ++j)
            sum -= A[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
                     static_cast<std::size_t>(j)] *
                   c[static_cast<std::size_t>(j)];
        const double diagonal =
            A[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
              static_cast<std::size_t>(i)];
        if (std::fabs(diagonal) < 1e-14)
            throw std::runtime_error("B-spline 最小二乘求解失败");
        c[static_cast<std::size_t>(i)] = sum / diagonal;
    }
    return c;
}

struct FitOutput {
    std::vector<double> controlX;
    std::vector<double> controlY;
    std::vector<double> fitX;
    std::vector<double> fitY;
    double rssX = 0.0;
    double rssY = 0.0;
};

bool fitWithKnots(const std::vector<double>& t,
                  const std::vector<double>& x,
                  const std::vector<double>& y,
                  const std::vector<double>& internal, int degree,
                  double tMin, double tMax, FitOutput& output) {
    const std::vector<double> U =
        makeKnotVector(tMin, tMax, internal, degree);
    const int m = static_cast<int>(U.size()) - degree - 1;
    const std::vector<double> B = makeBasisMatrix(t, U, degree, m);
    const int n = static_cast<int>(t.size());

    try {
        output.controlX = solveLeastSquares(B, n, m, x);
        output.controlY = solveLeastSquares(B, n, m, y);
    } catch (const std::exception&) {
        return false;
    }

    output.fitX.assign(static_cast<std::size_t>(n), 0.0);
    output.fitY.assign(static_cast<std::size_t>(n), 0.0);
    output.rssX = 0.0;
    output.rssY = 0.0;
    for (int i = 0; i < n; ++i) {
        double fx = 0.0;
        double fy = 0.0;
        for (int j = 0; j < m; ++j) {
            const double basis =
                B[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) +
                  static_cast<std::size_t>(j)];
            fx += basis * output.controlX[static_cast<std::size_t>(j)];
            fy += basis * output.controlY[static_cast<std::size_t>(j)];
        }
        output.fitX[static_cast<std::size_t>(i)] = fx;
        output.fitY[static_cast<std::size_t>(i)] = fy;
        output.rssX += (fx - x[static_cast<std::size_t>(i)]) *
                       (fx - x[static_cast<std::size_t>(i)]);
        output.rssY += (fy - y[static_cast<std::size_t>(i)]) *
                       (fy - y[static_cast<std::size_t>(i)]);
    }
    return true;
}

// 正则化不完全 Beta 函数（Numerical Recipes 风格）。
double betaContinuedFraction(double a, double b, double x) {
    const int maxIterations = 200;
    const double epsilon = 3.0e-14;
    const double tiny = 1.0e-300;

    const double qab = a + b;
    const double qap = a + 1.0;
    const double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < tiny)
        d = tiny;
    d = 1.0 / d;
    double h = d;

    for (int m = 1; m <= maxIterations; ++m) {
        const int m2 = 2 * m;
        double aa =
            m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < tiny)
            d = tiny;
        c = 1.0 + aa / c;
        if (std::fabs(c) < tiny)
            c = tiny;
        d = 1.0 / d;
        h *= d * c;

        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < tiny)
            d = tiny;
        c = 1.0 + aa / c;
        if (std::fabs(c) < tiny)
            c = tiny;
        d = 1.0 / d;
        const double delta = d * c;
        h *= delta;
        if (std::fabs(delta - 1.0) < epsilon)
            break;
    }
    return h;
}

double regularizedIncompleteBeta(double a, double b, double x) {
    if (x <= 0.0)
        return 0.0;
    if (x >= 1.0)
        return 1.0;
    const double bt =
        std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                 a * std::log(x) + b * std::log(1.0 - x));
    if (x < (a + 1.0) / (a + b + 2.0))
        return bt * betaContinuedFraction(a, b, x) / a;
    return 1.0 - bt * betaContinuedFraction(b, a, 1.0 - x) / b;
}

double fSurvival(double f, double d1, double d2) {
    if (f <= 0.0)
        return 1.0;
    const double x = d2 / (d2 + d1 * f);
    return regularizedIncompleteBeta(d2 / 2.0, d1 / 2.0, x);
}

double logChoose(int n, int k) {
    if (k < 0 || k > n)
        return -kInf;
    return std::lgamma(static_cast<double>(n) + 1.0) -
           std::lgamma(static_cast<double>(k) + 1.0) -
           std::lgamma(static_cast<double>(n - k) + 1.0);
}

struct BestModel {
    bool valid = false;
    double rssX = kInf;
    double rssY = kInf;
    double rssTotal = kInf;
    std::vector<double> knots;
    std::vector<double> controlX;
    std::vector<double> controlY;
    std::vector<double> fitX;
    std::vector<double> fitY;
};

}  // namespace

CubicBSplineSelectionResult selectCubicBSplineKnots(
    const std::vector<double>& t, const std::vector<double>& x,
    const std::vector<double>& y,
    const CubicBSplineSelectionConfig& config) {
    if (t.size() != x.size() || t.size() != y.size())
        throw std::invalid_argument("t / x / y 长度不一致");
    const int n = static_cast<int>(t.size());
    if (n < 4)
        throw std::invalid_argument("至少需要 4 个点");
    if (config.degree < 1)
        throw std::invalid_argument("degree 必须 >= 1");
    if (config.initialStepPoints <= 0)
        throw std::invalid_argument("initialStepPoints 必须为正");

    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(t[static_cast<std::size_t>(i)]) ||
            !std::isfinite(x[static_cast<std::size_t>(i)]) ||
            !std::isfinite(y[static_cast<std::size_t>(i)]))
            throw std::invalid_argument("t / x / y 必须是有限数值");
        if (i > 0 && t[static_cast<std::size_t>(i)] <=
                         t[static_cast<std::size_t>(i - 1)])
            throw std::invalid_argument("t 必须严格递增");
    }

    const double tMin = t.front();
    const double tMax = t.back();
    std::vector<double> initial;
    for (int i = 1;; ++i) {
        const double knot =
            tMin + static_cast<double>(i * config.initialStepPoints);
        if (knot >= tMax - 1e-9)
            break;
        initial.push_back(knot);
    }
    const int initialKnotCount = static_cast<int>(initial.size());
    if (initialKnotCount > 20)
        throw std::invalid_argument("初始内部节点过多（>20），穷举不可行");

    if (config.forcedKnots > initialKnotCount)
        throw std::invalid_argument("--k 超过初始内部节点数");

    std::vector<BestModel> best(
        static_cast<std::size_t>(initialKnotCount) + 1);
    const std::size_t maskCount =
        static_cast<std::size_t>(1) << initialKnotCount;

    for (std::size_t mask = 0; mask < maskCount; ++mask) {
        std::vector<double> internal;
        internal.reserve(static_cast<std::size_t>(initialKnotCount));
        for (int j = 0; j < initialKnotCount; ++j) {
            if ((mask & (static_cast<std::size_t>(1) << j)) != 0)
                internal.push_back(initial[static_cast<std::size_t>(j)]);
        }
        const int knotCount = countBits(mask);

        FitOutput fit;
        if (!fitWithKnots(t, x, y, internal, config.degree, tMin, tMax, fit))
            continue;

        const double total = fit.rssX + fit.rssY;
        BestModel& model = best[static_cast<std::size_t>(knotCount)];
        if (!model.valid || total < model.rssTotal) {
            model.valid = true;
            model.rssX = fit.rssX;
            model.rssY = fit.rssY;
            model.rssTotal = total;
            model.knots = internal;
            model.controlX = fit.controlX;
            model.controlY = fit.controlY;
            model.fitX = fit.fitX;
            model.fitY = fit.fitY;
        }
    }

    for (int k = 0; k <= initialKnotCount; ++k) {
        if (!best[static_cast<std::size_t>(k)].valid)
            throw std::runtime_error("内部节点数 " + std::to_string(k) +
                                     " 没有可行的拟合模型");
    }

    const BestModel& full = best[static_cast<std::size_t>(initialKnotCount)];
    const int fullControlCount = initialKnotCount + config.degree + 1;
    const int residualDf = n - fullControlCount;
    if (residualDf <= 0)
        throw std::runtime_error("满模型自由度不足");

    CubicBSplineSelectionResult result;
    result.pointCount = n;
    result.degree = config.degree;
    result.initialKnotCount = initialKnotCount;
    result.tMin = tMin;
    result.tMax = tMax;
    result.candidates.resize(
        static_cast<std::size_t>(initialKnotCount) + 1);

    const double logN = std::log(static_cast<double>(n));
    for (int k = 0; k <= initialKnotCount; ++k) {
        const BestModel& model = best[static_cast<std::size_t>(k)];
        CubicBSplineCandidate& candidate =
            result.candidates[static_cast<std::size_t>(k)];
        candidate.knotCount = k;
        candidate.controlPointCount = k + config.degree + 1;
        candidate.knots = model.knots;
        candidate.rssX = model.rssX;
        candidate.rssY = model.rssY;
        candidate.rssTotal = model.rssTotal;
        candidate.valid = true;
        candidate.deltaRss = model.rssTotal - full.rssTotal;

        const int p = candidate.controlPointCount;
        if (k < initialKnotCount) {
            candidate.avgCost =
                candidate.deltaRss /
                static_cast<double>(initialKnotCount - k);
            candidate.marginalCost =
                model.rssTotal -
                best[static_cast<std::size_t>(k + 1)].rssTotal;
        } else {
            candidate.avgCost = kInf;
            candidate.marginalCost = kInf;
        }

        candidate.aic = model.rssTotal + 2.0 * static_cast<double>(p);
        candidate.bic = model.rssTotal + static_cast<double>(p) * logN;
        candidate.ebic0 =
            candidate.bic + 2.0 * logChoose(fullControlCount, p);

        const int df1 = fullControlCount - p;
        if (df1 > 0 && full.rssX > 0.0) {
            candidate.fX =
                ((model.rssX - full.rssX) / static_cast<double>(df1)) /
                (full.rssX / static_cast<double>(residualDf));
            candidate.pX = fSurvival(candidate.fX, static_cast<double>(df1),
                                     static_cast<double>(residualDf));
        } else {
            candidate.fX = 0.0;
            candidate.pX = 1.0;
        }
        if (df1 > 0 && full.rssY > 0.0) {
            candidate.fY =
                ((model.rssY - full.rssY) / static_cast<double>(df1)) /
                (full.rssY / static_cast<double>(residualDf));
            candidate.pY = fSurvival(candidate.fY, static_cast<double>(df1),
                                     static_cast<double>(residualDf));
        } else {
            candidate.fY = 0.0;
            candidate.pY = 1.0;
        }
        const double fullCombined = full.rssX + full.rssY;
        const double modelCombined = model.rssX + model.rssY;
        if (df1 > 0 && fullCombined > 0.0) {
            const int df1Combined = 2 * df1;
            const int df2Combined = 2 * residualDf;
            candidate.fCombined =
                ((modelCombined - fullCombined) /
                 static_cast<double>(df1Combined)) /
                (fullCombined / static_cast<double>(df2Combined));
            candidate.pCombined = fSurvival(
                candidate.fCombined, static_cast<double>(df1Combined),
                static_cast<double>(df2Combined));
        } else {
            candidate.fCombined = 0.0;
            candidate.pCombined = 1.0;
        }
    }

    int selected = -1;
    if (config.forcedKnots >= 0) {
        selected = config.forcedKnots;
    } else if (initialKnotCount < 2) {
        selected = 0;
    } else {
        double bestAvg = kInf;
        for (int k = 0; k <= initialKnotCount - 2; ++k) {
            const double avg =
                result.candidates[static_cast<std::size_t>(k)].avgCost;
            if (avg < bestAvg - 1e-12 ||
                (std::fabs(avg - bestAvg) <= 1e-12 && k > selected)) {
                bestAvg = avg;
                selected = k;
            }
        }
    }
    if (selected < 0 || selected > initialKnotCount)
        selected = initialKnotCount;

    result.candidates[static_cast<std::size_t>(selected)].selected = true;
    result.selectedKnotCount = selected;
    result.selectedKnots =
        best[static_cast<std::size_t>(selected)].knots;
    result.controlX = best[static_cast<std::size_t>(selected)].controlX;
    result.controlY = best[static_cast<std::size_t>(selected)].controlY;
    result.xFit = best[static_cast<std::size_t>(selected)].fitX;
    result.yFit = best[static_cast<std::size_t>(selected)].fitY;
    return result;
}
