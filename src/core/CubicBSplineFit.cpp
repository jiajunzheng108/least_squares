// 三次 B 样条最小二乘拟合(均匀 clamped 节点，简单节点处 C2 连续)
#include "core/CubicBSplineFit.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

constexpr int kDegree = 3;

// clamped 均匀节点向量：两端各重复 p+1 次，内部节点等距。
// 长度 = M + p + 1。
std::vector<double> buildClampedUniformKnots(int controlPointCount) {
    const int interiorCount = controlPointCount - (kDegree + 1);
    std::vector<double> knots;
    knots.reserve(static_cast<std::size_t>(controlPointCount + kDegree + 1));
    for (int i = 0; i <= kDegree; ++i)
        knots.push_back(0.0);
    for (int j = 1; j <= interiorCount; ++j)
        knots.push_back(static_cast<double>(j) /
                        static_cast<double>(interiorCount + 1));
    for (int i = 0; i <= kDegree; ++i)
        knots.push_back(1.0);
    return knots;
}

// 找到 u 所在的节点区间 [T[span], T[span+1])；u=1 归最后一个区间。
int findSpan(double u, int controlPointCount,
             const std::vector<double>& knots) {
    const int last = controlPointCount - 1;
    if (u >= knots[static_cast<std::size_t>(last + 1)])
        return last;

    int low = kDegree;
    int high = last + 1;
    int mid = (low + high) / 2;
    while (u < knots[static_cast<std::size_t>(mid)] ||
           u >= knots[static_cast<std::size_t>(mid + 1)]) {
        if (u < knots[static_cast<std::size_t>(mid)])
            high = mid;
        else
            low = mid;
        mid = (low + high) / 2;
    }
    return mid;
}

// 计算 span 上的 p+1 个非零基函数 values[0..p]，
// 对应全局下标 span-p .. span。分母为 0 时按 0 处理。
void basisFunctions(int span, double u, const std::vector<double>& knots,
                    std::vector<double>& values) {
    values.assign(static_cast<std::size_t>(kDegree + 1), 0.0);
    std::vector<double> left(static_cast<std::size_t>(kDegree + 1), 0.0);
    std::vector<double> right(static_cast<std::size_t>(kDegree + 1), 0.0);
    values[0] = 1.0;

    for (int j = 1; j <= kDegree; ++j) {
        left[static_cast<std::size_t>(j)] =
            u - knots[static_cast<std::size_t>(span + 1 - j)];
        right[static_cast<std::size_t>(j)] =
            knots[static_cast<std::size_t>(span + j)] - u;

        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            const double denom =
                right[static_cast<std::size_t>(r + 1)] +
                left[static_cast<std::size_t>(j - r)];
            const double temp =
                denom == 0.0
                    ? 0.0
                    : values[static_cast<std::size_t>(r)] / denom;
            values[static_cast<std::size_t>(r)] =
                saved + right[static_cast<std::size_t>(r + 1)] * temp;
            saved = left[static_cast<std::size_t>(j - r)] * temp;
        }
        values[static_cast<std::size_t>(j)] = saved;
    }
}

// 计算 S(u)=sum P_j*N_{j,2}(u)。
double evaluateSpline(double u, const std::vector<double>& knots,
                      const std::vector<double>& coefficients,
                      int controlPointCount, std::vector<double>& basis) {
    const int span = findSpan(u, controlPointCount, knots);
    basisFunctions(span, u, knots, basis);

    double value = 0.0;
    for (int r = 0; r <= kDegree; ++r) {
        const int index = span - kDegree + r;
        value += basis[static_cast<std::size_t>(r)] *
                 coefficients[static_cast<std::size_t>(index)];
    }
    return value;
}

// 原地求解 A*x=b。A 为 row-major n*n，b 为 n 维；部分主元高斯消元。
void solveLinearSystem(std::vector<double>& A, std::vector<double>& b, int n) {
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        double best = std::fabs(A[static_cast<std::size_t>(col) * n + col]);
        for (int row = col + 1; row < n; ++row) {
            const double v =
                std::fabs(A[static_cast<std::size_t>(row) * n + col]);
            if (v > best) {
                best = v;
                pivot = row;
            }
        }
        if (best < 1e-12)
            throw std::runtime_error(
                "cubic B-spline fit: singular normal equations");

        if (pivot != col) {
            for (int c = col; c < n; ++c)
                std::swap(A[static_cast<std::size_t>(col) * n + c],
                          A[static_cast<std::size_t>(pivot) * n + c]);
            std::swap(b[static_cast<std::size_t>(col)],
                      b[static_cast<std::size_t>(pivot)]);
        }

        const double piv = A[static_cast<std::size_t>(col) * n + col];
        for (int row = col + 1; row < n; ++row) {
            const double factor =
                A[static_cast<std::size_t>(row) * n + col] / piv;
            if (factor == 0.0)
                continue;
            A[static_cast<std::size_t>(row) * n + col] = 0.0;
            for (int c = col + 1; c < n; ++c)
                A[static_cast<std::size_t>(row) * n + c] -=
                    factor * A[static_cast<std::size_t>(col) * n + c];
            b[static_cast<std::size_t>(row)] -=
                factor * b[static_cast<std::size_t>(col)];
        }
    }

    for (int row = n - 1; row >= 0; --row) {
        double sum = b[static_cast<std::size_t>(row)];
        for (int c = row + 1; c < n; ++c)
            sum -= A[static_cast<std::size_t>(row) * n + c] *
                   b[static_cast<std::size_t>(c)];
        b[static_cast<std::size_t>(row)] =
            sum / A[static_cast<std::size_t>(row) * n + row];
    }
}

}  // namespace

CubicBSplineFitResult fitCubicBSpline(
    const std::vector<double>& x, const std::vector<double>& y, double dt,
    int controlPointCount) {
    if (x.size() != y.size())
        throw std::invalid_argument("x and y must have the same size");
    const int pointCount = static_cast<int>(x.size());
    if (pointCount < 3)
        throw std::invalid_argument("at least three points are required");
    if (dt <= 0.0)
        throw std::invalid_argument("dt must be positive");
    if (controlPointCount < kDegree + 1)
        throw std::invalid_argument(
            "controlPointCount must be at least 4");
    if (controlPointCount > pointCount - 1)
        throw std::invalid_argument(
            "controlPointCount must not exceed point count - 1");

    const int controlCount = controlPointCount;
    const int spanCount = controlCount - kDegree;            // M - 3
    const int interiorCount = controlCount - (kDegree + 1);  // M - 4
    const std::vector<double> knots =
        buildClampedUniformKnots(controlCount);

    // 设计矩阵 A：每行只有 4 个非零基函数。
    std::vector<double> A(
        static_cast<std::size_t>(pointCount) * controlCount, 0.0);
    std::vector<double> basis;
    for (int i = 0; i < pointCount; ++i) {
        const double u =
            static_cast<double>(i) / static_cast<double>(pointCount - 1);
        const int span = findSpan(u, controlCount, knots);
        basisFunctions(span, u, knots, basis);
        for (int r = 0; r <= kDegree; ++r) {
            const int index = span - kDegree + r;
            A[static_cast<std::size_t>(i) * controlCount + index] =
                basis[static_cast<std::size_t>(r)];
        }
    }

    // 法方程 H = A^T A，g = A^T y。
    std::vector<double> H(
        static_cast<std::size_t>(controlCount) * controlCount, 0.0);
    std::vector<double> gx(static_cast<std::size_t>(controlCount), 0.0);
    std::vector<double> gy(static_cast<std::size_t>(controlCount), 0.0);
    for (int i = 0; i < pointCount; ++i) {
        const std::size_t base =
            static_cast<std::size_t>(i) * controlCount;
        for (int p = 0; p < controlCount; ++p) {
            const double aip = A[base + static_cast<std::size_t>(p)];
            if (aip == 0.0)
                continue;
            gx[static_cast<std::size_t>(p)] +=
                aip * x[static_cast<std::size_t>(i)];
            gy[static_cast<std::size_t>(p)] +=
                aip * y[static_cast<std::size_t>(i)];
            for (int q = 0; q < controlCount; ++q)
                H[static_cast<std::size_t>(p) * controlCount + q] +=
                    aip * A[base + static_cast<std::size_t>(q)];
        }
    }

    // X、Y 共用同一个法方程矩阵，分别求解。
    std::vector<double> matrix = H;
    std::vector<double> px = gx;
    solveLinearSystem(matrix, px, controlCount);
    matrix = H;
    std::vector<double> py = gy;
    solveLinearSystem(matrix, py, controlCount);

    CubicBSplineFitResult result;
    result.pointCount = pointCount;
    result.dt = dt;
    result.controlPointCount = controlCount;
    result.interiorKnotCount = interiorCount;
    result.spanCount = spanCount;
    result.knots = knots;
    result.controlPoints.resize(static_cast<std::size_t>(controlCount));
    result.spans.resize(static_cast<std::size_t>(spanCount));
    result.xFit.assign(static_cast<std::size_t>(pointCount), 0.0);
    result.yFit.assign(static_cast<std::size_t>(pointCount), 0.0);
    result.xResidual.assign(static_cast<std::size_t>(pointCount), 0.0);
    result.yResidual.assign(static_cast<std::size_t>(pointCount), 0.0);
    result.pointSpan.assign(static_cast<std::size_t>(pointCount), 0);

    // 拟合值、残差、总 SSE。
    result.sseX = 0.0;
    result.sseY = 0.0;
    result.maxAbsResidualX = 0.0;
    result.maxAbsResidualY = 0.0;
    for (int i = 0; i < pointCount; ++i) {
        double fx = 0.0;
        double fy = 0.0;
        for (int j = 0; j < controlCount; ++j) {
            const double a = A[static_cast<std::size_t>(i) * controlCount + j];
            if (a == 0.0)
                continue;
            fx += a * px[static_cast<std::size_t>(j)];
            fy += a * py[static_cast<std::size_t>(j)];
        }
        result.xFit[static_cast<std::size_t>(i)] = fx;
        result.yFit[static_cast<std::size_t>(i)] = fy;

        const double rx = x[static_cast<std::size_t>(i)] - fx;
        const double ry = y[static_cast<std::size_t>(i)] - fy;
        result.xResidual[static_cast<std::size_t>(i)] = rx;
        result.yResidual[static_cast<std::size_t>(i)] = ry;
        result.sseX += rx * rx;
        result.sseY += ry * ry;
        result.maxAbsResidualX =
            std::max(result.maxAbsResidualX, std::fabs(rx));
        result.maxAbsResidualY =
            std::max(result.maxAbsResidualY, std::fabs(ry));

        // 点归属：落在 [T[j+2], T[j+3]) 的点归 span j；恰在内部节点上的
        // 点归右侧 span；最后一个点归最后一段。
        int span = 0;
        while (span + 1 < spanCount &&
               static_cast<double>(i) /
                       static_cast<double>(pointCount - 1) >=
                   knots[static_cast<std::size_t>(span + kDegree + 1)]) {
            ++span;
        }
        result.pointSpan[static_cast<std::size_t>(i)] = span + 1;
    }

    result.rmseX =
        std::sqrt(result.sseX / static_cast<double>(pointCount));
    result.rmseY =
        std::sqrt(result.sseY / static_cast<double>(pointCount));

    // 每段：局部三次系数、点范围、段内 SSE。
    std::vector<double> scratch;
    for (int j = 0; j < spanCount; ++j) {
        CubicBSplineSpanResult& span =
            result.spans[static_cast<std::size_t>(j)];
        span.index = j + 1;
        span.startU = knots[static_cast<std::size_t>(j + kDegree)];
        span.endU = knots[static_cast<std::size_t>(j + kDegree + 1)];
        span.halfSpan =
            (span.endU - span.startU) *
            static_cast<double>(pointCount - 1) * dt / 2.0;
        span.startPoint = 0;
        span.endPoint = 0;
        span.pointCount = 0;
        span.sseX = 0.0;
        span.sseY = 0.0;

        // 三次多项式在 span 上由 4 点唯一确定；
        // 取局部坐标 xi=-1,-1/3,1/3,1，解 4x4 Vandermonde 反解系数。
        static const double kXi[4] = {-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0};
        std::vector<double> V(16, 0.0);
        std::vector<double> bx(4, 0.0);
        std::vector<double> by(4, 0.0);
        for (int r = 0; r < 4; ++r) {
            const double u =
                span.startU +
                0.5 * (kXi[r] + 1.0) * (span.endU - span.startU);
            bx[static_cast<std::size_t>(r)] =
                evaluateSpline(u, knots, px, controlCount, scratch);
            by[static_cast<std::size_t>(r)] =
                evaluateSpline(u, knots, py, controlCount, scratch);
            V[static_cast<std::size_t>(r) * 4 + 0] =
                kXi[r] * kXi[r] * kXi[r];
            V[static_cast<std::size_t>(r) * 4 + 1] = kXi[r] * kXi[r];
            V[static_cast<std::size_t>(r) * 4 + 2] = kXi[r];
            V[static_cast<std::size_t>(r) * 4 + 3] = 1.0;
        }

        std::vector<double> Vx = V;
        std::vector<double> Vy = V;
        solveLinearSystem(Vx, bx, 4);
        solveLinearSystem(Vy, by, 4);
        for (int r = 0; r < 4; ++r) {
            span.coeffX[static_cast<std::size_t>(r)] =
                bx[static_cast<std::size_t>(r)];
            span.coeffY[static_cast<std::size_t>(r)] =
                by[static_cast<std::size_t>(r)];
        }
    }

    for (int i = 0; i < pointCount; ++i) {
        const int owner = result.pointSpan[static_cast<std::size_t>(i)] - 1;
        CubicBSplineSpanResult& span =
            result.spans[static_cast<std::size_t>(owner)];
        if (span.pointCount == 0)
            span.startPoint = i + 1;
        span.endPoint = i + 1;
        ++span.pointCount;
        const double rx = result.xResidual[static_cast<std::size_t>(i)];
        const double ry = result.yResidual[static_cast<std::size_t>(i)];
        span.sseX += rx * rx;
        span.sseY += ry * ry;
    }

    for (int j = 0; j < spanCount; ++j) {
        CubicBSplineSpanResult& span =
            result.spans[static_cast<std::size_t>(j)];
        if (span.pointCount <= 0)
            throw std::runtime_error(
                "cubic B-spline fit: some span contains no data points");
        span.rmseX =
            std::sqrt(span.sseX / static_cast<double>(span.pointCount));
        span.rmseY =
            std::sqrt(span.sseY / static_cast<double>(span.pointCount));
    }

    // 控制点：Greville 参数 (T[j+1]+T[j+2]+T[j+3])/3。
    const double totalTime =
        static_cast<double>(pointCount - 1) * dt;
    for (int j = 0; j < controlCount; ++j) {
        CubicBSplineControlPoint& point =
            result.controlPoints[static_cast<std::size_t>(j)];
        point.index = j + 1;
        point.u = (knots[static_cast<std::size_t>(j + 1)] +
                   knots[static_cast<std::size_t>(j + 2)] +
                   knots[static_cast<std::size_t>(j + 3)]) /
                  3.0;
        point.t = point.u * totalTime;
        point.x = px[static_cast<std::size_t>(j)];
        point.y = py[static_cast<std::size_t>(j)];
    }

    return result;
}
