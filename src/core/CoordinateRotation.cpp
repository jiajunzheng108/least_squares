// 最小旋转：把平面法向量对齐全局 +Y 轴
#include "core/CoordinateRotation.h"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace {

constexpr double kPi = 3.14159265358979323846;

void checkUnitLength(const char* name, double value) {
    if (!(std::fabs(value - 1.0) <= 1e-9) || !std::isfinite(value)) {
        throw std::runtime_error(std::string("旋转矩阵自检失败: ") + name);
    }
}

}  // namespace

CoordinateRotation rotationToPositiveY(double nx, double ny, double nz) {
    const double norm = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (!(norm > 0.0) || !std::isfinite(norm))
        throw std::runtime_error("法向量长度无效，无法构造旋转");
    nx /= norm;
    ny /= norm;
    nz /= norm;

    // n × e_y = (-nz, 0, nx)
    const double cx = -nz;
    const double cy = 0.0;
    const double cz = nx;
    const double sinTheta = std::sqrt(cx * cx + cy * cy + cz * cz);
    const double cosTheta = ny;

    CoordinateRotation rotation{};

    if (sinTheta < 1e-12) {
        // n 与 ±Y 平行：旋转轴不唯一，固定取 +X 轴
        rotation.kx = 1.0;
        rotation.ky = 0.0;
        rotation.kz = 0.0;
        if (cosTheta < 0.0) {
            rotation.angle = kPi;
            rotation.r[0][0] = 1.0;
            rotation.r[0][1] = 0.0;
            rotation.r[0][2] = 0.0;
            rotation.r[1][0] = 0.0;
            rotation.r[1][1] = -1.0;
            rotation.r[1][2] = 0.0;
            rotation.r[2][0] = 0.0;
            rotation.r[2][1] = 0.0;
            rotation.r[2][2] = -1.0;
        } else {
            rotation.angle = 0.0;
            rotation.r[0][0] = 1.0;
            rotation.r[0][1] = 0.0;
            rotation.r[0][2] = 0.0;
            rotation.r[1][0] = 0.0;
            rotation.r[1][1] = 1.0;
            rotation.r[1][2] = 0.0;
            rotation.r[2][0] = 0.0;
            rotation.r[2][1] = 0.0;
            rotation.r[2][2] = 1.0;
        }
        return rotation;
    }

    rotation.kx = cx / sinTheta;
    rotation.ky = cy / sinTheta;
    rotation.kz = cz / sinTheta;
    rotation.angle = std::atan2(sinTheta, cosTheta);

    // R = I + s [k]× + t [k]×²，其中 s = sinθ、t = 1 - cosθ
    const double s = sinTheta;
    const double t = 1.0 - cosTheta;
    const double kx = rotation.kx;
    const double ky = rotation.ky;
    const double kz = rotation.kz;

    rotation.r[0][0] = 1.0 - t * (ky * ky + kz * kz);
    rotation.r[1][1] = 1.0 - t * (kx * kx + kz * kz);
    rotation.r[2][2] = 1.0 - t * (kx * kx + ky * ky);
    rotation.r[0][1] = -s * kz + t * kx * ky;
    rotation.r[0][2] = s * ky + t * kx * kz;
    rotation.r[1][0] = s * kz + t * kx * ky;
    rotation.r[1][2] = -s * kx + t * ky * kz;
    rotation.r[2][0] = -s * ky + t * kx * kz;
    rotation.r[2][1] = s * kx + t * ky * kz;

    // 自检：R 必须把 n 送到 +Y，且 R 为正交矩阵（det = +1）
    const double r00 = rotation.r[0][0];
    const double r01 = rotation.r[0][1];
    const double r02 = rotation.r[0][2];
    const double r10 = rotation.r[1][0];
    const double r11 = rotation.r[1][1];
    const double r12 = rotation.r[1][2];
    const double r20 = rotation.r[2][0];
    const double r21 = rotation.r[2][1];
    const double r22 = rotation.r[2][2];
    const double imageX = r00 * nx + r01 * ny + r02 * nz;
    const double imageY = r10 * nx + r11 * ny + r12 * nz;
    const double imageZ = r20 * nx + r21 * ny + r22 * nz;
    if (std::fabs(imageX) > 1e-9 || std::fabs(imageY - 1.0) > 1e-9 ||
        std::fabs(imageZ) > 1e-9) {
        throw std::runtime_error("旋转矩阵自检失败: R·n 未对齐 +Y");
    }
    const double det = r00 * (r11 * r22 - r12 * r21) -
                       r01 * (r10 * r22 - r12 * r20) +
                       r02 * (r10 * r21 - r11 * r20);
    checkUnitLength("det", det);
    return rotation;
}

std::vector<RotatedPoint> rotatePoints(const std::vector<double>& x,
                                       const std::vector<double>& y,
                                       const std::vector<double>& z,
                                       const CoordinateRotation& rotation) {
    if (x.size() != y.size() || x.size() != z.size())
        throw std::runtime_error("x / y / z 点数不一致");

    const auto& r = rotation.r;
    std::vector<RotatedPoint> points;
    points.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        points.push_back({r[0][0] * x[i] + r[0][1] * y[i] + r[0][2] * z[i],
                          r[1][0] * x[i] + r[1][1] * y[i] + r[1][2] * z[i],
                          r[2][0] * x[i] + r[2][1] * y[i] + r[2][2] * z[i]});
    }
    return points;
}

SphericalAngleConverter::SphericalAngleConverter(double radius) : radius_(radius) {
    if (!(radius_ > 0.0) || !std::isfinite(radius_))
        throw std::runtime_error("球半径必须为正的有限数值");
}

SphericalAngles SphericalAngleConverter::convert(const RotatedPoint& point) const {
    constexpr double kRadToDeg = 180.0 / kPi;
    constexpr double kTwoPi = 2.0 * kPi;

    // 俯仰角：asin(y / R)，夹紧避免舍入导致 |y/R| 略大于 1
    double ratio = point.y / radius_;
    if (!std::isfinite(ratio))
        throw std::runtime_error("俯仰角计算失败：y/R 非有限值");
    if (ratio > 1.0)
        ratio = 1.0;
    else if (ratio < -1.0)
        ratio = -1.0;
    const double pitchDeg = std::asin(ratio) * kRadToDeg;

    // 旋转角：atan2(-z, x) 的右手绕 +Y 角，主值 [0, 360)
    double rotationDeg = 0.0;
    if (std::fabs(point.x) > 1e-15 || std::fabs(point.z) > 1e-15) {
        double radians = std::atan2(-point.z, point.x);
        if (radians < 0.0)
            radians += kTwoPi;
        rotationDeg = radians * kRadToDeg;
        if (rotationDeg >= 360.0)
            rotationDeg -= 360.0;
    }

    return {pitchDeg, rotationDeg, rotationDeg};
}

std::vector<SphericalAngles> SphericalAngleConverter::convertSeries(
    const std::vector<RotatedPoint>& points) const {
    std::vector<SphericalAngles> angles;
    angles.reserve(points.size());
    for (const auto& point : points)
        angles.push_back(convert(point));

    // 连续展开：相邻主值差规约到 (-180, 180]，累加到前一点展开值
    for (std::size_t i = 1; i < angles.size(); ++i) {
        double delta = angles[i].rotationDeg - angles[i - 1].rotationDeg;
        while (delta > 180.0)
            delta -= 360.0;
        while (delta <= -180.0)
            delta += 360.0;
        angles[i].rotationUnwrappedDeg =
            angles[i - 1].rotationUnwrappedDeg + delta;
    }
    return angles;
}
