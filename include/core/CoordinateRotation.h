#ifndef COORDINATE_ROTATION_H
#define COORDINATE_ROTATION_H

#include <vector>

// 最小旋转（Rodrigues）：把单位法向量 n 转到全局 +Y 轴 (0,1,0)。
// 绕全局原点旋转、不平移：p' = R p。
struct CoordinateRotation {
    double kx;          // 单位旋转轴 k = (n × e_y) / |n × e_y|
    double ky;
    double kz;
    double angle;       // 旋转角 θ = atan2(|n × e_y|, n·e_y)，弧度
    double r[3][3];     // 旋转矩阵 R = I + sinθ [k]× + (1 - cosθ) [k]×²
};

struct RotatedPoint {
    double x;
    double y;
    double z;
};

// 构造最小旋转矩阵，使 R n = (0, 1, 0)。
// n 内部会归一化；n ≈ +Y 时为恒等旋转；n ≈ -Y 时固定取绕 +X 轴 180°。
CoordinateRotation rotationToPositiveY(double nx, double ny, double nz);

// 对一组三维点做 p' = R p；x / y / z 长度必须一致。
std::vector<RotatedPoint> rotatePoints(const std::vector<double>& x,
                                       const std::vector<double>& y,
                                       const std::vector<double>& z,
                                       const CoordinateRotation& rotation);

// 球面上的两角表示（点均在半径 R 的球面上）：
//   pitchDeg          俯仰角 = asin(y / R)，范围 [-90, 90]
//   rotationDeg       旋转角 = atan2(-z, x)，右手绕 +Y 轴、从 +X 轴起，主值 [0, 360)
//   rotationUnwrappedDeg  按点序 ±180° 连续展开后的旋转角（首点等于主值）
struct SphericalAngles {
    double pitchDeg;
    double rotationDeg;
    double rotationUnwrappedDeg;
};

// 把旋转后的三维点（y 为球面极轴方向）转换为俯仰角与旋转角。
// radius 为球半径，必须 > 0；asin 参数会夹紧到 [-1, 1]；极点处旋转角取 0。
class SphericalAngleConverter {
public:
    explicit SphericalAngleConverter(double radius);

    SphericalAngles convert(const RotatedPoint& point) const;

    // 按输入顺序转换一批点，旋转角按 ±180° 连续展开。
    std::vector<SphericalAngles> convertSeries(
        const std::vector<RotatedPoint>& points) const;

private:
    double radius_;
};

#endif
