#ifndef COORDINATE_ROTATION_PIPELINE_H
#define COORDINATE_ROTATION_PIPELINE_H

#include "core/CoordinateRotation.h"

#include <string>
#include <vector>

struct CoordinateRotationOutcome {
    CoordinateRotation rotation;
    std::vector<RotatedPoint> points;
    double radius = 0.0;                  // 用于两角转换的球半径
    std::vector<SphericalAngles> angles;  // 与 points 一一对应
};

// 读取点 CSV（列：x,y,z）与 planefit 结果 CSV（列：nx,ny,nz,d,cx,cy,cz,sv1,sv2,sv3,sse），
// 以其中法向量 n 构造最小旋转（n -> +Y，绕原点），把旋转后坐标与球面两角写入 outputCsv
// （列：x_rot,y_rot,z_rot,pitch_deg,rotation_deg,rotation_unwrapped_deg，17 位精度），
// 并在控制台打印轴、角与范围摘要。
// radius 为球半径（> 0）；<= 0 时取各旋转后点到原点距离的算术平均。
// rotationCsv 非空时，另写单行旋转参数 CSV
// （列：kx,ky,kz,angle_rad,angle_deg,r11,r12,r13,r21,r22,r23,r31,r32,r33）。
CoordinateRotationOutcome runCoordinateRotationPipeline(
    const std::string& pointsCsv,
    const std::string& planeFitCsv,
    const std::string& outputCsv,
    const std::string& rotationCsv = "",
    double radius = 0.0);

#endif
