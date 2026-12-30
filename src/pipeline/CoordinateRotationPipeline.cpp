// 坐标旋转流水线封装：最小旋转把平面法向量对齐 +Y，输出旋转后点坐标
#include "pipeline/CoordinateRotationPipeline.h"

#include "utils/CsvReader.h"
#include "utils/CsvWriter.h"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;

double minOf(const std::vector<RotatedPoint>& points, int axis) {
    double value = points.front().x;
    if (axis == 0) {
        for (const auto& p : points)
            if (p.x < value)
                value = p.x;
    } else if (axis == 1) {
        value = points.front().y;
        for (const auto& p : points)
            if (p.y < value)
                value = p.y;
    } else {
        value = points.front().z;
        for (const auto& p : points)
            if (p.z < value)
                value = p.z;
    }
    return value;
}

double maxOf(const std::vector<RotatedPoint>& points, int axis) {
    double value = points.front().x;
    if (axis == 0) {
        for (const auto& p : points)
            if (p.x > value)
                value = p.x;
    } else if (axis == 1) {
        value = points.front().y;
        for (const auto& p : points)
            if (p.y > value)
                value = p.y;
    } else {
        value = points.front().z;
        for (const auto& p : points)
            if (p.z > value)
                value = p.z;
    }
    return value;
}

}  // namespace

CoordinateRotationOutcome runCoordinateRotationPipeline(
    const std::string& pointsCsv,
    const std::string& planeFitCsv,
    const std::string& outputCsv,
    const std::string& rotationCsv,
    double radius) {
    // 点数据：列 x,y,z
    std::vector<std::vector<double>> pointColumns;
    readCsvColumns(pointsCsv, {"x", "y", "z"}, pointColumns);
    const std::size_t n = pointColumns[0].size();
    if (pointColumns[1].size() != n || pointColumns[2].size() != n)
        throw std::runtime_error("点 CSV 各列长度不一致");

    // planefit 结果：单行，列 nx,ny,nz,d,...
    std::vector<std::vector<double>> fitColumns;
    readCsvColumns(planeFitCsv,
                   {"nx", "ny", "nz", "d", "cx", "cy", "cz", "sv1", "sv2",
                    "sv3", "sse"},
                   fitColumns);
    if (fitColumns[0].size() != 1)
        throw std::runtime_error("planefit 结果 CSV 应为单行");
    const double nx = fitColumns[0][0];
    const double ny = fitColumns[1][0];
    const double nz = fitColumns[2][0];

    const CoordinateRotation rotation = rotationToPositiveY(nx, ny, nz);
    const std::vector<RotatedPoint> rotated =
        rotatePoints(pointColumns[0], pointColumns[1], pointColumns[2],
                     rotation);

    // 球半径：未指定（<= 0）时取旋转后点到原点距离的算术平均
    if (!(radius > 0.0) || !std::isfinite(radius)) {
        double sum = 0.0;
        for (const auto& p : rotated)
            sum += std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
        radius = sum / static_cast<double>(rotated.size());
        if (!(radius > 0.0) || !std::isfinite(radius))
            throw std::runtime_error("无法从点坐标得到有效球半径");
    }
    const SphericalAngleConverter converter(radius);
    const std::vector<SphericalAngles> angles = converter.convertSeries(rotated);

    std::cout << std::setprecision(12);
    std::cout << "points = " << n << "\n";
    std::cout << "normal = (" << nx << ", " << ny << ", " << nz << ")\n";
    std::cout << "axis k = (" << rotation.kx << ", " << rotation.ky << ", "
              << rotation.kz << ")\n";
    std::cout << "angle = " << rotation.angle << " rad ("
              << rotation.angle * kRadToDeg << " deg)\n";
    for (int row = 0; row < 3; ++row) {
        std::cout << "R[" << row << "] = (" << rotation.r[row][0] << ", "
                  << rotation.r[row][1] << ", " << rotation.r[row][2] << ")\n";
    }
    std::cout << "x' range = [" << minOf(rotated, 0) << ", "
              << maxOf(rotated, 0) << "]\n";
    std::cout << "y' range = [" << minOf(rotated, 1) << ", "
              << maxOf(rotated, 1) << "]\n";
    std::cout << "z' range = [" << minOf(rotated, 2) << ", "
              << maxOf(rotated, 2) << "]\n";
    std::cout << "radius = " << radius << "\n";
    double minPitch = angles.front().pitchDeg;
    double maxPitch = angles.front().pitchDeg;
    double minRotation = angles.front().rotationDeg;
    double maxRotation = angles.front().rotationDeg;
    double minUnwrapped = angles.front().rotationUnwrappedDeg;
    double maxUnwrapped = angles.front().rotationUnwrappedDeg;
    for (const auto& a : angles) {
        if (a.pitchDeg < minPitch) minPitch = a.pitchDeg;
        if (a.pitchDeg > maxPitch) maxPitch = a.pitchDeg;
        if (a.rotationDeg < minRotation) minRotation = a.rotationDeg;
        if (a.rotationDeg > maxRotation) maxRotation = a.rotationDeg;
        if (a.rotationUnwrappedDeg < minUnwrapped) minUnwrapped = a.rotationUnwrappedDeg;
        if (a.rotationUnwrappedDeg > maxUnwrapped) maxUnwrapped = a.rotationUnwrappedDeg;
    }
    std::cout << "pitch range = [" << minPitch << ", " << maxPitch << "] deg\n";
    std::cout << "rotation range = [" << minRotation << ", " << maxRotation
              << "] deg\n";
    std::cout << "rotation unwrapped range = [" << minUnwrapped << ", "
              << maxUnwrapped << "] deg\n";

    // 输出旋转后坐标与球面两角（17 位精度）
    std::vector<double> outX;
    std::vector<double> outY;
    std::vector<double> outZ;
    std::vector<double> outPitch;
    std::vector<double> outRotation;
    std::vector<double> outUnwrapped;
    outX.reserve(n);
    outY.reserve(n);
    outZ.reserve(n);
    outPitch.reserve(n);
    outRotation.reserve(n);
    outUnwrapped.reserve(n);
    for (std::size_t i = 0; i < rotated.size(); ++i) {
        outX.push_back(rotated[i].x);
        outY.push_back(rotated[i].y);
        outZ.push_back(rotated[i].z);
        outPitch.push_back(angles[i].pitchDeg);
        outRotation.push_back(angles[i].rotationDeg);
        outUnwrapped.push_back(angles[i].rotationUnwrappedDeg);
    }
    writeCsvColumns(outputCsv,
                    {"x_rot", "y_rot", "z_rot", "pitch_deg", "rotation_deg",
                     "rotation_unwrapped_deg"},
                    {outX, outY, outZ, outPitch, outRotation, outUnwrapped});

    if (!rotationCsv.empty()) {
        const std::vector<std::string> headers = {
            "kx",          "ky",          "kz",          "angle_rad",
            "angle_deg",   "r11",         "r12",         "r13",
            "r21",         "r22",         "r23",         "r31",
            "r32",         "r33"};
        std::vector<std::vector<double>> columns;
        columns.reserve(headers.size());
        const double values[] = {
            rotation.kx,          rotation.ky,          rotation.kz,
            rotation.angle,       rotation.angle * kRadToDeg,
            rotation.r[0][0],     rotation.r[0][1],     rotation.r[0][2],
            rotation.r[1][0],     rotation.r[1][1],     rotation.r[1][2],
            rotation.r[2][0],     rotation.r[2][1],     rotation.r[2][2]};
        for (double value : values)
            columns.push_back({value});
        writeCsvColumns(rotationCsv, headers, columns);
    }

    return {rotation, rotated, radius, angles};
}
