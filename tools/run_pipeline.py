#!/usr/bin/env python3
"""端到端流水线：读取 data/input 下的标注 xlsx，一次完成

1. 合并 σ 离群点清洗（样本平均）：
   - X0 / Y0（球心坐标）  -> C++ pooled-sigma
   - X5 / Y5（logo 位置） -> C++ pooled-sigma
   - L0 的 ΔX = X2 - X1、ΔY = Y2 - Y1 -> C++ pooled-sigma
2. 三次 B 样条节点选择与拟合（基于球心坐标） -> C++ bspline-select
3. logo 坐标与 B 样条拟合坐标作差
4. 球半径：R = (meanΔX + meanΔY) / 4
5. 平面拟合（C++ planefit）后用最小旋转把法向量对齐 +Y（C++ rotate），
   输出旋转后点坐标

最终只在 data/output 下写出一个 Excel（默认 consensus.xlsx）：
  - 工作表「球心坐标」：X, Y 两列（样本平均后的点）
  - 工作表「B样条拟合」：X, Y 两列（B 样条拟合后的点）
  - 工作表「logo坐标」：X0, Y0, X1, Y1 四列
      X0/Y0 = logo 位置（X5/Y5）的样本平均
      X1 = X0 - B样条拟合.X，Y1 = Y0 - B样条拟合.Y
  - 工作表「平面拟合」：A/B 列为 R 列 111 个半径、Z1 列；
      A113 用 Excel 公式 AVERAGE 求算术平均，Z1（B2:B112）用 Excel 公式
      SQRT(R^2 - X1^2 - Y1^2) 计算；C/D 列写入 C++ PlanFit 的法向量
      nx、ny、nz 与平面偏移 d（C 为标签，D 为数值，无表头行）
  - 工作表「坐标旋转」：X0/Y0/Z0 三列 111 行，用 Excel 公式引用本表
      右侧 F1:H3 的旋转矩阵 R（C++ rotate 算出）与 logo坐标!C/D、
      平面拟合!B 的 Z1；右侧 E~ 列同时写入 kx,ky,kz 与旋转角 θ；
      J/K 列（I 列留空）先旋转角（J）再俯仰角（K），Excel 公式：
      J = 主值 [0,360) 的 MOD(ATAN2)+ 按点序 ±180° 连续展开；K = DEGREES(ASIN(Y0/R))

C++ 程序与 Python 之间仍通过临时 CSV 交换数据（系统临时目录，运行后删除）。

示例：
    .venv/Scripts/python.exe tools/run_pipeline.py
    .venv/Scripts/python.exe tools/run_pipeline.py --sigma-k 3 --rule both --step 10
"""

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import openpyxl
    from openpyxl import Workbook
except ImportError:
    sys.exit("缺少 openpyxl，请使用项目虚拟环境：.venv\\Scripts\\python.exe")

SHEET_MEAN = "球心坐标"
SHEET_FIT = "B样条拟合"
SHEET_LOGO = "logo坐标"
SHEET_RADIUS = "平面拟合"
SHEET_ROTATE = "坐标旋转"
ROTATION_PARAM_KEYS = (
    "kx", "ky", "kz", "angle_rad", "angle_deg",
    "r11", "r12", "r13", "r21", "r22", "r23", "r31", "r32", "r33",
)
RADIUS_SOURCE_SHEET = "L0"
RADIUS_COLUMNS = ("X1", "Y1", "X2", "Y2")


def build_parser():
    parser = argparse.ArgumentParser(
        description="读取标注 xlsx，样本平均 + 三次 B 样条拟合 + logo 坐标作差 + 球半径，输出单个 Excel"
    )
    parser.add_argument("--input-dir", default="data/input", help="输入 xlsx 目录")
    parser.add_argument("--sheet", default="L1", help="输入工作表名")
    parser.add_argument("--x", default="X0", help="球心 x 列表头")
    parser.add_argument("--y", default="Y0", help="球心 y 列表头")
    parser.add_argument("--logo-x", default="X5", help="logo 位置 x 列表头")
    parser.add_argument("--logo-y", default="Y5", help="logo 位置 y 列表头")
    parser.add_argument("--header-row", type=int, default=1, help="表头行号")
    parser.add_argument(
        "--sigma-k", type=float, default=3.0, help="合并 σ 判定阈值倍数"
    )
    parser.add_argument(
        "--rule",
        choices=("both", "any"),
        default="both",
        help="both: X、Y 同时超限；any: 任一方向超限",
    )
    parser.add_argument(
        "--step", type=int, default=10, help="B 样条初始内部节点间隔（点）"
    )
    parser.add_argument(
        "--knots",
        type=int,
        default=None,
        help="强制 B 样条内部节点数；缺省按 RSS 拐点自动选择",
    )
    parser.add_argument(
        "--output", default="data/output/consensus.xlsx", help="最终 Excel 路径"
    )
    parser.add_argument("--exe", default=None, help="C++ 可执行文件路径")
    return parser


def is_finite_number(value):
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
    )


def normalize_key(value):
    """把序号规范为 int（整数值）或 float，便于跨表对齐。"""
    number = float(value)
    return int(number) if number.is_integer() else number


def read_sample(path, sheet_name, column_names, header_row, key_column="序号"):
    """读取一个 xlsx 样本的序号列与若干数值列。

    返回 (校验信息, [(序号, (值...)), ...] 或 None)。
    """
    required = [key_column] + list(column_names)
    info = {
        "file": path.name,
        "sheet": sheet_name,
        "has_sheet": False,
        "missing": list(required),
        "points": 0,
        "skipped": 0,
        "error": "",
    }
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        if sheet_name not in wb.sheetnames:
            info["error"] = f"缺少工作表 {sheet_name}"
            return info, None
        info["has_sheet"] = True

        rows = wb[sheet_name].iter_rows(values_only=True)
        for _ in range(header_row - 1):
            if next(rows, None) is None:
                info["error"] = f"不足 {header_row} 行"
                return info, None

        header_values = next(rows, None)
        if header_values is None:
            info["error"] = "没有表头行"
            return info, None

        header = [
            str(value).strip() if value is not None else "" for value in header_values
        ]
        info["missing"] = [name for name in required if name not in header]
        if info["missing"]:
            info["error"] = f"缺少列 {'/'.join(info['missing'])}"
            return info, None

        indices = [header.index(name) for name in required]
        data = []
        seen_keys = set()
        for row in rows:
            values = [
                row[index] if index < len(row) else None for index in indices
            ]
            if all(is_finite_number(value) for value in values):
                key = normalize_key(values[0])
                if key in seen_keys:
                    info["error"] = f"{sheet_name} 表序号重复: {key}"
                    return info, None
                seen_keys.add(key)
                data.append((key, tuple(float(value) for value in values[1:])))
            elif any(value not in (None, "") for value in row):
                info["skipped"] += 1
        info["points"] = len(data)
        return info, data
    finally:
        wb.close()


def align_records(reference_seq, records, label):
    """按基准文件序号顺序重排 [(序号, 值)]，并校验序号集合完全一致。"""
    mapping = {}
    for key, values in records:
        if key in mapping:
            raise SystemExit(f"{label}: 序号 {key} 重复")
        mapping[key] = values
    reference_set = set(reference_seq)
    missing = [key for key in reference_seq if key not in mapping]
    extra = [key for key in mapping if key not in reference_set]
    if missing or extra:
        raise SystemExit(
            f"{label}: 序号与基准不一致（缺少 {missing[:5]}，多出 {extra[:5]}）"
        )
    return [mapping[key] for key in reference_seq]


def print_validation(infos):
    print("[validation]")
    print(
        f"{'file':<22} {'sheet':<6} {'cols':<6} "
        f"{'points':>7} {'skipped':>8}  status"
    )
    for info in infos:
        ok = (
            info["has_sheet"]
            and not info["missing"]
            and info["points"] > 0
            and not info["error"]
        )
        status = "OK" if ok else f"FAIL: {info['error']}"
        print(
            f"{info['file']:<22} "
            f"{'Y' if info['has_sheet'] else 'N':<6} "
            f"{'OK' if not info['missing'] else 'MISS':<6} "
            f"{info['points']:>7} {info['skipped']:>8}  {status}"
        )


def write_long_csv(samples):
    """写 C++ pooled-sigma 需要的长表 CSV(point,sample,x,y)。"""
    fd, path = tempfile.mkstemp(prefix="pooled_sigma_in_", suffix=".csv", text=True)
    with os.fdopen(fd, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["point", "sample", "x", "y"])
        for sample_index, data in enumerate(samples, start=1):
            for point_index, (x_value, y_value) in enumerate(data, start=1):
                writer.writerow(
                    [point_index, sample_index, repr(x_value), repr(y_value)]
                )
    return path


def write_xy_csv(path, points):
    """写 C++ bspline-select 需要的 x,y CSV。"""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["x", "y"])
        for x_value, y_value in points:
            writer.writerow([repr(x_value), repr(y_value)])


def write_xyz_csv(path, points):
    """写 C++ planefit 需要的 x,y,z CSV。"""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["x", "y", "z"])
        for x_value, y_value, z_value in points:
            writer.writerow([repr(x_value), repr(y_value), repr(z_value)])


def read_plane_fit_result(path):
    """读取 C++ planefit 写出的单行结果 CSV（全精度）。"""
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {"nx", "ny", "nz", "d"}
        if not required.issubset(set(reader.fieldnames or [])):
            raise SystemExit(f"planefit 结果 CSV 缺少列: {required}")
        rows = list(reader)
    if len(rows) != 1:
        raise SystemExit(f"planefit 结果 CSV 行数应为 1，实际 {len(rows)}")
    row = rows[0]
    return {name: float(row[name]) for name in ("nx", "ny", "nz", "d")}


def read_rotated_result(path, expected_count):
    """读取 C++ rotate 写出的 CSV（旋转后坐标 + 球面俯仰角 / 旋转角）。"""
    points = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {
            "x_rot", "y_rot", "z_rot",
            "pitch_deg", "rotation_deg", "rotation_unwrapped_deg",
        }
        if not required.issubset(set(reader.fieldnames or [])):
            raise SystemExit(f"rotate 输出 CSV 缺少列: {required}")
        for row in reader:
            points.append((
                float(row["x_rot"]),
                float(row["y_rot"]),
                float(row["z_rot"]),
                float(row["pitch_deg"]),
                float(row["rotation_deg"]),
                float(row["rotation_unwrapped_deg"]),
            ))
    if len(points) != expected_count:
        raise SystemExit(
            f"rotate 输出点数 {len(points)} 与输入点数 {expected_count} 不一致"
        )
    return points


def compute_spherical_angles(rotated_points, radius):
    """独立复算球面俯仰角与旋转角（主值 + 按点序 ±180° 连续展开）。"""
    if not (radius > 0.0):
        raise SystemExit("球半径必须大于 0")
    angles = []
    for xr, yr, zr in rotated_points:
        ratio = max(-1.0, min(1.0, yr / radius))
        pitch = math.degrees(math.asin(ratio))
        if abs(xr) <= 1e-15 and abs(zr) <= 1e-15:
            rotation = 0.0
        else:
            rotation = math.degrees(math.atan2(-zr, xr)) % 360.0
        angles.append([pitch, rotation, rotation])
    for i in range(1, len(angles)):
        delta = (angles[i][1] - angles[i - 1][1] + 180.0) % 360.0 - 180.0
        angles[i][2] = angles[i - 1][2] + delta
    return angles


def read_rotation_result(path):
    """读取 C++ rotate 写出的单行旋转参数 CSV（k、θ 与 3×3 矩阵 R）。"""
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = set(ROTATION_PARAM_KEYS)
        if not required.issubset(set(reader.fieldnames or [])):
            raise SystemExit(f"rotate 参数 CSV 缺少列: {required}")
        rows = list(reader)
    if len(rows) != 1:
        raise SystemExit(f"rotate 参数 CSV 行数应为 1，实际 {len(rows)}")
    return {name: float(rows[0][name]) for name in ROTATION_PARAM_KEYS}


def read_pooled_result(path, expected_count):
    points = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {"point", "x0", "y0"}
        if not required.issubset(set(reader.fieldnames or [])):
            raise SystemExit(f"pooled-sigma 结果 CSV 缺少列: {required}")
        for row in reader:
            points.append((float(row["x0"]), float(row["y0"])))
    if len(points) != expected_count:
        raise SystemExit(
            f"pooled-sigma 输出点数 {len(points)} 与输入点数 {expected_count} 不一致"
        )
    return points


def read_fitted(path, expected_count):
    fits = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {"Xf", "Yf"}
        if not required.issubset(set(reader.fieldnames or [])):
            raise SystemExit(f"bspline-select 结果 CSV 缺少列: {required}")
        for row in reader:
            fits.append((float(row["Xf"]), float(row["Yf"])))
    if len(fits) != expected_count:
        raise SystemExit(
            f"bspline-select 输出点数 {len(fits)} 与输入点数 {expected_count} 不一致"
        )
    return fits


def run_pooled_sigma(exe, samples, point_count, sigma_k, rule, temp_paths):
    """对 samples[point] 做合并 σ 清洗与样本平均，返回逐点平均 (x0, y0)。"""
    long_csv = write_long_csv(samples)
    temp_paths.append(long_csv)
    result_csv = write_temp_file(prefix="pooled_sigma_out_")
    temp_paths.append(result_csv)
    run_exe(
        exe,
        [
            "pooled-sigma",
            long_csv,
            result_csv,
            "--k",
            str(sigma_k),
            "--rule",
            rule,
        ],
    )
    return read_pooled_result(result_csv, point_count)


def write_workbook(
    path, mean_points, fit_points, logo_points, radii, plane_fit, rotation
):
    """写一个 xlsx：球心坐标、B样条拟合、logo坐标、平面拟合、坐标旋转。"""
    if not (len(mean_points) == len(fit_points) == len(logo_points) == len(radii)):
        raise SystemExit("写出 Excel 失败：各表点数不一致")

    wb = Workbook()
    ws_mean = wb.active
    ws_mean.title = SHEET_MEAN
    ws_mean.append(["X", "Y"])
    for x_value, y_value in mean_points:
        ws_mean.append([x_value, y_value])

    ws_fit = wb.create_sheet(SHEET_FIT)
    ws_fit.append(["X", "Y"])
    for x_value, y_value in fit_points:
        ws_fit.append([x_value, y_value])

    ws_logo = wb.create_sheet(SHEET_LOGO)
    ws_logo.append(["X0", "Y0", "X1", "Y1"])
    for (logo_x, logo_y), (fit_x, fit_y) in zip(logo_points, fit_points):
        ws_logo.append(
            [logo_x, logo_y, logo_x - fit_x, logo_y - fit_y]
        )

    ws_radius = wb.create_sheet(SHEET_RADIUS)
    ws_radius.append(["R", "Z1"])
    for radius in radii:
        ws_radius.append([radius])
    last_data_row = len(radii) + 1
    mean_row = last_data_row + 1
    ws_radius.cell(
        row=mean_row,
        column=1,
        value=f"=AVERAGE(A2:A{last_data_row})",
    )
    for row in range(2, last_data_row + 1):
        ws_radius.cell(
            row=row,
            column=2,
            value=(
                f"=SQRT($A${mean_row}^2"
                f"-'{SHEET_LOGO}'!C{row}^2"
                f"-'{SHEET_LOGO}'!D{row}^2)"
            ),
        )

    # C/D 列：PlaneFit 法向量与平面偏移 d（C 标签，D 数值，无表头行）
    ws_radius["C1"] = "nx"
    ws_radius["D1"] = plane_fit["nx"]
    ws_radius["C2"] = "ny"
    ws_radius["D2"] = plane_fit["ny"]
    ws_radius["C3"] = "nz"
    ws_radius["D3"] = plane_fit["nz"]
    ws_radius["C4"] = "d"
    ws_radius["D4"] = plane_fit["d"]

    # 新表「坐标旋转」：X0/Y0/Z0 为 Excel 公式（引用右侧 F1:H3 的 R），
    # 右侧 E~ 列写入 C++ rotate 算出的旋转矩阵、轴与角
    ws_rot = wb.create_sheet(SHEET_ROTATE)
    ws_rot.append(["X0", "Y0", "Z0"])
    for row in range(2, last_data_row + 1):
        for column, matrix_row in ((1, 1), (2, 2), (3, 3)):
            ws_rot.cell(
                row=row,
                column=column,
                value=(
                    f"=$F${matrix_row}*'{SHEET_LOGO}'!C{row}"
                    f"+$G${matrix_row}*'{SHEET_LOGO}'!D{row}"
                    f"+$H${matrix_row}*'{SHEET_RADIUS}'!B{row}"
                ),
            )
    ws_rot["E1"] = "旋转矩阵 R"
    for i in range(3):
        for j in range(3):
            ws_rot.cell(
                row=1 + i,
                column=6 + j,
                value=rotation[f"r{i + 1}{j + 1}"],
            )
    ws_rot["E5"] = "旋转轴 k"
    ws_rot["F5"] = rotation["kx"]
    ws_rot["G5"] = rotation["ky"]
    ws_rot["H5"] = rotation["kz"]
    ws_rot["E6"] = "旋转角 θ (deg)"
    ws_rot["F6"] = rotation["angle_deg"]
    ws_rot["E7"] = "旋转角 θ (rad)"
    ws_rot["F7"] = rotation["angle_rad"]

    # J/K 列（与 A~H 空一列 I）：先旋转角（J）、再俯仰角（K），用 Excel 公式引用 A/B/C 列
    #   旋转角 J：J2 = MOD(DEGREES(ATAN2(x', -z'))+360, 360)（主值 [0,360)）
    #             J{r} = J{r-1} + MOD(DEGREES(ATAN2(x', -z')) - J{r-1} + 180, 360) - 180
    #             （按点序 ±180° 连续展开）
    #   俯仰角 K：DEGREES(ASIN(y' / R))，R 取「平面拟合」A113 平均半径
    ws_rot["J1"] = "旋转角"
    ws_rot["K1"] = "俯仰角"
    for row in range(2, last_data_row + 1):
        if row == 2:
            ws_rot.cell(
                row=row,
                column=10,
                value=f"=MOD(DEGREES(ATAN2(A{row},-C{row}))+360,360)",
            )
        else:
            ws_rot.cell(
                row=row,
                column=10,
                value=(
                    f"=J{row - 1}+MOD(DEGREES(ATAN2(A{row},-C{row}))"
                    f"-J{row - 1}+180,360)-180"
                ),
            )
        ws_rot.cell(
            row=row,
            column=11,
            value=f"=DEGREES(ASIN(B{row}/'{SHEET_RADIUS}'!$A${mean_row}))",
        )

    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    wb.save(output)
    return output


def run_exe(exe, arguments):
    completed = subprocess.run([str(exe), *arguments])
    if completed.returncode != 0:
        raise SystemExit(f"C++ 程序退出码: {completed.returncode}")


def main():
    args = build_parser().parse_args()

    exe = (
        Path(args.exe)
        if args.exe
        else Path(__file__).resolve().parent.parent / "least_squares.exe"
    )
    if not exe.is_file():
        sys.exit(f"找不到可执行文件: {exe}（请先编译，或用 --exe 指定）")

    input_dir = Path(args.input_dir)
    files = sorted(
        p for p in input_dir.glob("*.xlsx") if not p.name.startswith("~$")
    )
    if not files:
        sys.exit(f"目录中没有 xlsx 文件: {input_dir}")

    l1_columns = [args.x, args.y, args.logo_x, args.logo_y]

    # 1. 校验并读取各样本文件（球心 X0/Y0 + logo X5/Y5，以及 L0 的 X1/Y1/X2/Y2）
    infos = []
    radius_infos = []
    sample_records = []
    radius_records = []
    for path in files:
        info, data = read_sample(path, args.sheet, l1_columns, args.header_row)
        radius_info, radius_data = read_sample(
            path, RADIUS_SOURCE_SHEET, RADIUS_COLUMNS, args.header_row
        )
        infos.append(info)
        radius_infos.append(radius_info)
        sample_records.append(data)
        radius_records.append(radius_data)

    print_validation(infos)
    print(
        f"[validation] 半径输入（{RADIUS_SOURCE_SHEET}: "
        f"{'/'.join(RADIUS_COLUMNS)}）"
    )
    print_validation(radius_infos)
    sys.stdout.flush()

    failures = [
        f"{info['file']}[{info['sheet']}]"
        for info in infos + radius_infos
        if not (
            info["has_sheet"]
            and not info["missing"]
            and info["points"] > 0
            and not info["error"]
        )
    ]
    if failures:
        sys.exit(f"校验失败: {', '.join(failures)}")
    if len(files) < 2:
        sys.exit("样本数少于 2，无法估计合并 σ")

    reference_seq = [key for key, _ in sample_records[0]]
    point_count = len(reference_seq)
    aligned_samples = [
        align_records(reference_seq, records, f"{files[j].name}[{args.sheet}]")
        for j, records in enumerate(sample_records)
    ]
    aligned_radius = [
        align_records(
            reference_seq, records, f"{files[j].name}[{RADIUS_SOURCE_SHEET}]"
        )
        for j, records in enumerate(radius_records)
    ]

    mean_samples = [
        [(values[0], values[1]) for values in rows] for rows in aligned_samples
    ]
    logo_samples = [
        [(values[2], values[3]) for values in rows] for rows in aligned_samples
    ]
    # 球半径输入：ΔX = X2 - X1, ΔY = Y2 - Y1（两通道联合做合并 σ 清洗）
    radius_samples = [
        [(x2 - x1, y2 - y1) for x1, y1, x2, y2 in rows]
        for rows in aligned_radius
    ]

    temp_paths = []
    try:
        # 2. 合并 σ 清洗 -> 球心样本平均点、logo 样本平均点、半径两通道均值
        mean_points = run_pooled_sigma(
            exe, mean_samples, point_count, args.sigma_k, args.rule, temp_paths
        )
        logo_points = run_pooled_sigma(
            exe, logo_samples, point_count, args.sigma_k, args.rule, temp_paths
        )
        radius_channels = run_pooled_sigma(
            exe, radius_samples, point_count, args.sigma_k, args.rule, temp_paths
        )
        radii = [
            (mean_dx + mean_dy) / 4.0 for mean_dx, mean_dy in radius_channels
        ]

        # 3. 三次 B 样条节点选择与拟合（基于球心坐标） -> 拟合点
        bspline_in = write_temp_file(prefix="bspline_in_")
        temp_paths.append(bspline_in)
        write_xy_csv(bspline_in, mean_points)
        fitted_csv = write_temp_file(prefix="bspline_fit_")
        temp_paths.append(fitted_csv)
        summary_csv = write_temp_file(prefix="bspline_summary_")
        temp_paths.append(summary_csv)

        bspline_args = [
            "bspline-select",
            bspline_in,
            fitted_csv,
            summary_csv,
            "--step",
            str(args.step),
        ]
        if args.knots is not None:
            bspline_args.extend(["--k", str(args.knots)])
        run_exe(exe, bspline_args)
        fit_points = read_fitted(fitted_csv, point_count)

        # 4. 球面三维点 (X1, Y1, Z1) -> C++ PlaneFit 拟合平面，取法向量与偏移 d
        mean_radius = sum(radii) / len(radii)
        plane_points = []
        for (logo_x, logo_y), (fit_x, fit_y) in zip(logo_points, fit_points):
            x1 = logo_x - fit_x
            y1 = logo_y - fit_y
            radicand = mean_radius * mean_radius - x1 * x1 - y1 * y1
            if radicand < 0.0:
                raise SystemExit(
                    f"Z1 计算出现负数（R^2 - X1^2 - Y1^2 = {radicand:.6g}），无法开根号"
                )
            plane_points.append((x1, y1, math.sqrt(radicand)))

        plane_in = write_temp_file(prefix="planefit_in_")
        temp_paths.append(plane_in)
        write_xyz_csv(plane_in, plane_points)
        plane_out = write_temp_file(prefix="planefit_out_")
        temp_paths.append(plane_out)
        run_exe(exe, ["planefit", plane_in, plane_out])
        plane_fit = read_plane_fit_result(plane_out)
        print(
            f"[planefit] normal=({plane_fit['nx']:.12g}, "
            f"{plane_fit['ny']:.12g}, {plane_fit['nz']:.12g}) "
            f"d={plane_fit['d']:.12g}"
        )

        # 5. 坐标旋转：最小旋转把法向量对齐 +Y（绕原点），用同一批 111 个点
        rotate_in = write_temp_file(prefix="rotate_in_")
        temp_paths.append(rotate_in)
        write_xyz_csv(rotate_in, plane_points)
        rotate_out = write_temp_file(prefix="rotate_out_")
        temp_paths.append(rotate_out)
        rotation_out = write_temp_file(prefix="rotate_params_")
        temp_paths.append(rotation_out)
        run_exe(
            exe,
            [
                "rotate",
                rotate_in,
                plane_out,
                rotate_out,
                rotation_out,
                "--radius",
                repr(mean_radius),
            ],
        )
        rotated_rows = read_rotated_result(rotate_out, point_count)
        rotated_points = [row[:3] for row in rotated_rows]
        rotation = read_rotation_result(rotation_out)

        # 一致性校验：用 C++ 输出的 R 重算一遍，应与 C++ 旋转后坐标一致
        check_diff = 0.0
        for (x1, y1, z1), (xr, yr, zr) in zip(plane_points, rotated_points):
            ex = (
                rotation["r11"] * x1
                + rotation["r12"] * y1
                + rotation["r13"] * z1
            )
            ey = (
                rotation["r21"] * x1
                + rotation["r22"] * y1
                + rotation["r23"] * z1
            )
            ez = (
                rotation["r31"] * x1
                + rotation["r32"] * y1
                + rotation["r33"] * z1
            )
            check_diff = max(check_diff, abs(ex - xr), abs(ey - yr), abs(ez - zr))
        print(
            f"[rotate] k=({rotation['kx']:.12g}, "
            f"{rotation['ky']:.12g}, {rotation['kz']:.12g}) "
            f"theta={rotation['angle_deg']:.9f} deg, "
            f"R 复核最大差={check_diff:.3g}"
        )

        # 球面两角独立复算核对（俯仰角、旋转角主值、连续展开值，容差 1e-9）
        expected_angles = compute_spherical_angles(rotated_points, mean_radius)
        angle_diff = 0.0
        for row, expected in zip(rotated_rows, expected_angles):
            for index in range(3):
                angle_diff = max(angle_diff, abs(row[3 + index] - expected[index]))
        if angle_diff > 1e-9:
            raise SystemExit(f"球面两角复核失败：最大差 {angle_diff:.6g}")
        pitches = [row[3] for row in rotated_rows]
        rotations = [row[4] for row in rotated_rows]
        unwrapped = [row[5] for row in rotated_rows]
        print(
            f"[angles] radius={mean_radius:.12g}, "
            f"pitch=[{min(pitches):.6f}, {max(pitches):.6f}] deg, "
            f"rotation=[{min(rotations):.6f}, {max(rotations):.6f}] deg, "
            f"unwrapped=[{unwrapped[0]:.6f}, {unwrapped[-1]:.6f}] deg, "
            f"独立复算最大差={angle_diff:.3g}"
        )

        # 6. 写出最终 Excel（球心、B样条、logo坐标、平面拟合、坐标旋转）
        output = write_workbook(
            args.output,
            mean_points,
            fit_points,
            logo_points,
            radii,
            plane_fit,
            rotation,
        )
        print(
            f"[write] {output}: 工作表「{SHEET_MEAN}」{point_count} 行, "
            f"「{SHEET_FIT}」{point_count} 行, "
            f"「{SHEET_LOGO}」{point_count} 行 (X0,Y0,X1,Y1), "
            f"「{SHEET_RADIUS}」{point_count} 行 (R, Z1, C/D 法向量 nx,ny,nz,d), "
            f"「{SHEET_ROTATE}」{point_count} 行 (X0,Y0,Z0 公式 + 右侧 R 辅助块 + "
            f"J/K 列旋转角/俯仰角公式)"
        )
    finally:
        for temp_path in temp_paths:
            try:
                os.unlink(temp_path)
            except OSError:
                pass

    return 0


def write_temp_file(prefix):
    fd, name = tempfile.mkstemp(prefix=prefix, suffix=".csv", text=True)
    os.close(fd)
    return name


if __name__ == "__main__":
    sys.exit(main())
