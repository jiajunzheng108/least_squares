#!/usr/bin/env python3
"""端到端流水线：读取 data/input 下的标注 xlsx，依次完成

1. 合并 σ 离群点清洗（样本平均）    -> C++ pooled-sigma
2. 三次 B 样条节点选择与拟合         -> C++ bspline-select

最终只在 data/output 下写出一个 Excel（默认 consensus.xlsx）：
  - 工作表「球心坐标」：X, Y 两列（样本平均后的点）
  - 工作表「B样条拟合」：X, Y 两列（B 样条拟合后的点）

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


def build_parser():
    parser = argparse.ArgumentParser(
        description="读取标注 xlsx，样本平均 + 三次 B 样条拟合，输出单个 Excel"
    )
    parser.add_argument("--input-dir", default="data/input", help="输入 xlsx 目录")
    parser.add_argument("--sheet", default="L1", help="输入工作表名")
    parser.add_argument("--x", default="X0", help="x 列表头")
    parser.add_argument("--y", default="Y0", help="y 列表头")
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


def read_sample(path, sheet_name, x_name, y_name, header_row):
    """读取一个 xlsx 样本，返回 (校验信息, [(x, y), ...] 或 None)。"""
    info = {
        "file": path.name,
        "has_sheet": False,
        "has_x": False,
        "has_y": False,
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
        info["has_x"] = x_name in header
        info["has_y"] = y_name in header
        if not (info["has_x"] and info["has_y"]):
            info["error"] = f"缺少列 {x_name}/{y_name}"
            return info, None

        x_index = header.index(x_name)
        y_index = header.index(y_name)
        data = []
        for row in rows:
            x_value = row[x_index] if x_index < len(row) else None
            y_value = row[y_index] if y_index < len(row) else None
            if is_finite_number(x_value) and is_finite_number(y_value):
                data.append((float(x_value), float(y_value)))
            elif any(value not in (None, "") for value in row):
                info["skipped"] += 1
        info["points"] = len(data)
        return info, data
    finally:
        wb.close()


def print_validation(infos):
    print("[validation]")
    print(
        f"{'file':<22} {'sheet':<6} {'X':<3} {'Y':<3} "
        f"{'points':>7} {'skipped':>8}  status"
    )
    for info in infos:
        ok = (
            info["has_sheet"]
            and info["has_x"]
            and info["has_y"]
            and info["points"] > 0
        )
        status = "OK" if ok else f"FAIL: {info['error']}"
        print(
            f"{info['file']:<22} "
            f"{'Y' if info['has_sheet'] else 'N':<6} "
            f"{'Y' if info['has_x'] else 'N':<3} "
            f"{'Y' if info['has_y'] else 'N':<3} "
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


def write_workbook(path, mean_points, fit_points):
    """只写一个 xlsx：球心坐标（X,Y） + B样条拟合（X,Y）。"""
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

    # 1. 校验并读取各样本文件
    infos = []
    samples = []
    for path in files:
        info, data = read_sample(path, args.sheet, args.x, args.y, args.header_row)
        infos.append(info)
        samples.append(data)

    print_validation(infos)
    sys.stdout.flush()

    failures = [
        info["file"]
        for info in infos
        if not (
            info["has_sheet"]
            and info["has_x"]
            and info["has_y"]
            and info["points"] > 0
        )
    ]
    if failures:
        sys.exit(f"校验失败: {', '.join(failures)}")

    point_counts = {info["points"] for info in infos}
    if len(point_counts) != 1:
        detail = ", ".join(
            f"{info['file']}={info['points']}" for info in infos
        )
        sys.exit(f"各文件有效点数不一致: {detail}")
    point_count = point_counts.pop()
    if len(files) < 2:
        sys.exit("样本数少于 2，无法估计合并 σ")

    temp_paths = []
    try:
        # 2. 合并 σ 清洗 -> 样本平均点
        long_csv = write_long_csv(samples)
        temp_paths.append(long_csv)
        fd, result_name = tempfile.mkstemp(
            prefix="pooled_sigma_out_", suffix=".csv", text=True
        )
        os.close(fd)
        result_csv = result_name
        temp_paths.append(result_csv)

        run_exe(
            exe,
            [
                "pooled-sigma",
                long_csv,
                result_csv,
                "--k",
                str(args.sigma_k),
                "--rule",
                args.rule,
            ],
        )
        mean_points = read_pooled_result(result_csv, point_count)

        # 3. 三次 B 样条节点选择与拟合 -> 拟合点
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

        # 4. 写出最终 Excel
        output = write_workbook(args.output, mean_points, fit_points)
        print(
            f"[write] {output}: 工作表「{SHEET_MEAN}」{point_count} 行, "
            f"「{SHEET_FIT}」{point_count} 行"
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
