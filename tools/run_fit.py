#!/usr/bin/env python3
"""用 openpyxl 读取 xlsx 指定列，写成临时 CSV 后调用 C++ 拟合程序。

示例：
    python tools/run_fit.py linefit  --input lab110.xlsx --sheet L1 --x X0 --y Y0
    python tools/run_fit.py planefit --input consensus_lab110.xlsx --sheet L2 \
        --x X6 --y Y6 --z Z6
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
except ImportError:
    sys.exit("缺少 openpyxl，请先安装：pip install openpyxl")


def build_parser():
    parser = argparse.ArgumentParser(
        description="读取 xlsx 中指定表头的列，并调用 C++ 拟合程序"
    )
    sub = parser.add_subparsers(dest="mode", required=True)

    def add_common(p):
        p.add_argument("--input", required=True, help="xlsx 文件路径")
        p.add_argument("--sheet", required=True, help="工作表名")
        p.add_argument("--x", required=True, help="x 列的表头名")
        p.add_argument("--y", required=True, help="y 列的表头名")
        p.add_argument(
            "--header-row", type=int, default=1, help="表头所在行号（从 1 开始）"
        )
        p.add_argument(
            "--exe", default=None, help="C++ 可执行文件路径（默认项目根目录）"
        )
        p.add_argument(
            "--csv-out",
            default=None,
            help="把 CSV 写到指定路径（默认使用临时文件并在运行后删除）",
        )
        p.add_argument(
            "--no-run",
            action="store_true",
            help="只导出 CSV，不调用 C++（需同时指定 --csv-out）",
        )

    add_common(sub.add_parser("linefit", help="直线拟合（x, y）"))
    planefit = sub.add_parser("planefit", help="平面拟合（x, y, z）")
    add_common(planefit)
    planefit.add_argument("--z", required=True, help="z 列的表头名")

    return parser


def read_numeric_columns(path, sheet, headers, header_row):
    """返回 (rows, skipped)，rows 中每项按 headers 顺序存放 float。"""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        if sheet not in wb.sheetnames:
            raise SystemExit(
                f"工作表不存在: {sheet}（可用: {', '.join(wb.sheetnames)}）"
            )

        rows = wb[sheet].iter_rows(values_only=True)
        for _ in range(header_row - 1):
            if next(rows, None) is None:
                raise SystemExit(f"工作表 {sheet} 不足 {header_row} 行")

        header_values = next(rows, None)
        if header_values is None:
            raise SystemExit(f"工作表 {sheet} 没有表头行")

        header = [
            str(value).strip() if value is not None else "" for value in header_values
        ]
        indices = []
        for name in headers:
            try:
                indices.append(header.index(name))
            except ValueError:
                available = ", ".join(name for name in header if name)
                raise SystemExit(f"表头不存在: {name}（可用: {available}）")

        data = []
        skipped = 0
        for row in rows:
            values = []
            valid = True
            for index in indices:
                value = row[index] if index < len(row) else None
                if isinstance(value, bool) or not isinstance(value, (int, float)):
                    valid = False
                    break
                if not math.isfinite(value):
                    valid = False
                    break
                values.append(float(value))
            if valid:
                data.append(values)
            elif any(value not in (None, "") for value in row):
                skipped += 1
        return data, skipped
    finally:
        wb.close()


def write_csv(path, headers, rows):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(headers)
        writer.writerows(rows)  # float 的 str() 为最短往返表示，精度足够
    return path


def main():
    args = build_parser().parse_args()
    if args.no_run and not args.csv_out:
        sys.exit("--no-run 需要同时指定 --csv-out")

    xlsx_headers = [args.x, args.y]
    csv_headers = ["x", "y"]
    if args.mode == "planefit":
        xlsx_headers.append(args.z)
        csv_headers.append("z")

    data, skipped = read_numeric_columns(
        args.input, args.sheet, xlsx_headers, args.header_row
    )
    if not data:
        sys.exit("没有可用的数值行")
    if skipped:
        print(f"[info] 跳过 {skipped} 行缺失或非数值数据", file=sys.stderr)

    label = "LineFit" if args.mode == "linefit" else "PlaneFit"
    source = (
        f"=== {label}: {args.input} / {args.sheet} "
        f"({', '.join(xlsx_headers)}) ==="
    )

    temp_path = None
    if args.csv_out:
        csv_path = Path(args.csv_out)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        write_csv(csv_path, csv_headers, data)
        print(f"[csv] {csv_path}", flush=True)
        if args.no_run:
            return 0
    else:
        fd, temp_name = tempfile.mkstemp(
            prefix="least_squares_", suffix=".csv", text=True
        )
        os.close(fd)
        csv_path = Path(temp_name)
        write_csv(csv_path, csv_headers, data)
        temp_path = csv_path

    try:
        exe = (
            Path(args.exe)
            if args.exe
            else Path(__file__).resolve().parent.parent / "least_squares.exe"
        )
        if not exe.is_file():
            sys.exit(f"找不到可执行文件: {exe}（请先编译，或用 --exe 指定）")

        print(source, flush=True)
        completed = subprocess.run([str(exe), args.mode, str(csv_path)])
        return completed.returncode
    finally:
        if temp_path is not None:
            try:
                temp_path.unlink()
            except OSError:
                pass


if __name__ == "__main__":
    sys.exit(main())
