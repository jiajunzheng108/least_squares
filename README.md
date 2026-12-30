# 最小二乘拟合

C++17 实现拟合算法，Python + openpyxl 负责 xlsx 表格读写：

```
xlsx ──openpyxl──> tools/run_fit.py ──临时 CSV──> least_squares.exe <linefit|planefit>
```

目前包含两类用法：

- 命令行算法：`linefit`（直线拟合）、`planefit`（平面拟合）、`rotate`（最小旋转，把平面法向量对齐 +Y）、`pooled-sigma`、`bspline-select`，结果打印到控制台（`planefit` / `rotate` 可选输出全精度 CSV）；
- 端到端流水线：`tools/run_pipeline.py` 读取 `data/input` 下的标注 xlsx，依次完成合并 σ 清洗（球心 `X0/Y0`、logo `X5/Y5` 与 `L0` 的 `ΔX/ΔY` 样本平均）、三次 B 样条节点选择/拟合、logo 坐标与拟合坐标作差、球半径与 Z1 计算、PlaneFit 平面拟合、最小旋转坐标变换，最终只在 `data/output/consensus.xlsx` 输出一个 Excel（工作表 `球心坐标`、`B样条拟合`、`logo坐标`、`平面拟合`、`坐标旋转`）。

## 依赖

- C++17 编译器（本地使用 w64devkit GCC 14.2）
- Python 3 + openpyxl

项目使用 `.venv` 虚拟环境（已被 git 忽略）。首次使用：

```bash
python -m venv .venv
.venv\Scripts\python -m pip install openpyxl
```

VS Code 的调试配置与导出任务都已指向 `.venv/Scripts/python.exe`，无需依赖系统 PATH 中的 Python。

## 1、LineFit（直线拟合）

- `uniformLineFit`：等步长联合优化。点序号作为自变量，同时估计起点、x 步长和直线参数，使各点到拟合直线上对应点的残差尽量均匀。
- `orthogonalLineFit`：正交距离回归（总体最小二乘，同时考虑 x、y 方向残差）。
- `orthogonalFitResidual`：先定方向，再直接计算各点到直线的垂直距离，不做均匀分布约束。

结果包含斜率 `k`、截距 `b`、起始点 `Xb`、x 方向间隔 `d`、逐点拟合坐标 `xFit`/`yFit`、残差 `residual` 和残差平方和 `sse`。

## 2、PlaneFit（平面拟合）

用 SVD（one-sided Jacobi）对三维点做正交距离平面拟合，最小化各点到平面的正交距离平方和。结果包含：

- 质心 `(cx, cy, cz)`
- 单位法向量 `(nx, ny, nz)`
- 平面方程偏移 `d`（`n·p + d = 0`）
- 三个奇异值 `sv1 >= sv2 >= sv3`
- 残差平方和 `sse = sv3²` 及逐点残差

## 3、CoordinateRotation（坐标旋转）

用最小旋转（Rodrigues）把平面单位法向量 `n` 转到全局 `+Y` 轴 `(0, 1, 0)`，绕原点、不平移，
对每个三维点做 `p' = R p`：

- 旋转轴 `k = (n × e_y) / ‖n × e_y‖`
- 旋转角 `θ = atan2(‖n × e_y‖, n·e_y)`
- `R = I + sinθ·[k]× + (1 − cosθ)·[k]×²`（自检 `R·n = e_y`、`det R = 1`）
- 退化：`n ≈ +Y` 时 `R = I`；`n ≈ −Y` 时固定取绕 `+X` 轴 180°
- 结果包含轴、角、3×3 矩阵 `R` 与所有旋转后点 `(x', y', z')`；当前数据 `θ = 91.4338°`，
  拟合平面变为 `y' = −d = 42.7319`（水平线）
- 球面两角（`SphericalAngleConverter`，点在半径 `R` 的球面上）：
  - 俯仰角 `pitch = asin(y' / R)`（度，范围 [-90°, 90°]，`asin` 参数夹紧到 [-1, 1]）；
  - 旋转角 `rotation = atan2(-z', x')`（右手绕 `+Y` 轴、从 `+X'` 起，主值 `[0°, 360°)`）；
  - 连续展开 `rotationUnwrapped`：首点取主值，之后逐点累加相邻主值差并把差规约到
    `(-180°, 180°]`（与 Excel 公式 `MOD(·+180,360)-180` 一致）；
  - `R <= 0` 时构造报错；极点处（`x'≈0` 且 `z'≈0`）旋转角取 0

## 目录结构

```
include/core/        算法核心（LineFit、PlaneFit）
include/pipeline/    流程封装（调用算法并打印结果）
include/utils/       CSV 读取
src/                 对应实现
tools/run_fit.py     读取 xlsx、调用 C++ 程序（linefit / planefit）
tools/run_pipeline.py 端到端流水线：样本平均 + B 样条拟合 + 平面拟合 + 坐标旋转，输出单个 Excel
main.cpp             命令行入口
data/                输入/输出数据目录（不纳入 git）
```

## 编译

```bash
g++ -std=c++17 -g -Iinclude main.cpp src/core/*.cpp src/pipeline/*.cpp src/utils/*.cpp -o least_squares.exe
```

或在 VS Code 中按 `Ctrl+Shift+B` 执行默认构建任务（见 `.vscode/tasks.json`）。

## 端到端流水线（球心/logo 样本平均 + B 样条拟合）

```bash
.venv/Scripts/python.exe tools/run_pipeline.py
```

可选参数：`--input-dir`（默认 `data/input`）、`--sheet L1`、`--x X0`、`--y Y0`、
`--logo-x X5`、`--logo-y Y5`、`--header-row 1`、`--sigma-k 3.0`、`--rule both|any`、
`--step 10`、`--knots N`（强制 B 样条内部节点数，缺省按 RSS 拐点自动选择）、
`--output data/output/consensus.xlsx`、`--exe PATH`。

最终只生成一个 Excel：`data/output/consensus.xlsx`

- 工作表 `球心坐标`：`X`、`Y` 两列，`X0/Y0` 样本平均（合并 σ 清洗）后的数据点；
- 工作表 `B样条拟合`：`X`、`Y` 两列，对球心坐标做三次 B 样条拟合后的数据点；
- 工作表 `logo坐标`：`X0`、`Y0`、`X1`、`Y1` 四列
  - `X0/Y0`：logo 位置（`X5/Y5`）的样本平均；
  - `X1 = X0 − B样条拟合.X`，`Y1 = Y0 − B样条拟合.Y`；
- 工作表 `平面拟合`：`A`/`B` 列为半径与 Z1，`C`/`D` 列为平面法向量与偏移：
  - `R` 列（`A2:A112`）111 个半径，由各样本 `L0` 表的 `ΔX = X2 − X1`、
    `ΔY = Y2 − Y1` 经合并 σ 清洗、逐点样本平均后按 `R = (meanΔX + meanΔY) / 4`
    计算；`A113` 写入 Excel 公式 `=AVERAGE(A2:A112)` 求算术平均；
  - `Z1` 列（`B2:B112`）每行写入公式
    `=SQRT($A$113^2-'logo坐标'!C2^2-'logo坐标'!D2^2)`，其中 `C/D` 对应当前行
    `logo坐标` 的 `X1/Y1`（公式而非写死数值，openpyxl 读取时需用
    `data_only=False` 查看公式，用 Excel 打开会自动计算）；
  - `C1:C4` 为标签 `nx`、`ny`、`nz`、`d`，`D1:D4` 为对应数值：将 111 个
    `(X1, Y1, Z1)` 三维点送入 C++ `planefit`（SVD 正交平面拟合）得到单位法向量
    `(nx, ny, nz)` 与平面偏移 `d`（`n·p + d = 0`），全精度写入；
- 工作表 `坐标旋转`：`X0`、`Y0`、`Z0` 三列，111 行旋转后点坐标
  - `X0/Y0/Z0` 每格为 Excel 公式：`=$F$1*'logo坐标'!C2+$G$1*'logo坐标'!D2+$H$1*'平面拟合'!B2`
    （第 2 行；`Y0`、`Z0` 用 `$F$2/$G$2/$H$2` 与 `$F$3/$G$3/$H$3`），即
    `p' = R·(X1, Y1, Z1)`，其中 `Z1` 取 `平面拟合!B` 的公式值；
  - 右侧辅助块：`E1` 标签 `旋转矩阵 R`，`F1:H3` 为 C++ `rotate` 算出的 3×3 矩阵
    （数值）；`E5` 标签 `旋转轴 k`，`F5:H5` 为 `kx,ky,kz`；`E6/F6` 为旋转角（度），
    `E7/F7` 为旋转角（弧度）；
  - `J`/`K` 列（`I` 列留空）：先旋转角（`J`）再俯仰角（`K`），即
    `J1 = 旋转角`、`K1 = 俯仰角`，各 111 行 Excel 公式：
    - `J2`：`=MOD(DEGREES(ATAN2(A2,-C2))+360,360)`（主值 `[0, 360)`）；
    - `J3:J112`：`=J2+MOD(DEGREES(ATAN2(A3,-C3))-J2+180,360)-180`（按点序 ±180° 连续展开）；
    - `K2:K112`：`=DEGREES(ASIN(B2/'平面拟合'!$A$113))`（`R` 取平均半径 `A113`）；
  - 同样为公式、无缓存值，需用 Excel/WPS 打开或 `data_only=False` 查看。

半径输入要求 `L0` 表含 `序号`、`X1`、`Y1`、`X2`、`Y2` 列，并与 `L1` 按 `序号`
对齐校验（点数、序号集合必须一致，否则报错退出）。

中间 CSV 只作为与 C++ 程序交换数据的临时文件，运行结束后自动删除，不再保留其他输出文件；
σ、离群点、候选节点表等诊断信息打印到控制台。

## 运行

```bash
python tools/run_fit.py linefit --input lab110.xlsx --sheet L1 --x X0 --y Y0

python tools/run_fit.py planefit --input consensus_lab110.xlsx --sheet L2 \
    --x X6 --y Y6 --z Z6
```

可选参数：

- `--header-row N`：表头所在行号，默认 1；
- `--exe PATH`：C++ 可执行文件路径，默认项目根目录的 `least_squares.exe`。

脚本只读取 xlsx，不会修改原文件；拟合结果只打印到控制台。

也可以直接调用 C++ 程序（CSV 首行为表头）：

```bash
least_squares.exe linefit  input.csv   # CSV 列: x,y
least_squares.exe planefit input.csv   # CSV 列: x,y,z
least_squares.exe planefit input.csv result.csv  # 可选：另写全精度结果 CSV
# result.csv 列: nx,ny,nz,d,cx,cy,cz,sv1,sv2,sv3,sse（单行）
least_squares.exe rotate points.csv result.csv out.csv [rotation.csv] [--radius R]
# points.csv 列: x,y,z；result.csv 为上一步 planefit 结果（读 nx,ny,nz）
# out.csv 列: x_rot,y_rot,z_rot,pitch_deg,rotation_deg,rotation_unwrapped_deg
#   （旋转后坐标 + 球面俯仰角/旋转角主值/旋转角连续展开值，单位度）
# rotation.csv 可选，单行 kx,ky,kz,angle_rad,angle_deg,r11..r33
# --radius R 可选，球半径（> 0）；缺省取各旋转后点到原点距离的算术平均
```

## VS Code 一键运行/调试

打开 Run and Debug 面板，选择以下配置：

| 配置 | 调试对象 | 说明 |
|---|---|---|
| `一键调试：LineFit (Python)` | `tools/run_fit.py` | 读取 `lab110.xlsx` / `L1` / `X0,Y0` |
| `一键调试：PlaneFit (Python)` | `tools/run_fit.py` | 读取 `consensus_lab110.xlsx` / `L2` / `X6,Y6,Z6` |
| `一键调试：LineFit (C++)` | `least_squares.exe` | 使用 `data/output/debug_linefit.csv` |
| `一键调试：PlaneFit (C++)` | `least_squares.exe` | 使用 `data/output/debug_planefit.csv` |

- **F5**：调试运行；**Ctrl+F5**：不调试运行。
- Python 配置调试脚本层；C++ 作为子进程运行，不在 gdb 中。
- C++ 配置的 `preLaunchTask` 会先构建，再执行“导出调试 CSV”任务生成输入文件，然后用 gdb 启动。
- 调试 CSV 也手动生成：
  ```bash
  python tools/run_fit.py linefit --input lab110.xlsx --sheet L1 --x X0 --y Y0 \
      --csv-out data/output/debug_linefit.csv --no-run
  ```

## 数据文件

- `lab110.xlsx`、`label.xlsx`、`consensus_lab110.xlsx`：根目录下的原始数据
- `data/input/`：输入数据（`data/` 已被 `.gitignore` 忽略）
- `data/output/`：预留的输出目录
