# Curl-Flow 图 17 复现 · 二维不可压 Euler 流

Fortran 求解器在一张 20 × 20 的 MAC 网格上生成动态流场，推进两组各 26,053 个被动示踪粒子。两组共用初始位置、投影后的面速度、时间步和三阶 Runge–Kutta 公式。唯一的组间差别是粒子查询速度的方法。一组分别对交错面速度做双线性插值，另一组用顶点流函数的二次 B 样条求旋度。

目标来自 Chang 等人的 [Curl-Flow（2022）](https://doi.org/10.1145/3550454) 第 3、4 和 6.1 节。图 17 展示粒子分布，图 18 用细分子格计数。流场、初始粒子和轨迹都由本项目生成。无需作者代码、论文图片或 MPM 求解器。

## 在 Windows 上运行

以下命令均在本文件所在的 `submission` 目录执行。首次从仓库根目录进入时先执行 `Set-Location submission`。需要 CMake 3.22 或更高版本、Intel oneAPI Fortran 和 Visual Studio 的 x64 C++ 构建工具。编译与运行数值求解器不需要 Python。若希望执行全部测试，请在配置 CMake **之前**让 Python 3.9+ 可用。

```powershell
.\src\build.cmd Release
New-Item -ItemType Directory -Force -Path results\fig17 | Out-Null
.\build\Release\figure17.exe results\fig17 src\fig17.nml
```

`build.cmd` 在本地启用 Intel 和 MSVC 环境，调用 CMake、NMake 和 CTest。Debug 版本可用 `.\src\build.cmd Debug` 构建并做数组越界检查。若 Intel 未安装在默认位置，可先进入配置好的 oneAPI x64 命令行。编译时与 DPC++ 或 UMF 有关的提示不涉及本 CPU 求解器。

第一个参数是**已存在的输出目录**，第二个参数是实验配置。重跑会覆盖该目录中同名的数值文件。换参数请换输出目录并重新绘图。省略配置文件使用低频初始设置，复现下表要显式传入 `src/fig17.nml`。

### 绘图和离线演示

已有 NumPy 与 Matplotlib 时可以跳过安装。生成 HTML 后可直接用浏览器打开，无需服务器或联网。

```powershell
python -m pip install -r requirements.txt
python src/render.py results/fig17
python src/demo.py results/fig17 demo/figure17.html
```

- `results/fig17/figure17.png` 为两行四列高清图，`preview.png` 为缩小版。
- `density.png` 展示逐帧变异系数、空子格数量及首末帧计数分布。直方图采用对数纵轴，原始频数在 `histogram.csv` 中。
- `demo/figure17.html` 默认停在末帧。点击“从头播放”回到第 1 帧，可拖动时间轴、切换速度或选中“标记空子格”。只有显示坐标量化至每分量 12 位，统计来自原始双精度坐标。

### 其他平台

以下是面向 GNU Fortran 的 CMake 命令。本次实测平台是 Windows + Intel ifx，未验证 GNU 构建。

```sh
FC=gfortran cmake -S src -B build/gnu -DCMAKE_BUILD_TYPE=Release
cmake --build build/gnu
ctest --test-dir build/gnu --output-on-failure
mkdir -p results/fig17
./build/gnu/figure17 results/fig17 src/fig17.nml
```

## 实验设置和对应源码

| 文件 | 用途 |
|---|---|
| [mac_grid.f90](src/mac_grid.f90) | 单位方形，常密度 1。面心速度、单元中心压力。静止自由滑移壁面的法向速度为零。用零均值共轭梯度求解 Neumann 压力系统，按内部面装配差分，角、边、内部的对角系数为 2、3、4。 |
| [transport.f90](src/transport.f90) | 每步冻结速度场，用 RK3 反向追踪两个交错速度分量，双线性读取上一步面速度。粒子正向 RK3 的三个阶段都重新取速。三阶指冻结场的轨迹积分，不代表整个分步求解器三阶。 |
| [euler_step.f90](src/euler_step.f90) | 对流后在面中心加子步中点时刻的外力，再做压力投影。按前后速度场的最大分量和限制 CFL。超限或越界时减小子步后重算，未接受的步骤不改变任一组。 |
| [field_sampling.f90](src/field_sampling.f90) | 双线性组分别考虑半格偏移。Curl-Flow 组由左下角零值起沿左边界累加 +hu，再逐行累加 −hv，按论文式（5）至（8）恢复顶点流函数。用 3 × 3 二次 B 样条的解析导数求 (∂ψ/∂y, −∂ψ/∂x)。 |
| [blue_noise.f90](src/blue_noise.f90) | 用固定种子 1701 和活跃列表泊松盘采样覆盖单位方形，再无放回选取固定数量的粒子。两组从同一份坐标复制，不重播种、不反馈到网格。 |
| [figure17.f90](src/figure17.f90) | 读取 namelist，令第 1 帧为初态。每帧间隔 1/24，至少 2 子步，CFL 上限 0.5，输出到第 150 帧，终止时刻为 149/24。 |

### 四壁奇延拓的适用范围

先检查扫描误差和整圈壁面流函数是否接近同一常数，再将边界舍入级偏差归零。在每条墙外补一层反号值，角外节点反射两次恢复正号。墙上居中二次 B 样条的法向权重为 (1/8, 3/4, 1/8)，内外项抵消，墙面流函数处处为零。这样论文式（13）的加性修正量在本例为零。该简化只用于本例的封闭、轴对齐方形，不处理斜壁、曲面、开口或内部障碍物。

### 两份外力参数

论文给出中心向上力、平滑随机力及蓝噪声初态，未给出能唯一确定原始轨迹的全部参数。26,053 是依据论文首帧图像估计的数量，实际坐标独立生成。两份配置均从静止启动，中心向上加速度为峰值 1、标准差 0.10 的高斯函数。另叠加 8 个方向垂直于各自波向量的余弦模式，参数按 (kx, ky) 成对排列。相位、周期和传播方向由种子 446 确定。

| 配置 | 随机加速度 RMS | 周期范围 | 末帧空子格，双线性 / Curl-Flow |
|---|---:|---:|---:|
| [initial.nml](src/initial.nml) 首轮低频试算 | 0.30 | 1–3 | 1 / 0 |
| [fig17.nml](src/fig17.nml) 图 17 展示例 | 3.00 | 12–36 | 147 / 1 |

展示例取自 62 组探索中的短波长、缓慢变化组合，目的是展示论文描述的聚团差异。两组使用完全相同的外力，未按粒子组调参。外力参数经过探索，不能把个别极值当作独立预测或声称与论文逐点一致。首轮配置可用同一条求解命令改为 `results/initial src/initial.nml`，先创建相应目录。

## 如何核对结果

按图 18 的方法把每个 MAC 单元再分成 3 × 3 个子格，共 3,600 个等面积子格。CV 为包括空格在内的粒子计数总体标准差除以均值。下表来自本机对展示配置的实测，每项左边为双线性，右边为 Curl-Flow。

| 帧 | CV | 空子格 | 单格最大粒子数 |
|---:|---:|---:|---:|
| 1 | 0.163 / 0.163 | 0 / 0 | 11 / 11 |
| 50 | 0.620 / 0.306 | 37 / 0 | 64 / 17 |
| 100 | 0.981 / 0.335 | 127 / 3 | 153 / 17 |
| 150 | 1.058 / 0.344 | 147 / 1 | 124 / 18 |

论文报告双线性组末帧空子格 137 个，单格最多 149 个粒子。此次复现了两组分布的趋势，极值存在差异。展示例共接受 444 个子步，最大投影后绝对离散散度约 5.0 × 10⁻¹¹，未发生越界回退。连续场逐点无散不保证有限时间步的轨迹积分精确保面积。

### 复核命令

```powershell
ctest --test-dir build/Release --output-on-failure
python tests/study.py build/Release/figure17.exe results/study
```

5 个 Fortran 测试检查压力修正、B 样条/奇延拓、蓝噪声、RK3 和受力推进。找到 Python 后再运行 2 个标准库测试，分别验证抽帧输出和图 17 全尺寸运行。后者独立重读 150 帧坐标，复核计数、时间和误差。

`study.py` 在临时目录重跑 446–451 六个外力种子，每个种子各跑两次，分别取每帧至少 2 子步且 CFL ≤ 0.5、至少 4 子步且 CFL ≤ 0.25。汇总在 `validation.csv`。本机 12 次末帧空子格范围为双线性 142–261、Curl-Flow 0–5。加上 `--explore` 会额外重跑 62 组探索，输出 `exploration.csv`。不同浮点实现和时步会影响具体轨迹。

### 数据和文件大小

- `settings.nml` 为实际参数，`steps.csv` 逐子步记录 CFL、CG 迭代、散度、面速度恢复误差、边界误差和重试数。遇到异常时求解器会报错停止。
- `frames.csv` 记录时间、粒子数、网格动能、是否保存坐标以及两组密度统计。
- `positions.bin` 为无记录头的本机字节序 real64 流，Fortran 数组顺序是 (坐标分量, 粒子, 组, 已保存帧)。双线性在前，Curl-Flow 在后。完整轨迹约 119 MiB，改为 `save_all=.false.` 只保存展示帧坐标，仍输出逐帧统计，但不能生成完整演示。
- GitHub 仅包含源码、测试、配置和运行说明。构建目录、结果、演示、报告和独立提交的 AI 日志及历史文件保留在本地。

## 工具和依赖

| 名称与来源 | 用途 |
|---|---|
| [Intel oneAPI Fortran](https://www.intel.com/oneapi)、[Visual Studio 构建工具](https://visualstudio.microsoft.com/)、[CMake/CTest](https://cmake.org/) | 本机 ifx 2026.1.1、VS 2026 和 CMake 4.4.0 编译、链接和运行测试。核心数值方法只用 Fortran 及其内置模块。 |
| [Python](https://www.python.org/) | 本机 3.13.9，标准库负责独立回读验证、批量调用和离线演示封装。 |
| [NumPy](https://numpy.org/)、[Matplotlib](https://matplotlib.org/) | 本机 2.3.5、3.10.6，仅读取已生成的数值结果、复核统计及绘图。无中文字体时绘图自动改用英文。 |
