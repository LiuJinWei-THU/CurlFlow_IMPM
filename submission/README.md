# Curl-Flow 图 9 与图 17 复现 · 二维不可压 Euler 流

本项目提供两个独立的 Fortran 入口。图 9 比较固定圆盘绕流中的三种粒子追踪方法。图 17 保留原来的动态流、蓝噪声粒子和密度统计。两者共用编译命令，结果目录分开。

## 图 9 运行方法

在仓库根目录进入 `submission` 后运行以下 PowerShell 命令。Windows 需要 CMake 3.22+、Intel oneAPI Fortran 及 Visual Studio x64 C++ 构建工具。绘图与 VTP 导出需要 Python、NumPy、Matplotlib，已有依赖时可跳过安装。

```powershell
.\src\build.cmd Release
New-Item -ItemType Directory -Force -Path results\fig9 | Out-Null
.\build\Release\figure9.exe results\fig9 src\fig9.nml
python -m pip install -r requirements.txt
python src/render9.py results/fig9
python src/render9.py results/fig9 --full
python tests/test_render9.py
```

首个参数必须是已存在的目录。第二个参数可省略，程序内置与 [fig9.nml](src/fig9.nml) 相同的默认值。重跑会覆盖同名文件。修改参数请换一个结果目录，求解后重新绘图。

### 图 9 的对照条件

依据 Chang 等人的 [Curl-Flow（2022）](https://doi.org/10.1145/3550454.3555498) 第 3 节、第 4.2 节、图 9 及第 6.1 节。论文使用固定的二维绕流场，图注给出 30 × 15 的分辨率，未给出完整的几何、初值和时间参数。以下为本项目的复现设置。

- 通道宽 1，高 2，横向 15 格、纵向 30 格，格长 h = 1/15。静止圆盘居中，半径 0.30。按论文内嵌图估计圆盘直径约占通道宽度的 60%。左右为自由滑移壁，底、顶边均指定向上的竖直速度 U = 1。
- [disk_grid.f90](src/disk_grid.f90) 以顶点有符号距离的线性零点构造 34 条壁面线段。面开口率同时用于压力系数和净通量。对均匀来流做一次压力投影，保留修正后的面速度供三组共用。压力求解器迭代至通量残差满足容差后停止，后续只推进粒子。一次投影保证离散通量平衡，未做动态欧拉场的稳态收敛检验。
- [figure9.f90](src/figure9.f90) 在 y = 0.3h 同时释放 50 个粒子，横坐标为 (k + 0.5)/50，k 从 0 到 49。[disk_trace.f90](src/disk_trace.f90) 用相同的 RK3 和 Δt = 0.02h/U 推进，检查每次试算起点到终点的线段与离散壁面的交点。到达出口即停止，最长跟踪 4H/U。图中每隔 1.5h/U 标记一次位置。

| 组别 | 速度插值 | 碰壁策略 |
|---|---|---|
| (a) | [disk_direct.f90](src/disk_direct.f90) 分别对交错的 u、v 做双线性插值 | 停在第一次碰壁点 |
| (b) | 共用 (a) 的同一份补样速度 | 把试算终点投至最近壁面点，继续追踪 |
| (c) | [disk_curl.f90](src/disk_curl.f90) 用修正后的流函数求旋转梯度 | 不做位置投回。若发生数值穿墙则记录并终止该条轨迹 |

(a)、(b) 只对全部封闭的面补值。沿最近壁面点的外法向向流体侧取 0.5h，按有效样点归一化双线性插值，再去掉法向速度。若某分量无可用样点则取 1h。保留部分开放面的原投影速度。

(c) 按式（11）逐行累积开放通量，同时检查未扫描方向的速度和固体节点处的流函数偏差。左壁取 0，右壁取 −1，圆盘常数由扫描得到，默认约为 −0.5。固体内节点保留在原位并赋该常数。两侧绕各自常数做奇延拓，进出口线性延拓。粒子 P 和最近壁面点 C 各自使用九点模板，复用 [field_sampling.f90](src/field_sampling.f90) 的二次 B 样条权重。式（13）在一格内加上 (1−r)²(1+2r)[ψg−ψB(C)]，r = d/h。解析求导包括修正权重和最近点映射的导数。折线顶点处最近点映射可能不可微。

### 图 9 输出和复核

- `figure9.png` 与 `preview.png` 按论文图框裁去部分边缘，`--full` 另存 `figure9_full.png` 与 `preview_full.png`。数值文件始终覆盖完整轨迹。
- 在 ParaView 打开 `paraview/Obstacle.vtp` 和任一组的 `BilinearHalt.vtp`、`BilinearPush.vtp` 或 `CurlFlow.vtp`，点击 **Apply**。每个粒子对应一条折线，单元数据为 ParticleId，点数据为 Time 和 Event。文件展示完整路径。
- `settings.nml` 和 `settings.csv` 记录参数，`segments.csv` 记录离散壁面，`projection.csv` 记录压力迭代、投影前后净流量除以 h² 的最大绝对值、速度恢复误差与壁面流函数。默认投影后的残差约为 2.33 × 10⁻¹²。
- `trajectories.csv` 每行记录组别、粒子编号、步数、时间、位置与事件编号。0 为正常，1 为撞停，2 为投回，3 为到达出口，4 为超时。`summary.csv` 中 hit_particles 统计不同的撞壁粒子，contacts 统计触壁步数。同一粒子在连续多步被投回会重复计数。
- gap_h 为 y = 0.9H 处中心线左右最近两条轨迹的水平间距除以 h。max_psi_drift 为 (c) 所有轨迹相对各自初值的最大流函数绝对漂移。无双侧过线粒子时或指标不适用时记为 −1。

本机默认算例三组通过出口的粒子数依次为 46、50、50，撞壁粒子数为 4、4、0。把配置文件中的 `dt_h` 改为 0.01 和 0.005，保持其余参数不变，可复核以下步长敏感性。

| Δt U/h | (a) gap_h | (b) gap_h | (c) gap_h | (b) 投回步数 | (c) 最大流函数漂移 |
|---:|---:|---:|---:|---:|---:|
| 0.020 | 1.54343 | 1.07487 | 0.31673 | 238 | 2.71 × 10⁻⁴ |
| 0.010 | 1.54339 | 1.09661 | 0.30819 | 440 | 1.54 × 10⁻⁴ |
| 0.005 | 1.54340 | 1.10000 | 0.30798 | 868 | 4.95 × 10⁻⁵ |

用本例入口中央两个粒子的初始流函数值，在下游截面上二分查找相同流函数值，得到间距 0.30891h。可运行 `.\build\Release\test_disk_trace.exe` 核对。论文原图相应位置估读约为 1.54h、1.09h、0.21h。本例重现了三组的差异，(c) 的间隙仍大于读图估计。读图值仅供比较，测试使用实际轨迹和本例流函数检查一致性。

## 图 17 动态流

Fortran 求解器在一张 20 × 20 的 MAC 网格上生成动态流场，推进两组各 26,053 个被动示踪粒子。两组共用初始位置、投影后的面速度、时间步和三阶 Runge–Kutta 公式。唯一的组间差别是粒子查询速度的方法。一组分别对交错面速度做双线性插值，另一组用顶点流函数的二次 B 样条求旋度。

目标来自同一论文的第 3、4 和 6.1 节。图 17 展示粒子分布，图 18 用细分子格计数。流场、初始粒子和轨迹都由本项目生成。无需作者代码、论文图片或 MPM 求解器。

### 在 Windows 上运行图 17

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

### 用 ParaView 播放粒子和查看密度

若已生成结果，在 ParaView 里选择 **File → Load State**，加载 `results/fig17/paraview/figure17.pvsm`。左侧为双线性组，右侧为 Curl-Flow 组，点击播放即可同步查看。两个视图保留相同的单位正方形坐标。若移动了整个目录，可在加载状态时将数据目录指定为新的 `paraview` 文件夹，或在新位置重新导出。

在 `submission` 下用 ParaView 自带的 `pvpython` 运行以下命令。按本机安装位置修改第一行，普通 Python 环境无需额外安装 VTK。

```powershell
$pv = 'D:\Program Files\ParaView 6.1.1\bin\pvpython.exe'
& $pv --disable-registry src/export_paraview.py results/fig17
& $pv --disable-registry tests/test_paraview.py results/fig17
```

导出只读取 `frames.csv` 和 `positions.bin`，不运行求解器。重跑后同名文件会被覆盖。可选 `--data-only` 只生成数据，跳过状态文件，此时也跳过依赖状态文件的上述测试。也可直接用 **File → Open** 选择一个 `.pvd` 文件并点击 **Apply**。

| 文件 | 在 ParaView 中查看 |
|---|---|
| `Bilinear.pvd`、`CurlFlow.pvd` | 各自引用每帧 `.vtu`。选择 Points，点大小建议 2–3。ParticleId 从 1 开始，同一编号对应相同的初始粒子。SubcellCount 为该粒子所在子格的粒子数。 |
| `Density.pvd` | 每帧 `.vti` 是 60 × 60 的统计网格。选择 Surface，在 Cell Data 里切换 BilinearCount 和 CurlFlowCount。两组比较时使用相同色标范围。状态文件里该网格初始隐藏，查看时先隐藏当前视图的粒子。 |

时间使用每个保存帧的实际模拟时间。完整配置导出 150 个时刻，约 160 MiB。只需四个展示帧时，可在求解前将 `save_all` 设为 `.false.`。复制数据时需将三个 PVD 和相对路径下的 `data/` 一起保留。此处显示的是被动示踪粒子与子格计数，现有轨迹文件不包含 MAC 压力和速度场。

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

CTest 同时覆盖两个算例。图 17 保留 5 个 Fortran 测试，检查压力修正、B 样条和奇延拓、蓝噪声、RK3 和受力推进。图 9 增加 4 个 Fortran 测试，检查切割通量、近壁补样、式（13）导数和轨迹。找到 Python 后再运行 3 个标准库测试，核对图 9 的 150 条轨迹、图 17 的抽帧输出和完整 150 帧坐标。绘图测试另行运行。

`study.py` 在临时目录重跑 446–451 六个外力种子，每个种子各跑两次，分别取每帧至少 2 子步且 CFL ≤ 0.5、至少 4 子步且 CFL ≤ 0.25。汇总在 `validation.csv`。本机 12 次末帧空子格范围为双线性 142–261、Curl-Flow 0–5。加上 `--explore` 会额外重跑 62 组探索，输出 `exploration.csv`。不同浮点实现和时步会影响具体轨迹。

### 数据和文件大小

- `settings.nml` 为实际参数，`steps.csv` 逐子步记录 CFL、CG 迭代、散度、面速度恢复误差、边界误差和重试数。遇到异常时求解器会报错停止。
- `frames.csv` 记录时间、粒子数、网格动能、是否保存坐标以及两组密度统计。
- `positions.bin` 为无记录头的本机字节序 real64 流，Fortran 数组顺序是 (坐标分量, 粒子, 组, 已保存帧)。双线性在前，Curl-Flow 在后。完整轨迹约 119 MiB，改为 `save_all=.false.` 只保存展示帧坐标，仍输出逐帧统计，但不能生成完整演示。
- GitHub 仅包含源码、测试、配置和运行说明。构建目录、结果、演示、报告和独立提交的 AI 日志及历史文件保留在本地。

## 图 9 与图 17 的工具和依赖

| 名称与来源 | 用途 |
|---|---|
| [Intel oneAPI Fortran](https://www.intel.com/oneapi)、[Visual Studio 构建工具](https://visualstudio.microsoft.com/)、[CMake/CTest](https://cmake.org/) | 本机 ifx 2026.1.1、VS 2026 和 CMake 4.4.0 编译、链接和运行测试。核心数值方法只用 Fortran 及其内置模块。 |
| [Python](https://www.python.org/) | 本机 3.13.9，标准库负责独立回读验证、批量调用和离线演示封装。 |
| [NumPy](https://numpy.org/)、[Matplotlib](https://matplotlib.org/) | 本机 2.3.5、3.10.6，仅读取已生成的数值结果、复核统计及绘图。无中文字体时绘图自动改用英文。 |
| [ParaView](https://www.paraview.org/) 和 [VTK](https://vtk.org/)（可选） | 本机 ParaView 6.1.1 的 pvpython 包含 Python 3.12.7、NumPy 1.26.4、VTK 9.6.2。用于导出 VTK XML 数据、保存视图和回读验证。 |

## IMPM 顶盖驱动方腔的冻结帧诊断

在 `submission` 下运行。需另备已有的 MPM3D-F90 可执行文件，支持 `IMPM_CAVITY_LID` 和 `IMPM_DIAGNOSTIC_STEPS`，输出四阶段节点速度及更新前后的物质点坐标（小端 int32、real64 无记录头的流格式）。下面的第一条运行命令采用本地项目的路径，可按实际位置修改。GitHub 只提供这一实验的驱动、离线分析、测试及说明。已有完整诊断文件时可直接从离线分析开始。独立测试无需求解器。

```powershell
python -m pip install -r requirements-cavity.txt
python -B src/cavity_case.py ../MPMsolver/channel_2d/build/mpm3d-f90.exe results/cavity_re100
python -B src/cavity_frozen.py results/cavity_re100
python -B src/cavity_plot.py results/cavity_re100
python -B tests/test_cavity_frozen.py -v
```

- 首次运行请指定新的结果目录。驱动生成输入并启动原程序，保留其物质点推进和压力算法。方腔边长 1 m、顶盖速度 1 m/s、密度 1000 kg/m³、动力黏度 10 Pa·s，Re = 100。网格 32 × 1 × 32，共 4096 个物质点，时间步 1/512 s。两顶角节点静止。只用第 5120 步施加完壁速的瞬时场，早期帧用于检查帧间变化。
- A 直接对中面节点速度作双线性插值，并用原程序保存的末步坐标回放核对。B、C0、C1 共用按边端点平均并做过一次离线 MAC 投影的面速度。B 分量双线性插值，切向虚拟值取两倍壁速减内侧值。C0 对奇延拓的节点流函数作二次 B 样条重构，取旋转梯度。C1 在一格内修正流函数斜率，先侧壁再底壁与顶盖，含角区交叉项。
- 顶盖共同参照速度为 g = r²(3 − 2r) m/s，r = min(x/h, (1 − x)/h, 1)。A、B 原始过渡为 r。另输出 A_matched、B_matched，分别在一格和半格内线性衰减水平补偿 g − r，供相同顶角速度下复核。
- `run.json` 和 `projection.json` 保存算例、程序及快照校验信息和投影检查，`snapshots.csv` 保存时间及帧间变化。`metrics.csv` 中 div_rms 是全域面积加权散度，particle_div_rms 是 4096 个物质点位置的等权散度。lid_rms、lid_flat_rms、lid_linear_rms 分别对照平滑目标、顶盖匀速段和线性过渡。fixed_max 是三面静壁最大切向误差，normal_max 是四壁最大法向误差。
- `rings.csv` 给出五个被动微团在多种描边点数和步长下的末态面积变化率及采样峰值，单位为 %。主结果取 4096 个边界点、2048 个 RK3 子步、1 s、129 个采样时刻。`curves.npz` 保存剖面、面积历程及末态多边形。`comparison.png` 和 `patches.png` 分别显示速度与面积曲线、微团形状。全部离线数据只在本地生成。

方腔诊断使用 [NumPy](https://numpy.org/) 计算投影与统计，[Numba](https://numba.pydata.org/) 加速离线插值与示踪，[Matplotlib](https://matplotlib.org/) 绘图。本机分别为 2.3.5、0.62.1、3.10.6。
