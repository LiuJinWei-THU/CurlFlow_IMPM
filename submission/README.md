# Curl-Flow 图 9、17 和 19 复现 · 二维不可压 Euler 流

三个 Fortran 入口共用编译命令。图 9 使用冻结的圆盘绕流场，图 17 求解有外力的封闭方腔流，图 19 在恒定水平来流下计算圆盘和双锯齿绕流，包含被动示踪与 FLIP 两种输运方式。

## 图 19 · 动态风洞中的圆盘和双锯齿绕流

### 复现实验与输出位置

依据 Chang 等人的 [Curl-Flow](https://doi.org/10.1145/3550454.3555498) 第 3、4.2.3、6.1 节和图 19。每行从左向右依次为 60 × 20 双线性、60 × 20 Curl-Flow、180 × 60 双线性、180 × 60 Curl-Flow。程序一次运行同一网格上的两组粒子。

| 论文行号 | 粒子 | 障碍物 | 输入 | 输出目录 |
|---|---|---|---|---|
| 1 | 被动 | 圆盘 | [fig19.nml](src/fig19.nml) | `results/fig19` |
| 2 | 被动 | 双锯齿 | [fig19_jagged.nml](src/fig19_jagged.nml) | `results/fig19/jagged` |
| 3 | FLIP | 圆盘 | [fig19_flip_disk.nml](src/fig19_flip_disk.nml) | `results/fig19/flip_disk` |
| 4 | FLIP | 双锯齿 | [fig19_flip_jagged.nml](src/fig19_flip_jagged.nml) | `results/fig19/flip_jagged` |

在 `submission` 下用 PowerShell 运行。Windows 构建需要 CMake 3.22+、Intel oneAPI Fortran 和 Visual Studio x64 C++ 构建工具。计算只需 Fortran，绘图和完整数据核查另用 Python。四行默认原始粒子文件合计约 2.46 GB，含视频建议预留 4 GB 以上。脚本重写指定目录内的同名输出。若只需补齐已有的圆盘被动算例，去掉循环列表中的第一项即可。

```powershell
.\src\build.cmd Release
if ($LASTEXITCODE) { throw 'Build or tests failed' }
python -m pip install -r requirements-fig19.txt
$root = 'results/fig19'
foreach ($item in 'disk','jagged','flip_disk','flip_jagged') {
    $dir = if ($item -eq 'disk') { $root } else { "$root/$item" }
    $cfg = if ($item -eq 'disk') { 'src/fig19.nml' } else { "src/fig19_$item.nml" }
    foreach ($ny in 20,60) {
        $mesh = if ($ny -eq 20) { 'coarse' } else { 'fine' }
        New-Item -ItemType Directory -Force -Path "$dir/$mesh" | Out-Null
        .\build\Release\figure19.exe "$dir/$mesh" $cfg $ny
        if ($LASTEXITCODE) { throw "Simulation failed in $dir/$mesh" }
    }
    python src/render19.py $dir
    if ($LASTEXITCODE) { throw "Rendering failed in $dir" }
}
python src/render19_full.py $root
python tests/test_render19.py
python tests/check_figure19.py $root
```

仅重跑第二行时，可以把循环列表改为 `'jagged'`，并仅执行循环内的分组渲染。总览渲染和全量数据核查需要四行数据齐全。单个算例的命令例如 `.\build\Release\figure19.exe results/fig19/jagged/fine src/fig19_jagged.nml 60`，第三个参数覆盖配置内的 `ny`，流向格数为 `nx = 3 ny`。旧版只含圆盘的首行数据也可直接读取。

- 每行目录中的 `figure19.png` 和 `figure19.mp4` 显示完整风洞。上粗下细，左侧双线性，右侧 Curl-Flow，深色点为撞停粒子。`figure19_row.png` 是论文顺序的横排四联图，`summary.csv` 记录所选帧四组统计。
- 根输出目录中的 `figure19_full.png` 是 3840 × 2160 的四行四列快照，`figure19_full.mp4` 为同步动画，`summary_all.csv` 列出 16 个面板的统计。总览用相同的 2H × H 窗口，圆盘和锯齿分别从 x/H ≈ 0.29 和 0.50 开始。不同网格的 FLIP 粒子密度不同，粗网格显示点适当放大。同档网格的两种方法使用相同点径，未平滑或补画缺粒区域。
- 动画以 1920 × 1080、24 fps、H.264 编码，输出 361 个计算帧后停留 1 秒。两个绘图入口都支持 `--fps 12 --hold 2` 调慢播放，`--still-only --frame 181` 仅重写静帧和对应统计。默认静帧为第 361 帧。
- 如需更小的 PPT 视频，以下命令为分组图保留 720p，总览保留 1080p。`-n` 会跳过已有目标文件。需要重做时请另选文件名。

```powershell
$ff = python -c "import imageio_ffmpeg; print(imageio_ffmpeg.get_ffmpeg_exe())"
foreach ($dir in 'results/fig19','results/fig19/jagged','results/fig19/flip_disk','results/fig19/flip_jagged') {
    & $ff -nostdin -i "$dir/figure19.mp4" -vf "scale=1280:720:flags=lanczos" -c:v libx264 -preset medium -crf 20 -maxrate 12M -bufsize 18M -pix_fmt yuv420p -movflags +faststart -an -n "$dir/figure19_presentation.mp4"
}
& $ff -nostdin -i results/fig19/figure19_full.mp4 -vf "scale=1920:1080:flags=lanczos" -c:v libx264 -preset medium -crf 23 -maxrate 17M -bufsize 23M -pix_fmt yuv420p -movflags +faststart -an -n results/fig19/figure19_full_presentation.mp4
```

### 几何与边界条件

论文给出两种障碍、两档分辨率、插值对照、动态水平过流及碰壁停留规则。障碍物的位置和尺寸按原图比例估读。计算时长、速度量级、端部条件、采样参数及 FLIP 传递权重是本次复现选取的数值设置。

1. 风洞为 [0, 3] × [0, 1]，H = 1，左右端给定水平速度 U = 1，上下壁和静止障碍不可穿透、自由滑移。初始水平匀速，不叠加外力或入口扰动。圆盘中心 (0.63, 0.42)，半径 0.30。
2. [jagged_geometry.f90](src/jagged_geometry.f90) 在通道中部放置两条各含三个 V 形齿的折带。上条上缘的七个顶点由 xₖ = 0.924 + 0.179k，yₖ = 0.842 − 0.28(k mod 2) 给出，k = 0…6。下缘竖直下移 0.14，整条再向下平移 0.30 得第二条。各端以竖直边闭合。这里的宽度和间隙按竖直方向定义。
3. [disk_grid.f90](src/disk_grid.f90) 在网格节点采样有符号距离，沿网格边线性求零点，得到开放面比例和单元内切割线段。两档网格由同一解析几何离散，分别得到 208、668 段锯齿边。最近点、碰撞、绘图均使用同一套切割折线。按流体所在侧确定法向，端点用相邻边的外法向角平分线判别内外。一个时间步跨过齿尖时，即使终点回到流体内也检测首次交点。

### 离散求解与粒子输运

- **压力投影**。初始场和每个流体子步各做一次切割单元投影。在 [tunnel_flow.f90](src/tunnel_flow.f90) 中以开口率加权通量和系数，右端随流场重建。左下角压力固定为零，几何不动时复用带状 Cholesky 分解。未知量是 Δt p/(ρh)，部分开口面用完整压力差修正速度。
- **轨迹插值**。双线性组先对固体内缺失的 MAC 面样本作自由滑移外推。Curl-Flow 组取下壁 ψ = 0，向上逐列累积开放面通量，上壁 ψ = UH。上下两条固壁各有自己的常数 ψ₁、ψ₂，中间通道流量为 ψ₁ − ψ₂。每个子步在 x/H = 1 截面独立核对该差值与开口通量。对二次 B 样条插值，在距壁 h 内按式（13）加上最近壁面常数与最近点插值之差乘以平滑权重，解析求旋转梯度。最近点在齿尖附近可能切换，有限步长下仍有撞停。
- **被动粒子**。同一网格的两组共享一个动态欧拉场。用双线性插值、RK3 半拉格朗日回溯更新面速度。面心位于固体内且面部分开放时，从开放段中点回溯并把位移用于原 MAC 采样点。回溯弦碰壁时截到首个交点。默认种子 190217，密度每单位面积 22,500 粒子，在通道及长 UT 的上游延伸区一次生成蓝噪声。圆盘用解析圆排除内部点。锯齿因凹角可向两侧切割，初始布点取两档离散多边形的共同流体区，以保证两档粒子完全一致。上游点按 −x/U 到达入口，推进本步余下时间。比较时保持总时长和种子不变。
- **FLIP 粒子**。初始区和来流区均按每格 8 个分层抖动样本播种，剔除离散固体内的点。两组速度场独立演化。初始粒子速度双线性采自初始投影场，入口粒子携带 (U,0)。[flip_transfer.f90](src/flip_transfer.f90) 将活动粒子携带速度按双线性权重分配到各自的 MAC 面，归一化得到投影前速度。无权重面以及邻接空流体单元的开放内面回退到上一步的半拉格朗日对流。施加边界、投影后，再用双线性插值把网格速度增量加到粒子速度上，不混入 PIC。Curl-Flow 仅改变轨迹采样。两组使用完全相同的 P2G 和 G2P 规则，速度与位置可因反馈而逐步分化。
- **时间与碰壁**。输出间隔 0.025，tU/H 从 0 至 9。按旧场最大 MAC 速度分量限制 Δt max(|u|, |v|)/h ≤ 0.50，FLIP 配对取两组的最大值，在每帧剩余时间上均分子步。所有粒子以三阶 Runge–Kutta 推进，碰壁即停在首次接触点，停留粒子不再参与传递。右端流出后移除。通道内部不补种、不调整位置。

### 原始数据与复核

`coarse` 和 `fine` 各保存 `settings.nml`、`settings.csv`、`segments.csv` 及以下文件。双锯齿以 `body=1,2` 表示上下两条边界，`cx,cy,radius` 仅在圆盘算例中使用。

- `steps.csv` 第 0 步是初始投影。被动粒子共用一个文件，FLIP 分别用 `steps.csv` 和 `steps_c.csv` 记录双线性组与 Curl-Flow 组。`div_after` 为单元开口净通量绝对值除以 h² 的最大值，`backsolves` 含同一次投影的残差改进回代。`velocity_change` 只统计有效面，`wake_vorticity_rms` 取下游内节点涡量均方根，`flux_error` 核对每个竖直截面的流量。锯齿的 `wall_psi,lower_psi,gap_flux` 分别为上下固体流函数和中间流道流量。FLIP 另记录参与传递的粒子数、空单元数、回退面数、峰值粒子速度和平均单位质量动能。
- `frames.csv` 每组满足累计释放 = 活动 + 累计撞停 + 累计出流。`b` 表示双线性，`c` 表示 Curl-Flow。下游统计区覆盖全高，圆盘取 1 ≤ x/H ≤ 3，双锯齿取 2 ≤ x/H ≤ 3。被动粒子固定每 H 分 60 格，FLIP 按本档 MAC 尺度统计，每格初始约 8 个点。空格率是没有活动粒子的格数占比，衡量采样空隙。不同区域、播种密度与箱宽下的数值不宜直接比较。
- `positions.bin` 为无头小端 float32 二进制流。每帧先 b 再 c，每组先活动后撞停，逐粒子写入 x、y。各段长度由 `frames.csv` 给出。求解及分箱用双精度。`tests/check_figure19.py` 逐帧独立核对切割几何、粒子收支、撞停点不动、分箱、时步、压力残差及 FLIP 传递。默认结果中，双锯齿被动粒子的双线性粗网格第 179 帧、细网格第 253 帧各有 1 个点因单精度舍入越过分箱线。统计表以原双精度结果为准，所有末帧均一致。

### 本机结果

下表为 tU/H = 9 的末帧。每对数字按双线性 / Curl-Flow 顺序排列。论文没有提供同一时刻的逐粒子参考数据，复现用于比较分布、碰壁和空隙趋势。瞬时涡结构与原图存在差异。

| 粒子与障碍 | 网格 | 子步数 | 累计释放 | 累计撞停 | 下游空格数 | 下游空格率 |
|---|---|---:|---:|---:|---:|---:|
| 被动 · 圆盘 | 60 × 20 | 1,090 | 263,649 | 8,811 / 358 | 915 / 10 | 12.71% / 0.14% |
| 被动 · 圆盘 | 180 × 60 | 3,602 | 263,649 | 3,147 / 62 | 260 / 4 | 3.61% / 0.06% |
| 被动 · 双锯齿 | 60 × 20 | 1,443 | 263,113 | 25,994 / 1,280 | 534 / 5 | 14.83% / 0.14% |
| 被动 · 双锯齿 | 180 × 60 | 4,752 | 263,113 | 10,596 / 497 | 69 / 4 | 1.92% / 0.11% |
| FLIP · 圆盘 | 60 × 20 | 1,440 | 37,500 | 1,347 / 41 | 60 / 0 | 7.50% / 0.00% |
| FLIP · 圆盘 | 180 × 60 | 4,306 | 337,471 | 4,363 / 70 | 62 / 1 | 0.86% / 0.01% |
| FLIP · 双锯齿 | 60 × 20 | 1,797 | 37,468 | 4,736 / 168 | 10 / 0 | 2.50% / 0.00% |
| FLIP · 双锯齿 | 180 × 60 | 6,441 | 336,977 | 28,537 / 487 | 28 / 3 | 0.78% / 0.08% |

全部默认流场投影后的最大离散散度约 3.16 × 10⁻¹²，锯齿中间通量与流函数差的最大偏差小于 1.3 × 10⁻¹⁴。分辨率提高后，双线性组仍有粒子缺失。Curl-Flow 缓解了齿槽与下游的空带。投影残差只检验网格通量平衡，不能据此推断有限时间步的粒子推进严格保面积。

另选目录将 `cfl` 从 0.50 改为 0.25，其他参数不变。圆盘被动组粗、细网格的累计撞停分别为 8,709 / 165 和 3,171 / 22。双锯齿被动组分别为 25,793 / 531 和 10,367 / 218，双锯齿 FLIP 分别为 5,239 / 74 和 29,916 / 229。减小步长同时改变网格对流、粒子推进和 FLIP 反馈，宜比较趋势。

### 圆柱绕流中被动示踪与 FLIP 的同条件对照

上面的原始图 19 各行保留各自的布点参数。若要横向比较第 1、3 行，使用下面的独立目录。从 `submission` 运行，先按前面的步骤编译并安装 `requirements-fig19.txt`。默认运行粗、细两档。`--sensitivity` 在粗网格上额外计算一次更换种子和一次时间步减半。`--jobs` 取 1 至 4，机器负载高时用 1。第一条命令需要一个新目录。

```powershell
python tests/run_paired_disk.py build/Release/figure19.exe results/disk_paired --jobs 2 --sensitivity
python src/paired_disk.py results/disk_paired
python tests/check_paired_disk.py results/disk_paired
foreach ($mesh in 'coarse','fine') {
    python src/render_paired_disk.py "results/disk_paired/$mesh" --movies --compact
}
```

- 同一档网格共用几何、初始投影、入口到达序列、时间步及碰壁规则。`stratified=.true.` 在每个完整单元取 8 个分层抖动点，切割单元剔除固体内的点。`bins_y=0` 用当前网格统计下游覆盖。每帧间隔 0.025，粗、细网格分别用 `fixed_substeps=4` 和 16，CFL 超过 0.5 会终止。默认值 0 保留自适应步长。种子为 190217，另一次为 190218。
- `save_mac=.true.` 在各运行目录输出 `mac.bin`。每帧先写竖直面上的水平速度分量 u(nx+1,ny)，再写水平面上的竖直速度分量 v(nx,ny+1)，均为小端双精度，x 下标变化最快。欧拉组每帧只保存一份共享场，FLIP 组依次保存双线性、Curl-Flow 两份独立场。位置仍按图 19 的原格式保存。
- `summary.csv` 记录撞停数、空格率和 FLIP 每步回退面数。撞停率以截至该帧累计释放数为分母。下游取 1 ≤ x/H ≤ 3，只有活动粒子参与分箱。末帧无粒子的单元仍有网格速度，`empty_speed_*` 统计其中心速率除以来流速度，无空格时留空。`mean_empty` 对初态之后的 360 个输出时刻等权平均。回退面是全通道中缺少传递权重或邻接无点流体格、用半拉格朗日回溯补值的开放内面。
- `wake.csv` 和各档 `series.csv` 使用每个输出时刻已投影的 MAC 面速度。左右、上下两面分别平均得到下游格心速度。计算同一单元的速度向量差，取模平方的空间平均后开方并除以 U。`space_time_rms` 还对初态之后的所有输出时刻平均后再开方。`passive_trace` 为同一共享场的自比较，`flip_trace` 对比两种移点方式。`passive_vs_flip_b/c` 固定双线性或 Curl-Flow 比较求解方法。`seed_*` 在粗网格上仅改变布点种子。这些量是数值解之间的差异，不能用作对精确解的误差。
- `particles.png` 与 `velocity.png` 分别展示末帧点云和横向速度。加 `--movies` 输出同名 1080p 动画（361 帧，24 fps，末帧停留 1 秒），再加 `--compact` 生成 `particles_720p.mp4`。已有原动画时单独使用 `--compact` 即可。所有计算结果与动画只保留在本地。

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

CTest 覆盖三个算例。图 17 有 5 个 Fortran 测试，图 9 有 4 个，图 19 增加双锯齿与 FLIP 传递两项。找到 Python 后再运行 4 个标准库测试，核对图 9 的 150 条轨迹、图 17 的抽帧和完整 150 帧坐标，以及图 19 四行两档网格的短算例。图 19 的绘图和完整数据核查命令见开头。

`study.py` 在临时目录重跑 446–451 六个外力种子，每个种子各跑两次，分别取每帧至少 2 子步且 CFL ≤ 0.5、至少 4 子步且 CFL ≤ 0.25。汇总在 `validation.csv`。本机 12 次末帧空子格范围为双线性 142–261、Curl-Flow 0–5。加上 `--explore` 会额外重跑 62 组探索，输出 `exploration.csv`。不同浮点实现和时步会影响具体轨迹。

### 数据和文件大小

- `settings.nml` 为实际参数，`steps.csv` 逐子步记录 CFL、CG 迭代、散度、面速度恢复误差、边界误差和重试数。遇到异常时求解器会报错停止。
- `frames.csv` 记录时间、粒子数、网格动能、是否保存坐标以及两组密度统计。
- `positions.bin` 为无记录头的本机字节序 real64 流，Fortran 数组顺序是 (坐标分量, 粒子, 组, 已保存帧)。双线性在前，Curl-Flow 在后。完整轨迹约 119 MiB，改为 `save_all=.false.` 只保存展示帧坐标，仍输出逐帧统计，但不能生成完整演示。
- GitHub 仅包含源码、测试、配置和运行说明。构建目录、结果、演示、报告和独立提交的 AI 日志及历史文件保留在本地。

## 图 9、17 和 19 的工具和依赖

| 名称与来源 | 用途 |
|---|---|
| [Intel oneAPI Fortran](https://www.intel.com/oneapi)、[Visual Studio 构建工具](https://visualstudio.microsoft.com/)、[CMake/CTest](https://cmake.org/) | 本机 ifx 2026.1.1、VS 2026 和 CMake 4.4.0 编译、链接和运行测试。核心数值方法只用 Fortran 及其内置模块。 |
| [Python](https://www.python.org/) | 本机 3.13.9，标准库负责独立回读验证、批量调用和离线演示封装。 |
| [Pillow](https://python-pillow.org/)、[imageio-ffmpeg](https://pypi.org/project/imageio-ffmpeg/)、[FFmpeg](https://ffmpeg.org/) | 图 19 由 Pillow 绘制粒子、标注和静帧。优先使用系统 FFmpeg，否则通过 imageio-ffmpeg 获取本地编码器，用 libx264 输出 H.264 视频。 |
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

## 二维溃坝的 IMPM 与 Curl-Flow 动态对照

在 `submission` 目录执行。构建依赖已有的本地 IMPM 版 [MPM3D-F90](https://github.com/xzhang66/MPM3D-F90)，包括新增的 `IncompressibleMPM.f90`、`impm` 与 `newt` 输入支持。上游原版缺少这些扩展。驱动默认读取 `../MPMsolver/MPM3D-F90/src`，也可给构建命令加 `--src 路径`。本库只提供耦合模块和测试，第三方代码仍留在本地。脚本在 `build/dam` 中生成适配副本，校验六处接口并记录源文件校验值，不修改原工程。

```powershell
python -m pip install -r requirements-dam.txt
.\src\dam\build.cmd
python -B src/dam/run.py results/dam_break/h020 --jobs 4
python -B src/dam/diagnostics.py results/dam_break/h020
python -B tests/test_dam.py -v
```

使用单层横向网格，x-z 平面每个初始水格 2×2 个等质量物质点。水柱宽 1.2 m、高 0.6 m。水槽长 3.22 m，向上取整到整格，计算上界 3.6 m，六面自由滑移。密度 1,000 kg/m³，动力黏度 0.00101 Pa·s，重力 9.8 m/s²，粒子球半径 0.63108445h。默认每米 50 格，时间步上限 0.0005 s，沿用原 CFL 及黏性限制，缩短步长对齐每 0.005 s 的输出。每次运行使用新的结果路径，可用 `--n`、`--dt`、`--rate`、`--end` 调节。四组分别求解自己的压力、速度和后续粒子分布，均保留原重力、黏性、压力投影、沙漏阻尼与 3% PIC / 97% FLIP 动量更新。

- `original` 保留原节点形函数的 RK3 取速。两层横向节点对称，等效二维双线性。
- `curl` 在压力投影、阻尼及施加壁速后，将边端点法向速度取平均。用最小二乘恢复共享的 ψ/h，弥合不闭合的边通量，仅用于输运。对相隔两格以内的独立液团拟合相对常数。保持固壁为零等值线，外侧奇延拓。水体支撑区包含 φ<0 或仍有物质点的单元。第一空气层沿可用网格方向作三点二次外推，二阶差分超过两段最大斜率的一半或支撑不足时降阶。第二层使用线性外推。所有阶段对同一组二次 B 样条系数求旋转梯度。
- `linear` 关闭二次外推，保留相同的 B 样条取速。`flux` 在 `curl` 上增加液面通量软约束。用 marching squares 划分单元中心水平集的零线，分段积分原节点速度，拟合样条端点差对应的平均法向速度。增量平方权重为空气 1、水内 9、通量残差 8，壁面系数固定。目标取自离散节点场，存在估计误差。

每组的 `flow.bin` 保存初态和数值帧。对每个输出时刻，存当步投影所用的水平集、压力、投影后节点速度、输运系数、推进前后坐标与携带速度。分析脚本独立重算 RK3 最后一步、湿单元散度和推进后位置处的输运散度。后者用 10⁻⁴h 差分，靠近分片交界时采用同片二阶单侧差分。面积使用初态和每帧推进后的粒子位置重建 φ，对跨界小方格用 16×16 子格积分，按初始重建面积归一化。另取推进前位置抽检，核对原生水平集。波前取距底 h 内最前点加 h/4，并另报按粒子数最多的八连通占据区域计算的前缘。近壁时刻为首次距离右壁不超过 h/2 的输出时刻。

核验与加密命令如下。第一条脚本另编译无改动的本地 IMPM 源码。后续两组短跑采用相同二进制可精确表示的时间步，测试会逐项比较原求解器的历程。未设 `DAM_VERIFY` 时，独立测试不需要本地 MPM3D-F90。加密运行结束后分别对各自的结果目录执行 `diagnostics.py`。

```powershell
.\src\dam\build.cmd --stock
python -B src/dam/run.py build/dam/check --n 25 --end 0.125 --rate 128 --dt 0.0009765625 --modes stock original curl
$env:DAM_VERIFY='build/dam/check'
python -B tests/test_dam.py -v
python -B src/dam/run.py results/dam_break/h040 --n 25 --rate 100 --modes original curl
python -B src/dam/run.py results/dam_break/h020_dt_half --n 50 --rate 100 --dt 0.00025 --modes original curl
python -B src/dam/run.py results/dam_break/h010 --n 100 --rate 80 --end 0.625 --modes original curl
```

本机用 Intel oneAPI ifx、MSVC 与 Python 3.13 构建。依赖 [NumPy](https://numpy.org/) 做数组和独立差分复核，[SciPy](https://scipy.org/) 的 ndimage.label 提取连通水体。求解器不链接数值第三方库。

### 溃坝的微团检验、对照图与动画

以下命令在主算例的 `diagnostics.py` 完成后执行。微团检验对每个输出时刻最后一步的 RK3 位置映射作双向微扰，估算局部面积比，另保存扰动减半和面积积分加密的核对结果。若已有四个网格和时间步目录及本地读点脚本，可执行最后一条命令，将 0 至 0.50 s 内的主体前缘与原论文图 8 人工读点对比。缺少读点时可省去 `--calibration` 参数。

```powershell
$root = 'results/dam_break'
python -B src/dam/audit.py $root --material
python -B src/dam/charts.py $root
python -B src/dam/render_dam.py "$root/h020" "$root/media"
python -B tests/test_dam_media.py "$root/h020" "$root/media"
python -B src/dam/audit.py $root --study h040 h020 h020_dt_half h010 --calibration ../MPMsolver/validate_dam_break.py
```

图表使用 [Matplotlib](https://matplotlib.org/)，动画复用图 19 的 [Pillow](https://python-pillow.org/) 和 [FFmpeg](https://ffmpeg.org/) 输出接口。需要微软雅黑或 Noto Sans CJK SC 等可用中文字体和系统 FFmpeg 或 [imageio-ffmpeg](https://pypi.org/project/imageio-ffmpeg/)。`comparison.mp4` 对照流动和物质点处散度，`divergence.mp4` 对照湿单元和物质点处散度，`full_tank.mp4` 显示全域物质点。前两段为底部约 1.28 m 的窗口，所有统计保留窗口外物质点。两组同一色标，散度在 ±4 s⁻¹ 之外使用端色。输出为 1920×1080、25 fps，初态后按计算帧顺序播放，最后停留一秒。只出静帧时使用 `--still-only`。视频测试解码全部帧，并和五个时刻的快照对比。

## 短槽溃坝后 10 s 晃荡

沿用上节的本地 IMPM、Intel ifx 和 `requirements-dam.txt`，在 `submission` 下运行。几何、黏度和初始布点参照 [Baumgarten 与 Kamrin（2023）第 4.7 节](https://doi.org/10.1002/nme.7217)。本文保留不可压投影和原 Q1 传递。参考文献采用弱可压缩 MPM，不要求本算例复现其压力数值。先为每次计算选择新的结果目录。

```powershell
.\src\dam\build.cmd --slosh
$root = 'results/slosh'
python -B src/dam/slosh_case.py "$root/main"
python -B src/dam/slosh_motion.py "$root/main"
```

- 6 m × 6 m 自由滑移封闭槽，左下角 4 m × 2 m 静水柱。水密度 1,000 kg/m³，动力黏度 0.001 Pa·s，重力取 9.81 m/s²。48 × 48 格，2 × 2 点/格，共 2,048 个等质量点。步长上限 1/512 s，每秒同步保存 64 帧。粒子球半径、PIC/FLIP 和沙漏抑制沿用上节。默认四组并行，用 `--jobs 1` 串行运行。
- A 和 B 采用节点取速，C 和 D 采用带受限二次外推的 Curl-Flow。B 与 D 在每次物理 RK3 更新后、下次映射前进行一次 δ 移点，保持物质点速度、质量与状态值。依照原文式（58）至（64），用单元为长度单位，节点超量是 Q1 形函数加权点面积总和超过节点基函数积分的部分。相对内部节点，直壁和角点容量分别减半和减至四分之一。令 Q 为所有节点超量平方和，位移取 −Q ∇Q / ‖∇Q‖²，分母为所有点的梯度平方和。若为零则跳过。壁面间隙默认 0.05h，只限制向墙内的人工位移，已更近的物质点不会被强推回。主算例不作回溯。
- `motion.bin` 逐子步保存底排单元压力、对应 φ 和最终位置。B、D 另存物理输运后且移点前的位置。`flow.bin` 为同步帧，`slosh_motion.py` 检查每个子步的移点记录、所有同步帧的物理重放、下一步输入的一致性与原生水平集抽检，写入 `checks.csv`。
- 可选复核在独立目录执行。时间步减半用 `--dt 0.0009765625`，空间和时间步同时减半加 `--n 16`。墙面间隙试验用 `--groups B D --gap 0.01` 或 `--groups B D --gap 0.10`。额外的 `--groups B D --backtrack` 仅用于诊断单步过冲。若 Q 增大，就将试探步长减半并重新施加墙边限制，最多减半 12 次，仍不降则保持输运后位置。该检查是本项目增加的敏感性试验。

### 晃荡算例的统计、图表和视频

在上面的 `$root` 下，主试验目录为 `main`。生成另外几个试验时，分别以 `half_dt`、`fine`、`gap01`、`gap10` 表示步长减半、步长与网格间距同时减半，以及两种墙面间隙。`descent`、`descent_half`、`descent_fine` 表示在主分辨率、半时间步和细网格上对 B、D 开启回溯。每个新目录分别运行上节的生成、核查和下面的统计命令。仅运行主试验也可生成图表及视频。

```powershell
python -B tests/test_slosh.py -v
python -B src/dam/slosh_analysis.py "$root/main"
python -B tests/test_slosh_results.py "$root/main"
python -B src/dam/slosh_plots.py $root
python -B src/dam/render_slosh.py "$root/main" "$root/media"
python -B tests/test_slosh_media.py "$root/media"
```

- `summary.csv` 和 `periods.csv` 为全程及分段统计。`Rplus_pct` 是节点超量指标，按 100 √(平均 Q / 初始水体占格面积) 计算，主试验初始面积为 512 格。`close25_pct` 统计最近邻小于初始粒距 1/4 的点。对每帧各组最大的八连通占用区填孔并内缩两格，然后取交集。`empty_pct` 逐帧计算其中无点格比例再取平均。闭合空腔也可能计入。以上指标按每秒 64 帧统计，不含初态。
- `pressure_sd_kPa` 在 6 < t ≤ 10 s 所有组始终浸水的底排单元中心，按各测点减去自身时间均值再取全体均方根。若发生自适应子步，则插值到以步长上限为间隔的等时间序列。`stations.csv` 给出测点横坐标。每组的 `history.csv` 含初态，`pressure.csv` 是各测点表压，`steps.csv` 逐步记录质心与移点，`paths.csv` 按粒子编号累计每个子步的实际人工位移长度。
- `slosh_plots.py` 汇总现有目录为 `sensitivity.csv`，在 `paired.csv` 中另按 A/C、B/D 两两确定内部区域和测点。主算例图表按 10 s、64 Hz 设计。左下角压力尖峰图针对本机 48 × 48 主试验的特定事件，其他构建若没有相同事件，须以自身的 `pressure_events.csv` 为准。
- 动画使用上节的中文字体、Pillow 与 FFmpeg。主算例的 `overview`、`particles`、`correction` 从初态起每两帧取一帧。`pressure` 从第一个同步投影帧起每帧保留。视频均为 1920 × 1080、32 fps，末帧停留一秒，压力以半速播放。可用 `--still-only` 仅输出快照，或用 `--modes particles pressure` 指定种类。动画测试完整解码并对照相应时刻的快照。

## 圆环解析解和九点跨切口取速

在 `submission` 目录执行。使用前述 Intel Fortran 环境。此测试只编译 `dam_curl.f90` 和 `annulus.f90`，无需 MPMsolver。其他平台可用 `python -B src/dam/build.py --annulus --fc gfortran` 编译并运行对应的无扩展名程序。

```powershell
.\src\dam\build.cmd --annulus
New-Item -ItemType Directory -Force results/vof/ring
.\build\dam\annulus\annulus.exe results/vof/ring
python -B tests/test_annulus.py results/vof/ring
```

- 解析水环内、外半径分别为 0.5、1.5 m。取向心通量 Q = 0.1 m²/s。由解析边积分沿生成树恢复流函数，其余边检验闭合。角度跨切口时增加整倍 Q，九点插值前按查询点所在分支减去相应的整倍 Q，再除以 h 交给原 Fortran 取速函数。跨内外圆的模板采用同一解析场延拓，未求解气体压力。
- `ring.csv` 给出 32 × 2048 个等面积采样的速度相对 L2 误差、分片内速度差分散度、换切口误差和跨切口 RK3 检验。相对误差为比值。前缀 `raw` 表示同一套边积分恢复后直接跨切口插值。`circles.csv` 按样条分片拆弧，每段用八点 Gauss 积分求向内通量。`radial.csv` 给出内圆切口附近的径向速度。`crossing.csv` 对应额外叠加 1 rad/s 刚体旋转的独立测试，起点半径 0.85 m、极角 −0.25 rad，0.5 s 内用 512 个 SSP-RK3 步穿过切口。

## 从初始水柱独立输运 VOF

进入 `submission`。沿用短槽算例的 MPMsolver 源码和编译环境。用 Python 3.11–3.13，依赖见 `requirements-vof.txt`。Numba 用于几何通量、连通性和被动样点。下列命令需新的 full、half 和结果子目录，切勿覆盖已有原始轨迹。

```powershell
python -m pip install -r requirements-vof.txt
.\src\dam\build.cmd --slosh
python -B tests/test_vof.py -v
$fields = 'build/dam/vof29'
$vof = 'results/vof'
python -B src/dam/slosh_case.py "$fields/full" --rate 512
python -B src/dam/slosh_case.py "$fields/half" --groups C --dt 0.0009765625 --rate 1024
python -B src/dam/vof_suite.py $fields $vof
```

- `vof_suite.py` 逐项计算。可用 `--only C4` 先跑一个，或另加 `--only C8 C16 traces` 指定其他未运行项目。完整组别见 `CASES`。若已有上节 64 Hz 原始短槽档案，另执行 `python -B src/dam/vof_suite.py $fields $vof --reference results/slosh --audit-only`，逐元素检查同期所有字段并核对 `motion.bin` 与 `steps.dat` 的 SHA-256。缺少任一推进步时拒绝在快照之间插值。
- 组名首字母沿用 A/B/C/D。数字表示每个方向上的 VOF 细分倍数。四组 4 倍记录至 10 s，辅助算例至 4.5 s。连通表取 1.75 至 4.5 s 的每个原始时间步。后缀 z 交换首个扫掠方向，p8 和 p128 改变远空气延拓迭代次数，half 把几何输运 CFL 上限从 0.24 降为 0.12，dt 改用 IMPM 步长减半的独立 C 轨迹。每项均从初始矩形出发。
- 水面积分数初值在 4 m × 2 m 水柱内为 1，外侧为 0。逐步读取相同的 RK 速度场，采用 Youngs 法向、直线分段重建和 [Weymouth 与 Yue 的方向分裂](https://www.sciencedirect.com/science/article/pii/S0021999109006974)。一个子步两次扫掠共用起始时刻的二值颜色，交替首方向。C/D 用样条端点流函数之差给出面通量。A/B 对双线性场直接积分，其离散面散度通常非零，输运区域面积可变。所有组均不重置界面，不回写压力、PIC/FLIP、移点或动量。B/D 的 δ 作用已经体现在后续求解器场内，VOF 不再额外平移。
- 仅利用原来的压力掩码和步初含点格找回已存的两层空气控制点范围。范围内直接采用原系数。范围外由零开始作 32 次 Jacobi 平滑延拓，墙面仍为零并作奇延拓。记录每步输运前依赖额外延拓的水面积。时间戳为步末，粒子取步末位置，φ 取下一步输入，末帧无后继时填 NaN。
- `tracks/*` 各轨迹的 `transport.csv` 记录面散度、面积、目标方格水占比、粒子数和 φ/h。目标方格为 x ∈ [5.5, 5.625)、z ∈ [0.75, 0.875) m。`alpha_*.npz` 按 128 步分块，`vof_replay.Archive.read(k)` 返回初始步 k=0 或第 k 步水面积分数。存档省略 ≤ 1e−18 的水占比，推进和统计仍使用原双精度值。
- `connections.csv` 统计目标格中与顶部相通和隔开的气相占整格比例。相邻 PLIC 单元的气相在共用面上的重叠长度须大于该面长度的 1e−6，气相分数 ≤ 1e−10 的单元视为满水。`pockets.csv` 输出面积 ≥ 1e−4 m² 或与目标格相交的闭合区，编号仅在当前帧有效。形心按气相面积加权单元中心近似。可用 `vof_connect.py` 的 `--aperture` 和 `--suffix` 另存其他开口阈值的结果。连通性是离散诊断，精确夹断时刻与泡压需独立物理模型。
- `traces` 中 f 表示按每个 IMPM 格每方向指定点数从水柱正向推进，n 表示从目标格用 n × n 个样点和反向 RK4 复核来源。p 为额外延拓次数，r 为每步 RK4 细分数。gap 和 tongue 分别取 2.21875 s 的零基 (31,12) 和 2.234375 s 的 (26,9)。这些样点不参与求解。

### 额外加密和数值核查

- `vof_suite.py` 的 C32 使用 1536 × 1536 个 VOF 单元，原 IMPM 网格仍为 48 × 48。为减少计算量，`vof_band.py` 每个物理步先找到混合格和相邻异相格，只在可能变化的区域扫掠。某格发生变化就把它的邻格加入后续扫掠。流体和空气远场的纯相常值格无需重复更新。
- C8band、C16band 分别与全域扫掠的 C8、C16 交叉验证。可单独执行 `python -B src/dam/vof_suite.py $fields $vof --only C8band C16band C32`。此加速版本在每次方向更新后去掉水占比不超过 1e−18 的浮点尾数，并在 `dust_m2` 中逐步记录扣除量，不作全局归一化。单元测试另在阈值关闭时逐元素比较两种扫掠。

### 气相来源、原始数据和逐步对照

完成圆环测试与全部 `vof_suite.py` 算例后在同一目录执行。C32z 也采用界面稀疏扫掠，用于核对改变起始扫掠方向的影响。

```powershell
python -B src/dam/vof_analysis.py $fields $vof
python -B src/dam/vof_plots.py $fields $vof
python -B src/dam/vof_gallery.py $fields $vof
python -B tests/test_vof_results.py $fields $vof
```

- `tables/cases.csv` 汇总主试验与辅助设置。主气区首次出现的统计窗口为 2.1–3.0 s，形心范围为 0.5 ≤ x < 4.25 m、0.5 < z < 1.8 m。取 0.05、0.10、0.15 m² 三个面积门槛并分别报告首次时刻。该量随离散界面分辨率变化。`near_4s.csv` 对照首扫方向和 4 s 前后各一步。`apertures.csv` 记录提高气相开口要求后的连通面积。路径文件给出沿共用气相面段中点通向顶部的坐标和开口长度。路径的最小单面开口不能直接当作气膜厚度。
- `media` 为八组 PNG 和 PDF 图。可用 `vof_plots.py` 的 `--only annulus rollup empty_cells lineage target history groups sweep_order` 选择子集。中文字体配置沿用前述短槽图表。诊断专门对应本项目原 48 × 48 网格和指定物理位置。
- `viewer.html` 离线可用，提供 2.125–2.75 s 和 3.5–4.34375 s 两个窗口的逐步画面。像素使用 128 级水占比着色，数值读自原双精度场。测试逐幅解码，核对关键帧方向、格内数值、控件数据与表格。回归检查以原始 512 Hz 的 C 组轨迹为准，其他编译器或改动后的算例应重新判断具体事件。

## 短槽内的粒子欠采样与聚集

本节只读取已完成的四组短槽轨迹。先完成前文 `results/slosh/main` 的四组 64 Hz 验证及原区域统计，以及 `build/dam/vof29/full` 的四组 512 Hz 原始场。4 倍水域来自 `results/vof/tracks/{A,B,C,D}4`。如尚未生成，运行 `python -B src/dam/vof_suite.py build/dam/vof29 results/vof --only A4 B4 C4 D4`。在 `submission` 下用原来的 Python 环境执行。只生成尚不存在的加密目录，各轨迹均从 0 s 开始。

```powershell
$dest = 'results/vof_sampling'
$src = 'build/dam/vof29/full'
python -B tests/test_sampling.py -v
foreach ($r in 8,16,32) {
    $extra = @()
    if ($r -eq 32) { $extra = @('--sparse') }
    foreach ($g in 'A','B','C','D') {
        python -B src/dam/vof_replay.py "$src/$g" "$dest/tracks/$g$r" --ratio $r --end 10 @extra
        if ($LASTEXITCODE -ne 0) { throw 'VOF replay failed' }
    }
}
python -B src/dam/sample_fields.py $src results/slosh/main results/vof $dest
python -B src/dam/sample_stats.py $dest
```

- 快速检查时，最后两个命令均追加 `--ratios 4`，只取已有的 4 倍档案。新增轨迹后可用 `sample_fields.py` 的 `--skip-particles --ratios 8 16 32` 扩充水域缓存，最后用全部档位重做统计。32 倍使用现有稀疏扫掠，累计清理的尾数在 `fields/water32.csv` 中。程序检查同期的全部原始场、逐步移点记录、原始统计值和细网格水面积。
- 每帧先将 VOF 按面积平均到原 48×48 网格。主口径取本格水占比至少 95%、八邻格各至少 90% 的内部单元。单列紧贴槽壁的一圈。只用 VOF 划区，格内粒子数为零仍进入分母。每个时间段左开右闭，对每帧百分数等权平均。无分母时返回缺失值并给出有效帧数。B、D 使用 δ 移点后位置，另用同一水域比较本步移点前后，不对 VOF 施加人为移点。
- `tables/summary.csv` 用 `ratio` 表示每方向 VOF 细分倍数，0 表示所有档位均判水的交集。`centre` 为本格百分比门槛，`guard=1` 表示需要八邻格。各组自身、四组交集及两两交集分别记作 own、ABCD 及组名组合。A/B 使用双线性，C/D 使用 Curl-Flow，B/D 开启 δ。`contrasts.csv` 为后一组减前一组的百分点差，含 1 s 分段。主表另测密集门槛 7、8、9 和近邻距离门槛 0.20、0.25、0.30 倍初始点距。
- `frames*.csv` 存主判据逐帧分母、计数和百分比。空格和密集格分别为 0 点和至少 8 点，除以统计区格数。极近邻以选区内物质点为分母，对全体粒子寻找最近的另一点，距离严格小于 0.015625 m 的每个粒子计一次。`attribution.csv` 固定原分母，拆分气相主导、界面过渡、贴壁和内部四项。单独记录原掩码漏掉的满水无点格。网格变化、壁面及本步 δ 影响另存 `stability.csv`、`wall.csv` 和 `shift.csv`。
- 沿用 [NumPy](https://numpy.org/) 读取数组和求面积、[SciPy](https://scipy.org/) 的空间树与邻域最小值、[Numba](https://numba.pydata.org/) 加速已有 VOF 输运。粒子更新、压力和动量映射保持不变。VOF 跟随各组速度，不能视为实测液面。

### 查看配对快照与局部变形

在上一步全部水域与统计表完成后运行。若只计算了部分细分倍数，以下每条命令都追加相同的 `--ratios` 参数，例如 `--ratios 4 8`。

```powershell
$dest = 'results/vof_sampling'
python -B src/dam/sample_plots.py results/slosh/main $dest results/vof
python -B src/dam/sample_patch.py results/slosh/main $dest
python -B src/dam/sample_view.py results/slosh/main $dest
python -B tests/test_sampling_results.py results/slosh/main $dest results/vof
```

- 用支持 DecompressionStream 的浏览器直接打开 `viewer.html`，不需要服务器。可以更改水域、阈值、时间和纵向显示范围，点选同一位置核对格内物质点数与水占比。横纵坐标按 h/512 存储，水占比以整数百分比区间呈现，水域门槛与极近邻分类在量化前后核对。统计始终来自双精度坐标和水面积分数。
- `media` 中有可编辑文字和图形的 SVG 与高清 PNG。快照文件名数字为 64 Hz 下的帧序号。pairs 依次比较 A/C 和 B/D 的共同内部区域，own 采用各组自身区域。快照裁剪纵向图窗，数字覆盖全槽。图例中极近邻按粒子计，密集格和无点格按原网格计。
- `sample_patch.py` 在 2.5 s 检查 x 属于 [0.125, 1.5) m、z 属于 [0.125, 0.50) m 的局部区域。用初始 64×32 点阵的相邻编号构成四边形，用当时四个顶点的均值判定所属区域。记录两个方向对边平均长度相对初始点距的变化，以及有向面积与初始面积之比。结果在 `tables/patch.csv` 和 `tables/quads.csv`。四边形为带编号的采样点构成的直边近似，含 δ 的算例还叠加人为移点。
- 图形采用 [Matplotlib](https://matplotlib.org/) 和前文中文字体。单独验证采用 [Pillow](https://python-pillow.org/) 检查 PNG，核对 SVG 文本、逐帧原始分母、档案与页面数据，抽取 7 帧用全距离计算复核最近邻。若前文已留存 C 组前 4.5 s 的加密档案，还会逐帧核对这段的原格水占比。

### 检查结论是否依赖水域判据或时间权重

执行 `python -B src/dam/sample_sensitivity.py results/slosh/main results/vof_sampling`。若只完成部分档位，追加与统计命令相同的 `--ratios`。用 `python -B tests/test_sampling.py -v` 验证可控数据上的符号、分母和模板范围。

- `tables/robustness.csv` 对每组配对统计差值范围和方向。all 包含全部网格和 6 种水域判据，guarded 要求邻域，centre_only 只看本格，main 仅改变 VOF 网格。higher 表示后一组更高，lower 表示后一组更低。不同判据来自同一轨迹，次数不能当作独立样本数。
- `tables/weights.csv` 将各帧百分数等权平均，与汇集所有单元或粒子计数后再相除作比较。前者为主口径。两者的分母随时间变化，尤其在两组水域交叠较小时可能得出不同均值。
- `tables/support.csv` 复查 C/D 到达每帧时最后一个求解步的原始速度模板。单个查询点需 3×3 控制点，在一个完整单元内所有查询点的并集为 4×4。检查这 16 个位置是否均在原来的两层外延或已知壁面内，不用后加的远场补全替代。该检查只对应当步的空间支撑范围，不排除历史输运误差。
- `tables/distribution.csv` 给出逐帧等权平均的格内点数分布（0 至 8 点逐档和至少 9 点），并按最近邻距离分为 [0, 0.20)、[0.20, 0.25)、[0.25, 0.30)、[0.30, ∞) 倍初始点距。各档累加后应还原三项主指标。`tables/zones.csv` 用同一个物质点在一个时刻作为一次观测，分别统计共同内部、其余自身内部、整圈贴壁、其余过渡及气相主导五个互斥区域。close_share_pct 表示该区域占全体极近邻观测的比例，与统计区内的极近邻比例分母不同。

### 冻结短槽 C 组 4 s 的速度场，检验质量加权约束

在 `submission` 下执行。仅需要前述 C 组 64 Hz 归档和 `requirements-dam.txt` 中的库。已有 512 Hz 归档时，可按下方命令同时检验步初、步末动量的梯形平均。缺少逐步档案时去掉 `--full` 及其参数，程序只比较步末动量，不会用前一个 64 Hz 帧充当上一步。使用 [NumPy](https://numpy.org/) 计算质量加权量和奇异值分解，[SciPy](https://scipy.org/) 组装稀疏边矩阵、分解线性系统并独立检查秩。无需重跑 IMPM。

```powershell
python -B tests/test_frozen_mass.py -v
python -B src/dam/frozen_mass.py results/slosh/main/C results/frozen_mass --full build/dam/vof29/full/C
python -B tests/check_frozen_mass.py results/slosh/main/C results/frozen_mass
```

- `frozen_fit.py` 在第 2048 步的起始位置取速，使用投影后节点速度和更新过的物质点速度。复现 `dam_curl.f90` 的湿区边差最小二乘，将两项质量加权平均速度作为等式约束。按每轮新系数重选原单侧外推分支，稳定后检查该分支的最优性条件。仅支持各湿连通区接触槽壁的场。出现独立液滴、约束秩不足、限幅分支循环或模板缺失时停止。
- `frozen_mass.py` 在内存副本上重放一步，并区分首次取速、RK3 位移除以步长和物质点保存速度。所有动能只含平面两个分量，取速场等效动能为 ½Σmₚ|V(xₚ)|²。它不回写粒子。输出中 `comparison.csv` 为主要量，`particles.csv` 为逐点分量，`regions.csv` 为分区和改变量，`walls.csv` 为单位厚度壁面通量，`limiter.csv` 记录分支切换，`controls.npz` 保存复核所需数据。区域先分一格宽的壁带，再按所在单元的八邻域有无干单元区分湿区边缘和内部。
- `frozen_bounds.py` 放开边差目标和空气系数限制，仍用相同网格、二次样条和零壁值奇延拓，在粒子取速矩阵的质量加权列空间中分别求最小局部均方根差和最小等效动能。两项下限对应独立优化。结果和输入摘要在 `analysis.json`。测试用逐一激活控制点、列主元 QR 和增广系统复核两项下限。

可选的原生复核仅编译原有 `dam_curl.f90` 与独立测试，不链接 IMPM。在已配置 Intel ifx 和 MSVC 的开发者 PowerShell 中执行。测试重新生成空气系数、对全部粒子取速和重放 RK3，在 `fortran.csv` 记录复核误差与原界面诊断结果。该诊断比较零水平集分段上的法向平均速度和原网格双线性速度。

```powershell
New-Item -ItemType Directory -Force build/dam/frozen_mass | Out-Null
Push-Location build/dam/frozen_mass
ifx /nologo /fp:precise /check:bounds /fpe:0 /traceback /heap-arrays /O2 /exe:verify.exe ../../../src/dam/dam_curl.f90 ../../../tests/test_frozen_native.f90
Pop-Location
python -B tests/check_frozen_mass.py results/slosh/main/C results/frozen_mass --native build/dam/frozen_mass/verify.exe
```

### 绘制 C 组冻结场的配对图和动能下限

完成上节分析后运行 `python -B src/dam/frozen_plot.py results/frozen_mass`。使用 [Matplotlib](https://matplotlib.org/) 和前文配置的中文字体。输出 `media/paired` 和 `media/vertical` 的 PNG 和可编辑文字 SVG。

- 两图均在相同的步初位置绘出物质点，图中纵坐标截取 0 至 2.25 m，涵盖本帧全部物质点。图内共用色标，末端三角表示超出显示范围的点。累计分布和动能计算保留全部数值。
- 第一张图比较首次取速与各物质点保存速度的矢量差，并按质心运动和相对质心运动分解采样动能。第二张图展示竖向速度分量。右侧曲线只约束竖向平均速度，水平平均速度自由。下方两个下限同时要求水平和竖向均值匹配。

## 同心圆筒 Couette 流的两组耦合 IMPM 实验

从 submission 目录运行。这里沿用 [NumPy](https://numpy.org/)、[SciPy](https://scipy.org/) 的稀疏矩阵与直接解法、[Numba](https://numba.pydata.org/) 的粒子循环加速。安装环境与 VOF 算例相同。只跑本节的数值部分无需 Fortran 编译器、GPU 或外部数据。

```text
python -m pip install -r requirements-vof.txt
python -B tests/test_couette.py -v
python -B src/couette/run.py --n 8 16 --jobs 2
python -B src/couette/run.py --suite --jobs 4
```

前一条模拟命令用于小规模复核，后一条生成全部算例。也可分批指定 --labels base --n 8 12 16 24 32 48。通过 --out 修改默认输出目录 results/couette。相同标签和网格的重跑会更新相应输出。首次调用需等待即时编译。完整套件的细网格计算耗时较长。

**物理设置与两组区别**

- 无量纲内外半径为 1、2，密度为 1，动力黏度为 0.05，内壁固定，外壁逆时针角速度为 1。以外壁线速度与间隙宽度计 Re = 40。无体力，速度只在初始时刻赋为解析稳态。按同心等厚薄环布点，每层按弧长等分，单粒子的质量取其环扇面积。默认每个网格宽度取 4 个粒子间距。按数组行追踪固定身份，禁止删点、补点、重撒、人工移位和贴壁裁剪。
- src/couette 是现有三维通道算法的独立二维圆环适配。每一步由当前粒子质量与动量进行双线性 P2G。在支撑域被壁面截断的节点，先减去刚体转动，流体侧相对切向速度按距壁距离的一阶矩恢复，再加回节点刚体速度。法向动量维持原映射。此操作在两组中完全相同。它属于有边界反力的速度约束，不能视作无外力下的动量守恒映射。
- 流体侧 2.75h 范围内对切向相对壁速作法向二次拟合，同时拟合沿弧长变化。径向速度用距壁距离的平方拟合。以 2h 宽的五次平滑带连接近壁剖面和内部双线性速度。求粒子应变率时对完整速度求导，保留极坐标曲率项，再用相同梯度算子的负转置组装黏性内力。黏性预测后进行切割网格压力投影、完整单元的 0.05 沙漏抑制和再次投影。
- 投影按直边开放段上的两端速度作梯形积分。弧段法向流量为零。以 D 表示积分净通量除以 h 的线性部分，以 b 表示固定壁速贡献。用湿区双线性形函数的几何积分作为投影质量 M，解 D M⁻¹ Dᵀ λ = D u* + b，扣除 M⁻¹ Dᵀ λ。去掉一个内部单元的冗余方程，验证时包括该单元。黏性加速度仍使用实际 P2G 质量。
- 两组携带速度均为 0.03 PIC + 0.97 FLIP，增量由投影后与步初节点速度之差插值。仅 SSPRK3 取速不同。A 在内部沿用通道 Hermite 取速，近壁直接混合两个速度。C 由开放面通量恢复流函数，每个圆壁单独取常值，外壁为零基准。二次 B 样条九点模板采用二阶系数修正，近壁先混合流函数再求导。系数修正消除二次多项式的常量偏差，但不保证每一面的原通量不变。
- 对从子步起点到两个 RK 试走点及最终点的所有线段检查最短、最长半径。越界则从原点重做，子步数倍增至最多 1024，仍失败即停止。每圈步数向上取整，使 Δt ≤ min(0.30 h / 2, 0.075 h² / 0.05)，并对齐记录时刻。默认求解两圈。长时间组为十圈。每组保留初始点、整圈终态、末圈四帧网格场和逐步历史，16 格基准组另存动画采样点。
- 完整套件包含 6 档基准网格及 16 格的 half 时间步减半、sparse 每格约 9 点、ordinary 普通 P2G、phase 改变初始角向相位、long 十圈。另存 16、24 格的 pilot 诊断组，使用普通 P2G、每格约 9 点，并关闭黏性应力中的剖面混合，专供定位近壁误差。各标签均成对运行 A、C。

### 圆筒算例的网格加密、长时和冻结场复核

用上一节 --suite 生成耦合结果，再依次运行下列命令。新增标签可单独运行 --labels common --n 8 12 16 24、--labels long --n 16 24 和 --labels longphase longhalf --n 16。

```text
python -B src/couette/frozen.py --jobs 2
python -B src/couette/audit.py
python -B tests/test_couette_results.py -v
```

- common 组每圈 4296 步，和 32 格基准组的时间步相同。long、longphase、longhalf 各转十圈，后两组分别更换初始角向相位、减半时间步。冻结场只作诊断，分别固定 16 格 A、C 基准组第一圈末的节点速度，让相同的初始点各以两种取速方法被动运动十圈，不反馈动量。不能用该结果代替耦合求解。
- tables/summary.csv 按案例汇总，turns.csv 按整圈汇总，rings.csv 按初始半径汇总。dr_rms 是质量加权的终态径向漂移均方根，dr_max 是终态最大绝对漂移，dr_peak 是所有步的最大值。inner_rms 和 outer_rms 按初始距壁小于 2h 划分。very_close 用最近邻间距小于初始名义粒子间距的一半判定。此指标对剪切变形也敏感。
- grad_i 和 grad_o 对末圈每一步及整圆取平均，方向取半径增加。切应力分量为 μ(∂uθ/∂r − uθ/r)，外壁必须扣除 1。tau_rel 是各角度、各时间的应力均方根误差除以解析值。mean_bias 是均值偏差。ft 与 torque 分别为以逆时针为正的流体作用在壁面上的切向标量积分与力矩，按单位轴向长度计算。balance_rel 比较物质点角动量增量与由重构剪切力推算的角冲量，以内壁解析力矩乘历时归一化。
- orders.csv 给出相邻网格和全部网格的对数拟合阶数，分别计算基准和相同步长序列。operators.csv 在同一解析速度下分开检查壁面拟合、投影和初始 P2G。fields.csv 对每个末帧交叉应用两种取速，采用中心差分检查散度，比较每一条开放边的流量除以 h，并检查壁速及法向单侧导数。frozen.csv 是独立的冻结场轨迹检查。
- 小范围调试可让 audit.py 和 test_couette_results.py 同时带 --partial，临时表格写入 interim。这个选项只检查已完整输出的配对，正式核验不加该选项。

### 圆筒动画与粒子快照

运行 `python -B src/couette/movie.py` 后用 `python -B tests/test_couette_movie.py -v` 检查。动画读取 16 格 base 和 long 的位置序列，用 [Pillow](https://python-pillow.org/) 绘制，通过 [FFmpeg](https://ffmpeg.org/) 编码 H.264。可在系统路径提供 FFmpeg，或使用 requirements-vof.txt 已包含的 [imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg)。字体要求与前面的溃坝绘图相同。

- `results/couette/media/two_turns.mp4` 和 `ten_turns.mp4` 为 1920 × 1080、24 帧每秒，含一秒末帧停留。每个动画中两组同步，短片与长片的播放速度和色标量程不同。所有点按保存的粒子身份着色。灰色附近表示初始半径，蓝色向内，红色向外。白圈追踪相同的四个物质点。
- `turn_00.png`、`turn_01.png`、`turn_02.png`、`turn_05.png`、`turn_10.png` 为整圈快照。仅输出静态图可给 movie.py 加 --still-only。下方是内壁四格内的实际粒子位置，横坐标为当前方位角，纵坐标为当前距壁距离除以网格间距。

### 圆筒收敛图、壁面剖面与局部展开

生成上节全部 CSV 后，运行 `python -B src/couette/figures.py` 和 `python -B tests/test_couette_figures.py -v`。依赖 [Matplotlib](https://matplotlib.org/) 与前述中文字体。生成可编辑文本的 SVG 和同名的 2560 × 1440 PNG。

- `media/convergence` 比较基准步长及统一步长下的径向漂移，并展示两面壁的局部切应力误差。`media/long_history` 展示十圈、时间步减半及改变初始布点的结果。`media/feedback` 对照冻结场和耦合演化。
- `media/walls` 给出最细网格的速度剖面和第一象限的壁面应力示例。速度在每个半径上取 512 个角度的平均值，明细在 `tables/profile.csv`。汇总表的应力统计覆盖整圆。`media/inner_rings` 选择 A 组初始内壁四格内最终漂移最大的物质点附近的同一窗口，按实际坐标展开初态与两组终态。

## 二维 MAC-IMPM 圆柱绕流

在 `submission` 下运行。独立 Fortran 目标 `mac_impm` 与图 19 共用几何、切割面压力投影和入口物质点序列，无须安装节点型 IMPM。Windows 上可用现有 `src\build.cmd` 编译和测试，也可按下方步骤用已配置的 Fortran 编译器与 CMake 构建。多配置生成器需要指定 Release 和相应的可执行文件路径。运行脚本使用 Python 3.9 以上的标准库，输出目录应当不存在。

```powershell
cmake -S src -B build/impRelease -DCMAKE_BUILD_TYPE=Release
cmake --build build/impRelease
ctest --test-dir build/impRelease --output-on-failure
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/fig19
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/half --case src/mac_impm/half_dt.nml
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/slide --policy slide
```

- 预测步参考 [Feng 等，2026，式（10）至（17）与附录（A3）](https://doi.org/10.1016/j.jcp.2026.115120)。两个交错速度分量各用 3×3 二次 B 样条做 P2G、计算物质点应力所需的速度梯度、内力积分和 G2P。按单位厚度令 Vp=h²/8、mp=ρVp，牛顿黏性应力 τ=μ(∇v+∇vᵀ)，μ=ρν。每步累加 −Vp τ∇N 到网格，显式更新后执行切割单元压力投影。G2P 用 3% PIC 和 97% FLIP，增量基准为力更新前的 P2G 速度。
- 使用 Curl-Flow 图 19 的水平通道和自由滑移圆柱，外形为与通量开口相同的分段直线。域 3×1，圆心 (0.63,0.42)，半径 0.30。两端指定水平速度 U=1，上下壁竖直速度为 0。默认 60×20 格，初始匀速投影后按二次 B 样条赋给粒子，入口分层抖动布点，种子 190217。取 ρ=1、ν=0.0006，即 UD/ν=1000，作为有黏性且壁面允许滑移的方法对照。与 Feng 论文的壁面、出口、重撒点和时间推进设置有区别，不能作为其阻力系数验证。
- 外边界超出模板的权重折回最近网格样点。固体覆盖面使用切向延拓。缺少有效粒子质量的开放面沿用上一步的投影速度，跳过该面黏性加速度，记录每帧内最大面数。每一组独立按步重建网格，使用同一固定步长。每 0.025 输出一帧，从 0 到 9 共 361 帧。主组每帧 5 个子步，半步对照每帧 10 个子步。
- 三组仅切换步末 RK3 输运的三次取速。A 对两个交错分量分别双线性插值，每个分量 2×2 个面样点。B 用有效通量恢复流函数，向固体内填充同一壁面值，取九点二次 B 样条的旋转梯度。C 额外对 [Curl-Flow 式（13）](https://arxiv.org/abs/2104.00867) 的加法修正解析求导，作用带宽 h。各组新位置会反馈到下一次 P2G。
- `halt` 沿用项目图 19 诊断规则，在 RK3 起终点连线上找首次接触，固定并退出后续 P2G，单独保留其质量账目。该处理会减少流动质量。补充的 `slide` 对照将剩余位移投影到接触切线，去除携带速度的向内法向分量，退至壁外 10⁻⁸h 并继续参与计算。出口移除，域内不重撒。三组采用同样的碰撞响应。
- 每组输出 `case.csv`、`wall.csv`、`history.csv`、`mac.bin`、`points.bin`。二进制为本机小端流，每帧先按 Fortran 顺序依次保存 float64 的 u(nx+1,ny)、w(nx,ny+1) 到 mac.bin。points.bin 按帧依次写 active 和 held 个 float32 五元组 (x,z,uₚ,wₚ,id)，负 id 表示固定，速度为携带速度。时间历程中 hit_unique 为累计触壁人数，events 包括重复事件，empty_wake 为 1≤x<3 区域无活动物质点的网格比例。wall_rms 在每条离散壁面线段上取四个子段中点，按长度加权统计输运速度法向 RMS。max_div 为每帧内最大单元净通量绝对值除以 h²，dissipation 为该帧时段累积的黏性耗散。

### MAC-IMPM 结果核验和同步动画

在 `submission` 下用 `python -m pip install -r requirements-fig19.txt` 安装后处理依赖。[NumPy](https://numpy.org/) 读取流文件并重新核算各网格的面通量，[Pillow](https://python-pillow.org/) 绘制同屏图及 GIF，[FFmpeg](https://ffmpeg.org/) 编解码 MP4，可使用系统程序或 [imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg) 提供的程序。需要微软雅黑、Noto Sans CJK 或苹方。先执行上节的三条运行命令，再执行下列命令。

```powershell
python -B src/mac_impm/audit.py results/mac_impm/fig19 results/mac_impm/half results/mac_impm/slide --out results/mac_impm/summary.csv
python -B src/mac_impm/render.py results/mac_impm/fig19
python -B src/mac_impm/render.py results/mac_impm/slide --still-only
python -B tests/test_mac_impm_media.py results/mac_impm/fig19
```

`summary.csv` 给出三组接触策略与步长组合下共九次独立演化的统计。percent 的分母为初始及后续流入的所有物质点数，wall_rms_average 对各输出时刻的壁面法向 RMS 取算术平均，flux_error 由存档 MAC 面速度独立复算。固定触壁点的实验仅用于诊断插值。滑动组按物质点身份统计首次接触，同一物质点重复接触只计一次。

`fig19/media` 中 initial、early、late、final 四张 PNG 对应 tU/H 为 0、3、6、9。蓝绿两色按生成时每四列物质点交替排列，同一物质点始终同色，红色表示固定的触壁点。左侧全通道和右侧局部图以相同纵横比例绘制实际坐标。comparison.mp4 为 1920×1080，compact.mp4 为 1152×648，均以 30 fps 播放全部 361 帧，末帧停留一秒。comparison.gif 为 1040×585，每四个计算输出时刻取一帧，共 91 帧。测试会重新检查计数、尾流覆盖、固定点和活动点身份、两端边界及通量，解码视频并与四张静态图比对。

### 加入 D 组，直接对 MAC 面速度使用二次 B 样条

重新构建 `mac_impm` 及测试后，在已有 A、B、C 三组的结果目录逐个运行以下命令。脚本复用各目录的 input.nml 和原碰撞规则，只创建 D 子目录。若 D 已存在，不会覆盖。

```powershell
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/fig19 --add-d
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/half --add-d
python -B src/mac_impm/run.py build/impRelease/mac_impm.exe results/mac_impm/slide --add-d
python -B src/mac_impm/audit.py results/mac_impm/fig19 results/mac_impm/half results/mac_impm/slide --four --out results/mac_impm/summary4.csv
```

D 与 A 使用相同的投影面速度取样方式和圆柱内自由滑移延拓，区别在于 RK3 各阶段的插值核。D 以面速度为系数，在两个错开半格的格点阵列上分别对 u 和 w 做 3×3 的二次 B 样条加权。外边界法向速度关于给定值奇延拓，确保两端 u=U、上下壁 w=0，切向速度用原来的常值延拓。D 不用流函数求导推进位置。四组均使用二次 B 样条传递质量和动量，初始投影速度、粒子布置与入流时序相同。后续位置反馈到 P2G，因此每组独立投影，速度场可以逐步出现差异。

### 四组圆柱绕流同步画面

添加 D 后，以下命令将四组图像和动画输出到各算例下的 `media4`，保留原三组 `media`。按 A、D、B、C 排列，上两行比较直接插值面速度的核，下两行比较流函数有无式（13）修正。蓝绿标示同一批来流点，红色表示固定的触壁点。时间、近壁放大倍率和横纵比例在各行相同。主实验包含 4 张 PNG、全帧与压缩版 MP4、每 4 帧抽取一次的 GIF。仅更新 GIF 可加 `--gif-only`，无需重写已有 MP4。

```powershell
python -B src/mac_impm/render.py results/mac_impm/fig19 --four
python -B src/mac_impm/render.py results/mac_impm/half --four --still-only
python -B src/mac_impm/render.py results/mac_impm/slide --four --still-only
python -B tests/test_mac_impm_media.py results/mac_impm/fig19 --four
```

### C、D 两种位置取速的黏性对照

本节复用上面的 `fig19/C` 和 `fig19/D`，要求已完成两组 361 帧的碰壁固定实验。运行目录为 `submission`。先重新构建带有可选 `--probe` 输出的 Fortran 目标 `mac_impm`。使用 Python 3.9 以上版本和 `requirements-fig19.txt`，依赖和来源见前文。[NumPy](https://numpy.org/) 用于读写物质点、面场、掩膜和时空统计。

```powershell
cmake --build build/impRelease
python -B src/mac_impm/inviscid.py build/impRelease/mac_impm.exe results/mac_impm/fig19 results/mac_impm/viscosity
python -B src/mac_impm/visc_probe.py build/impRelease/mac_impm.exe results/mac_impm/fig19 results/mac_impm/viscosity
python -B src/mac_impm/visc_fields.py results/mac_impm/fig19 results/mac_impm/viscosity
python -B tests/test_viscosity.py results/mac_impm/fig19 results/mac_impm/viscosity
```

- `inviscid.py` 从有黏 C、D 的已存档参数生成无显式黏性的输入，追加到新目录 `viscosity/zero`，不覆盖旧结果。C 为完整 Curl-Flow，D 为直接插值两个交错面速度的二次 B 样条。两组各自配对，唯一改动是将 ν 从 0.0006 置零。密度、P2G、97% FLIP + 3% PIC、切割单元投影、位置推进、碰撞和入流处理都不变。对比核验了初始物质点记录、初始面速度、几何、输出时刻及累计入流。无显式黏性计算保留了传递与离散带来的数值耗散。
- `visc_probe.py` 用完全相同的输入在临时目录逐组复算并逐字节核对五个原始结果文件。可选参数 `--probe` 只在显式黏性力更新前记录原数组。每个子步检查开放且不强制给定速度的面，保存 |Δt f/m| 最大的分量及其质量、力、更新前速度、预测速度至 `tables/probe_*.csv`。等效质量以单个物质点质量为单位。零黏度时增量为零，记录有效质量最小的面。低于或等于 10⁻¹⁰ 倍物质点质量的面沿用原有回退逻辑，不参与除法。
- `visc_fields.py` 读取投影后的 MAC 面速度，横轴 x 向右，纵轴 z 向上。完整单元相对两面的均值得到中心速度。内顶点以相邻四面计算标量涡量 ω = ∂w/∂x − ∂u/∂z，逆时针为正。四面未完全开放的模板不参与统计。保留的网格值为 u/U、w/U、ωD/U。Δu 和 Δw 用同一时刻的有黏结果减去无显式黏性结果，矢量差的大小为 hypot(Δu, Δw)。均方根在全部选定时刻和空间采样点上等权计算。
- `tables/fields.npz` 存放色标限幅前的场及坐标，维度按时间、z、x 排列，掩膜为 NaN。summary.csv、history.csv 记录分组及逐帧结果，pairs.csv、differences.csv 记录配对统计和差值历程。尾流 1≤x/H<3 共 800 个中心、760 个内顶点，远尾流为 1.5≤x/H<3。主统计保留全部 361 个时间点。pairs.csv 另给出移除各组全域矢量差峰值所在帧后的敏感性指标。尾流空格率只度量活动物质点覆盖。实际无滑移圆柱的边界层与脱涡不在本实验的验证范围内。
- 有黏组圆柱直径雷诺数为 1000。自由滑移圆柱约束法向通流，碰撞判据与点的固定规则沿用原实验。固定触壁点退出后续质量、动量传递。ν=0 不改变这个规则。

### 对照动画、云图与离线读图页

```powershell
python -B src/mac_impm/visc_render.py results/mac_impm/fig19 results/mac_impm/viscosity
python -B src/mac_impm/visc_profile.py results/mac_impm/viscosity
python -B tests/test_visc_media.py results/mac_impm/fig19 results/mac_impm/viscosity
python -B src/mac_impm/visc_index.py results/mac_impm/viscosity
```

- `visc_render.py` 使用 [Pillow](https://python-pillow.org/) 绘图和编码 GIF，使用 [imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg) 提供的 FFmpeg 编解码视频，沿用前述中文字体。可用 `--views particles velocity vorticity difference` 选择其中的视图，或用 `--still-only` 仅输出快照。输出时刻 tU/H 为 0、3、4.425、6 和 9。水平速度和涡量采用统一色标，速度差图左列是有符号水平分量差，右列是矢量差的模。显示范围外的值只在图上截色。斜纹处缺少完整模板，紫色格子标出 u<0。
- 每个视图含 1920×1080 的 comparison.mp4 和 1280×720 的 compact.mp4，均含全部 361 帧和 30 帧末帧停留。1120×630 的 comparison.gif 每四帧抽取一次，并保留 tU/H=4.425，共 92 帧。测试逐张核对静态图，解码 GIF 和两个 MP4，并比对关键时刻、帧数与时长。
- `visc_profile.py` 对末帧 1.5≤x/H<3 的 30 列速度逐行求平均。原网格上 20 个高度的水平速度及配对差值存入 `tables/profile.csv`，剖面图为 `velocity/profile.png`。浅色带标出 0.35≤z/H<0.55 内的四行，供解读局部减速和流量守恒。
- `visc_index.py` 从 CSV 和同目录的 `visc_view.html` 模板生成 `results/mac_impm/viscosity/index.html`。用浏览器打开可切换场量、定位帧、查看时程与面质量诊断。保留四个媒体子目录和 tables 的相对位置。页面针对本次 60×20 网格和第 885 步的局部峰值，数值取自实测表。

## CE-MPM 图 14　Re = 100 无滑移圆柱绕流

本节命令在 `submission` 下执行。参考 Feng、Yin、Li 和 Liu 的 [JCP 563 (2026) 115120](https://doi.org/10.1016/j.jcp.2026.115120)，计算域见图 11，速度图的比较时刻见图 14，探针位置见第 5.3.1 节，频率参照表 6。这里用现有 MAC-IMPM 的 C 组推进位置，包含对原方法的数值扩展。保留原来的 `mac_impm folder case.nml A|B|C|D halt|slide` 以及自由滑移算例的结果文件格式。

### 构建和运行

建议使用 x64 的 Intel oneAPI Fortran 编译器和 Visual Studio 的 NMake 工具环境。默认构建仍为串行，长时 CE 算例可另外启用 OpenMP。请在相应的开发者终端执行以下命令。

```powershell
python -m pip install -r requirements-ce14.txt
cmake -S src -B build/ce -G "NMake Makefiles" -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_BUILD_TYPE=Release -DCE_OPENMP=ON
cmake --build build/ce
ctest --test-dir build/ce --output-on-failure
$case = 'results/mac_impm/ce14/paper'
python -B src/mac_impm/ce14.py build/ce/mac_impm.exe $case
python -B src/mac_impm/ce_data.py $case
python -B src/mac_impm/ce_plot.py $case
python -B src/mac_impm/ce_report.py $case --pack
python -B tests/check_ce14.py $case
```

- 若未启用 OpenMP，去掉 `-DCE_OPENMP=ON`。并行时需要 Intel 的 OpenMP 运行库在路径中。Python 启动器在 Windows 会检查 oneAPI 的默认安装目录。已运行过的输出目录不会被 `ce14.py` 覆盖，复算需要指定新目录。仅重做图像时复用已有算例目录，`ce_plot.py --stills` 仅制作快照，`--views sync particles close speed vorticity` 可选择部分视图。
- 主算例耗时为数小时，需为物质点、面速度、稀疏因子和图像留出约 5 GB 空间。快速检查可以运行 `python -B tests/test_ce14.py build/ce/mac_impm.exe`。该测试使用小网格并校验一次独立的稀疏投影。正式算例检查脚本会核对全时程和媒体文件。
- [NumPy](https://numpy.org/) 读取 Fortran 数据和求谱。[SciPy](https://scipy.org/) 用于邻域查找、预计算固定几何的稀疏分解和信号处理，其中 [SuperLU](https://portal.nersc.gov/project/sparse/superlu/) 经 SciPy 调用。Fortran 逐步组装右端并完成三角求解、传递与位置更新。[Pillow](https://python-pillow.org/) 绘图和编码 GIF。[imageio-ffmpeg](https://github.com/imageio/imageio-ffmpeg) 提供 [FFmpeg](https://ffmpeg.org/) 编解码 MP4。图中文字沿用项目的微软雅黑或 Noto Sans CJK。图 14 原图和作者算例代码均未作为计算输入。

### 尺度和边界

- 直径 D = 0.1 m，来流 U = 0.05 m/s，密度 1000 kg/m³，动力黏度 0.05 Pa·s，运动黏度 5×10⁻⁵ m²/s。计算使用 D、U 无量纲化，T = tU/D = t/2。通道 20D × 10D，圆心 (5.5D, 5D)，选 666 × 333 个正方形单元，h = 1/333 m，与论文给出的约 0.003 m 接近。初始每个完整单元布置 2×2 个等质量物质点，初始子格位置有每坐标不超过 0.02h 的固定种子扰动。不施加周期激励。
- 主算例物理步长 0.001 s，参数 `--dt` 对应无量纲步长 0.0005。物质点和 MAC 面速度存到 t = 100 s，间隔 0.4 s，共 251 帧。随后继续计算至 t = 200 s，只记录探针和诊断信息。探针每 0.02 s 采样一次。为了比较时间离散，还可用下列命令。步长扩大十倍时相应放大单步 PIC 权重、缩短以步数计的补点间隔与采样间隔，使单位物理时间内的混合和采样尺度近似一致。该对照不能单独确定时间收敛阶。

```powershell
$other = 'results/mac_impm/ce14/step010'
python -B src/mac_impm/ce14.py build/ce/mac_impm.exe $other --dt .005 --threads 6 --log-every 200 --sample-every 2 --split-every 10 --pic .01
python -B src/mac_impm/ce_data.py $other
python -B src/mac_impm/ce_plot.py $other --views sync speed vorticity
python -B src/mac_impm/ce_report.py $other --pack
python -B tests/check_ce14.py $other --views sync speed vorticity
python -B src/mac_impm/ce_report.py $case --compare $other --pack
python -B tests/check_ce14.py $case
```

- 圆柱静止，采用切割单元的零法向通量和沿壁面的切向速度约束。上下壁法向速度为零，切向速度作偶延拓。预测阶段入口三层取 (U,0)，出口三层对两分量零梯度外推。投影阶段保留入口法向速度，出口设零压力修正并允许流出速度调整。记录校正后的总流量误差。初态对来流做约束投影，入口持续加入物质点，出流点离开计算域。
- `ce_operator.py` 根据开放面几何定义通量算子 B，在圆周上每约 1.35h 放置一个切向约束点。对同一位置附近的有效交错面速度做独立加权线性重建得到切向算子 J。采用约束投影的思路可参照 [Taira 与 Colonius (2007)](https://doi.org/10.1016/j.jcp.2007.03.005)。Q 由 B 和 J 按行拼接，W 是面开放比例，出口使用半个对偶单元，给定法向速度的面不参与修正。固定算子 Q W⁻¹ Qᵀ 只分解一次。每步以 Q u* 为右端求解乘子 λ，再做 u ← u* − W⁻¹ Qᵀλ。程序分别核对切割单元净流出和 J u。固体内的全干压力行使用零右端的单位行。
- `ce_material.f90` 在两个交错速度格上分别用二次 B 样条传递质量和动量。黏性应力由物质点速度梯度计算，近壁采用流体侧拟合的延拓 E，虚拟点内力通过 Eᵀ 回传。P2G 和 G2P 动量传递只使用实际开放面，固体全覆盖面取静止速度。显式黏性更新的质量分母下限是 0.25 个初始点质量。主算例采用 99.9% FLIP 和 0.1% PIC。每 100 步检查完全开放的空单元，从附近有充分支持的单元分裂一个点，质量各半、速度和高度标签继承。输出补点数、质量收支和穿透保护次数。空格率由补点后的活动点统计，不能单独归功于位置插值。
- `ce_transport.f90` 从原程序恢复的流函数出发，以 d 表示到圆周的法向距离，q=d/h。在 0≤q<2 内，沿切向拟合 uₜ = A q + B q²，积分得到 ψw = ψΓ − h(A q²/2 + B q³/3)。用 r=q/2 和 S=10r³−15r⁴+6r⁵ 对 ψw 与九点二次 B 样条流函数过渡。对整体取旋转梯度，包括 S 的空间导数与 A、B 的角向导数。每次 RK3 查询均使用同一公式。封闭的解析圆周满足常值流函数和零法向导数，离散面投影仍采用分段直线切割几何。若轨迹穿透，缩短该次位移并保留活动点。这里的约束投影、流函数修正和保守分裂是本项目为 MAC-IMPM 实现的具体方案，论文并未给出同一套细节。

### 结果与频率统计

- `points.bin` 顺序保存 (x/D, z/D, 入流或初始高度/D)，单精度，小端，每帧点数见 `frames.csv`。`mac.bin` 每帧依次存放 u/U 与 w/U，x 方向变化最快。`geometry.bin` 存放双精度开放比例。速度大小先用相对两面求中心速度，再求模并乘 U。涡量在 MAC 内顶点按环量计算，ω = ∂w/∂x − ∂u/∂z，逆时针为正。灰色近壁窄带表示四面模板不完整。速度色标按图 14 取 0–0.08 m/s，涡量以 ωD/U 表示。超出色标时仅在图上截色。
- `media` 中的 `particles`、`close`、`speed`、`vorticity` 与 `sync` 分别为全域物质点、近尾流物质点、速度大小、涡量与三行同步视图。每个视图有 `movie.mp4`、`movie.gif` 和 `t000.png`、`t002.png`、`t020.png`、`t050.png`、`t100.png`。单场另存四时刻合图 `sequence.png`。MP4 以 15 帧/秒包含 251 帧和 1 秒末帧停留。GIF 每隔一帧抽样，并保留论文时刻。物质点颜色跟随初始或入流高度，分界为 4.65D、5D 和 5.35D。
- 在圆心下游 1.5D、即 (7D, 5D) 处，通过二次 B 样条质量加权采样 G2P 后物质点携带的横向速度。由 `probes.csv` 的 w_mp 估计频率，用 w_curl 独立核对。默认使用后 100 s，即 50≤T<100，线性去趋势、加 Hann 窗，FFT 后在最大正频率附近进行对数谱三点插值。St=fD/U，未补零时 ΔSt=0.02，补零只细化取峰位置。另用轻度平滑后的同向过零周期与前后半窗复核。`analysis/strouhal.csv` 记录频率、周期、相对表 6 的偏差，`analysis/checks.json` 记录数值诊断，`media/frequency.png` 为可引用的时程和频谱。

- 用浏览器直接打开算例目录下的 `index.html`，可在同一物理时刻切换流场、查看图 14 的四个快照、点击探针曲线定位动画。页面与 `media/`、`analysis/`、`frames.csv`、`probes.csv` 和 `case.json` 保持相对路径。`ce_report.py --pack` 还会生成演示素材包 `CE14-figures.zip`，包含同步 GIF 与 MP4、末帧及四时刻合图、频谱和表格。归档内不包含大型原始场和交互页面。用 `--compare` 时两次计算需具有相同的网格、物性、初始布点、补点时间间隔和测频区间。
- `analysis/stages.csv` 在 6.1≤x/D≤14、3≤z/D≤7 的尾流区域计算速度大小与其中线镜像之差的均方根，并除以 U，记录在 `mirror_rms_over_U`。该量反映某个时刻的上下对称性，受脱涡相位影响。`analysis/comparison.csv` 对照主频、周期、各测法的 St 和相对文献值的偏差。

### 无滑移圆柱的 D 组和 C、D 对照

D 组用 `--method D`。投影后的两组都满足开放面通量平衡和圆周离散切向约束。C 组取近壁修正流函数的旋转梯度，D 组在交错速度格上直接做分量二次 B 样条插值。D 组的两个分量分别读取各自的九面模板，完全被固体覆盖的面取零，沿上下壁的法向分量取奇延拓，切向分量取偶延拓。两组只在 RK3 的三次位置取速中使用各自的场，G2P 动量更新、分裂补点、轨迹越界保护和时间推进参数均相同。D 组即使投影准确，直接插值后的圆周速度仍可能偏离零，程序分别输出 `slip_out` 和 `wall_n`、`wall_t`。C 组探针的辅助速度列为 `w_curl`、`u_curl`，D 组为 `w_direct`、`u_direct`，两者均以 `w_mp` 测频。

完成上面的 C 组主算例后，可直接执行以下命令。两个求解过程相互独立，可在不同输出目录中同时启动。

```powershell
$case = 'results/mac_impm/ce14/paper'
$d = 'results/mac_impm/ce14/direct'
$pair = 'results/mac_impm/ce14/compare'
python -B src/mac_impm/ce14.py build/ce/mac_impm.exe $d --method D
python -B src/mac_impm/ce_data.py $d
python -B src/mac_impm/ce_plot.py $d
python -B src/mac_impm/ce_report.py $d --pack
python -B tests/check_ce14.py $d
python -B src/mac_impm/ce_pair.py $case $d $pair --pack
python -B tests/check_ce_pair.py $case $d $pair
```

- 对照程序会核对两组参数、初始物质点、面速度、切割几何和输出时刻。`compare/index.html` 提供三场同屏与近壁放大两套动画和对应快照。独立查看 `wake/`、`wall/` 下的 GIF、MP4 和 PNG，或使用 `CE14-CD.zip`。配对输出的 `metrics.csv`、`comparison.png` 记录 St、近壁分布和保护事件。`C_coverage.csv` 和 `D_coverage.csv` 逐帧记录覆盖率和圆周速度。
- 近壁计数取物质点与解析圆柱间距不超过 0.01h，每个点计一次，按输出时刻统计，不按质量加权。轨迹保护事件按点和时间步累计，同一点可能多次触发。法向与切向误差在 256 个圆周位置上取最大绝对值，除以 U。汇总表对测频区间内各时刻的该值求时间平均。近壁点数和轨迹保护次数不能互相替代。
- 选取完全开放的流体单元统计空格率。每次分裂从相邻单元保留母点并在一个空单元内创建一个子点。在当前采样安排下，输出前的最近一个探针间隔只包含一次分裂检查，因此该时刻的补点前空格数等于补点后空格数加最近一个探针间隔的分裂增量。`analysis/coverage.csv` 记录单组的逐帧结果。比较使用 0.4 至 100 s 的 250 个样本计算平均补点前空格率。
- 可在 100 s 的场数据写完后给 `ce_plot.py`、`ce_pair.py` 及对应检查脚本传入 `--fields-ready` 先生成和检查动画。200 s 测频结束后在单组目录依次运行 `ce_data.py`、`ce_plot.py --stills`、`ce_report.py` 和 `check_ce14.py`。两组的场与统计均齐备后用 `ce_pair.py` 的 `--tables-only --pack` 选项复用既有动画，并再次执行 `check_ce_pair.py`。
