# 极端二维受限下的硬棒蒙特卡洛模拟

本项目使用 C++ 实现二维硬球柱（hard spherocylinder）在圆形或环形刚性边界内的蒙特卡洛模拟。程序首先通过 NPT 压缩获得高堆积率构型，随后以选定构型为参考，在 NVT 系综中加入平移与取向谐振约束，采样自由能积分所需的平均弹簧能和均方位移。

项目面向极端受限条件下硬棒的致密堆积研究，可用于生成构型快照，并为后续的畴结构识别、构型分类、序参量分析和相对自由能比较提供数据。

## 主要功能

- 建立二维硬球柱粒子模型；
- 支持圆形边界以及具有内圆孔的环形边界；
- 判断硬棒之间及硬棒与边界之间的几何重叠；
- 执行粒子随机平移和随机转动；
- 通过压力退火和等效体积移动将体系压缩至高堆积率；
- 在压缩过程中自动调节平移、转动和体积移动步长；
- 在阶段性压缩后进行 NVT 构型松弛；
- 输出 LAMMPS dump 风格的构型文件，可用于后续可视化和分析；
- 从指定 dump 帧读取高密度参考构型；
- 加入位置和取向谐振势，执行 Frenkel–Ladd 型热力学积分采样；
- 对自由能采样执行 3 次重复计算，并分别输出能量、MSD 和构型轨迹。

## 物理模型

### 二维硬球柱

每根棒由长度为 $L$ 的线段和两端半径为 $r$ 的半圆组成。程序默认：

- 粒子半径 $r=0.5$；
- 粒子直径 $D=2r=1$；
- 输入的棒长 `rod_length` 数值因此等于长径比 $L/D$；
- 粒子取向具有头尾对称性，角度周期为 $\pi$。

单根二维球柱的面积为：

$$
A_{\mathrm{rod}}=2Lr+\pi r^2.
$$

体系堆积率为：

$$
\phi=\frac{N A_{\mathrm{rod}}}
{\pi\left(R_{\mathrm{out}}^2-R_{\mathrm{in}}^2\right)}.
$$

当 $R_{\mathrm{in}}=0$ 时，体系为圆形腔；当 $R_{\mathrm{in}}>0$ 时，体系为环形腔。

### 硬核相互作用

粒子之间不存在连续势能：

- 无重叠构型的硬核能量为 0；
- 出现粒子重叠或越过刚性边界时，试探移动被拒绝。

碰撞检测通过在两根棒各自的局部坐标系中检查投影范围及端帽距离完成。边界检测同时检查粒子中心与两端点是否位于允许的圆环区域内。

## 模拟流程

```mermaid
flowchart TD
    A["读取 initial.txt"] --> B["生成低密度随机构型"]
    B --> C["NPT 压缩与压力退火"]
    C --> D{"堆积率是否达到 0.75"}
    D -->|否| C
    D -->|是| E["写出 final.dump"]
    E --> F["读取 initial1.txt"]
    F --> G["载入参考构型"]
    G --> H["NVT 谐振约束采样"]
    H --> I["输出 H、MSD 和构型轨迹"]
```

### 1. 初始化

程序根据输入的名义受限尺度和长径比估算粒子数：

$$
N=\mathrm{int}\left[
\frac{0.8\,(R/L)^2L^2\pi}
{L+\pi/4}
\right].
$$

随后将粒子随机放置在初始堆积率约为 0.02 的腔体中，并随机设置取向。

### 2. NPT 压缩

程序执行以下蒙特卡洛试探：

- 随机选择粒子进行平移；
- 随机选择粒子进行转动；
- 以约 $1/(N+1)$ 的概率尝试等效体积变化；
- 根据接受率动态调节平移、转动和体积移动幅度。

当前实现保持腔体半径不变，同时统一缩放所有粒子的长度和半径，以实现与各向同性体积缩放等价的压缩过程。

压力从与长径比相关的初值开始，以 `0.001` 为间隔逐步增加，最高压力在 `src/main.cpp` 中由 `P_end = 0.300` 给出。当堆积率每增加约 0.01 时，程序暂停压缩并进行一段 NVT 松弛；当 $\phi\geq0.75$ 时写出最终参考构型 `final.dump`。

### 3. NVT 自由能采样

程序从 `final.dump` 的指定帧读取参考位置 $\mathbf r_i^0$ 和参考角度 $\theta_i^0$，并加入谐振约束：

$$
H_{\mathrm{spring}}=
k_x\sum_i\left|\mathbf r_i-\mathbf r_i^0\right|^2
+k_\theta\sum_i\sin^2\left(\theta_i-\theta_i^0\right).
$$

其中：

- $k_x$ 为平移弹簧系数；
- $k_\theta$ 为取向弹簧系数；
- $\sin^2(\Delta\theta)$ 保留无头尾向列取向的 $\pi$ 周期性。

两个弹簧系数通过同一个比例参数 $\zeta$ 同步改变：

$$
k_x=\zeta k_{x,\max},\qquad
k_\theta=\zeta k_{\theta,\max}.
$$

当前代码使用：

- $k_{x,\min}=10^{-6}$；
- $\eta=\log_{10}\zeta$；
- $\Delta\eta=0.1$；
- 从 $\zeta=k_{x,\min}/k_{x,\max}$ 扫描到 $\zeta=1$；
- 对每个耦合强度先平衡，再采样平均弹簧能、位置 MSD 和取向 MSD；
- 从同一参考构型重新初始化，完成 3 次随机重复。

> 本仓库输出热力学积分所需的采样量，但最终自由能积分、误差估计及不同构型之间的自由能比较需要在后处理脚本中完成。

## 项目结构

```text
2D_Hard_Rod/
├── include/
│   ├── particles.h       # 二维向量、硬棒类和碰撞检测声明
│   ├── random.h          # 随机数发生器声明
│   └── system.h          # 系统、MC 模拟和自由能采样接口
├── src/
│   ├── main.cpp          # 主程序及两阶段模拟流程
│   ├── particles.cpp     # 硬棒几何操作与碰撞检测
│   ├── random.cpp        # Mersenne Twister 随机数发生器
│   └── system.cpp        # NPT、NVT、输入输出和自由能采样
├── input/
│   ├── initial.txt       # 初始化与压缩参数
│   └── initial1.txt      # 参考构型与自由能参数
├── combine.sln           # Visual Studio 2022 解决方案
├── combine.vcxproj       # Visual Studio 工程文件
└── README.md
```

模拟产生的 `.dump` 文件和 `output/` 目录已在 `.gitignore` 中忽略，不会默认提交到 Git 仓库。

## 输入文件

程序使用相对路径读取 `initial.txt` 和 `initial1.txt`，因此这两个文件必须位于程序运行时的当前工作目录中。

### `initial.txt`

仓库示例：

```text
0.95 0.0 6 2000 33
```

当前代码实际读取前 4 项：

| 位置 | 示例值 | 含义 |
| --- | ---: | --- |
| 1 | `0.95` | 用于估算粒子数的名义受限比 $R/L$ |
| 2 | `0.0` | 内外半径比 $R_{\mathrm{in}}/R_{\mathrm{out}}$；0 表示圆形腔 |
| 3 | `6` | 棒长；由于 $D=1$，同时等于 $L/D$ |
| 4 | `2000` | 每个压力阶段使用的 MC sweeps 数 |
| 5 | `33` | 当前版本未读取，可作为样本编号保留 |

### `initial1.txt`

仓库示例：

```text
final.dump 0 1e8 1e8 0.025 200000
```

| 位置 | 示例值 | 含义 |
| --- | ---: | --- |
| 1 | `final.dump` | 参考构型文件名 |
| 2 | `0` | 参考构型的 timestep |
| 3 | `1e8` | 最大平移弹簧系数 $k_{x,\max}$ |
| 4 | `1e8` | 最大取向弹簧系数 $k_{\theta,\max}$ |
| 5 | `0.025` | 自由能 NVT 阶段使用的参数 `P` |
| 6 | `200000` | 预期的自由能采样步数参数 |

## 编译

### Linux / macOS：g++

在仓库根目录执行：

```bash
g++ -std=c++17 -O2 -Iinclude \
    src/main.cpp src/particles.cpp src/random.cpp src/system.cpp \
    -o 2d_hard_rod
```

本仓库当前版本已使用上述命令通过 GCC 编译检查。

### Windows：Visual Studio 2022

可以打开 `combine.sln`，选择 `Release | x64` 后生成项目。

当前仓库已将源文件整理到 `src/` 和 `include/`，而原始 `.vcxproj` 中仍保留部分根目录相对路径。如果 Visual Studio 提示找不到源文件，请：

1. 从工程中移除失效的文件引用；
2. 通过“添加 → 现有项”重新加入 `src/*.cpp` 和 `include/*.h`；
3. 在项目属性的“C/C++ → 常规 → 附加包含目录”中加入 `include/`；
4. 使用 C++17 或更高语言标准重新生成。

也可以在 Visual Studio Developer Command Prompt 中直接编译：

```bat
cl /std:c++17 /O2 /EHsc /Iinclude ^
   src\main.cpp src\particles.cpp src\random.cpp src\system.cpp ^
   /Fe:2d_hard_rod.exe
```

## 运行

由于程序使用固定的相对输入文件名，推荐建立独立运行目录，避免模拟结果散落在源码目录中。

### Linux / macOS

```bash
mkdir -p run
cp 2d_hard_rod run/
cp input/initial.txt input/initial1.txt run/
cd run
./2d_hard_rod
```

### Windows PowerShell

```powershell
New-Item -ItemType Directory -Force run
Copy-Item .\2d_hard_rod.exe .\run\
Copy-Item .\input\initial.txt, .\input\initial1.txt .\run\
Set-Location .\run
.\2d_hard_rod.exe
```

高密度 NPT 压缩和自由能采样的计算量较大。正式批量计算时，建议使用 Release/O2 优化版本，并将不同参数点放入独立目录运行，避免输出文件互相覆盖。

## 输出文件

| 文件 | 内容 |
| --- | --- |
| `snap.dump` | 初始低密度随机构型 |
| `p.txt` | 压力退火过程中的阶段性构型 |
| `structure.txt` | 各堆积率阶段经过 NVT 松弛后的构型 |
| `final.dump` | 达到目标堆积率后写出的参考构型 |
| `k_out1.dump`～`k_out3.dump` | 三次重复中不同弹簧系数下的构型轨迹 |
| `H_out1.dump`～`H_out3.dump` | `eta` 与每粒子平均弹簧能 |
| `MSD1.dump`～`MSD3.dump` | 平移和取向均方位移及加权和 |

### `H_out*.dump`

每行包含：

```text
eta  average_spring_energy_per_particle
```

其中 `eta = log10(zeta)`。

### `MSD*.dump`

每行包含：

```text
log10(k_x)  k_x  k_theta  position_MSD  orientation_MSD  weighted_sum
```

最后一列为：

$$
k_x\langle|\Delta\mathbf r|^2\rangle
+k_\theta\langle\sin^2(\Delta\theta)\rangle.
$$

### 构型文件格式

构型采用 LAMMPS dump 风格，每个粒子包含：

```text
id type x y z theta
c_shape[1] c_shape[2] c_shape[3]
c_orient[1] c_orient[2] c_orient[3] c_orient[4]
lap
```

- `x y z`：粒子中心位置，其中二维体系的 `z=0`；
- `theta`：平面内取向角；
- `c_shape`：粒子半径与长度信息；
- `c_orient`：用于可视化的四元数；
- `type=1`：正常无重叠粒子；
- `type=2`：输出时检测到重叠或越界的粒子；
- `lap`：发生重叠时返回的相关编号或边界标记，无重叠时为 `-1`。

这些文件可进一步使用 OVITO 或 Python 脚本进行构型可视化和定量分析。

## 核心类与函数

| 类或函数 | 作用 |
| --- | --- |
| `Vec2` | 二维向量运算、投影、旋转和归一化 |
| `RigidRod` | 保存粒子中心、取向、长度、半径和端点 |
| `CheckCollision()` | 对称检查两根二维球柱是否重叠 |
| `System::CheckBoundary()` | 判断粒子是否越过内外圆形边界 |
| `System::mc_npt()` | 压力退火、等效体积移动及高密度构型生成 |
| `System::mc_nvt_fe()` | 扫描弹簧系数并记录自由能积分数据 |
| `System::mc_nvt_fe_pure()` | 固定弹簧系数下的 NVT 蒙特卡洛采样 |
| `System::output()` | 写出 LAMMPS dump 风格构型 |

## 当前实现注意事项

为了保证结果可复现，使用前请特别检查以下几点：

1. `src/main.cpp` 会从当前工作目录读取 `initial.txt` 和 `initial1.txt`，不会自动进入 `input/` 目录查找。
2. `initial1.txt` 中的 `annealing_step_fe` 已被读取，但当前 `mc_nvt_fe()` 调用传入的仍是 `initial.txt` 中的 `annealing_step`。如需让第 6 个参数生效，应将：

   ```cpp
   test.mc_nvt_fe(annealing_step, beta_val);
   ```

   修改为：

   ```cpp
   test.mc_nvt_fe(annealing_step_fe, beta_val);
   ```

3. 自由能读取函数目前将 dump 中的 `NUMBER OF ATOMS` 减 1，这是早期输出额外边界粒子的格式所遗留的逻辑；但当前 `output()` 已不再写出该额外粒子。正式计算前应统一写入和读取约定，防止少读取一根棒。
4. `P_end=0.300`、目标堆积率 `0.75`、最小弹簧系数 `1e-6` 和对数间隔 `0.1` 目前写在源代码中，而不是全部由输入文件控制。
5. 随机数由 `std::random_device` 初始化，当前没有外部固定随机种子的接口。若需要严格复现实验，应增加 seed 输入并记录每次运行的种子。
6. 模拟输出默认写入当前目录，多组参数并行运行时必须使用不同工作目录。

## 后处理建议

本仓库负责生成构型和自由能采样数据。典型的后续工作包括：

- 使用 OVITO 检查粒子重叠、边界接触和整体构型；
- 计算局域向列序参量及取向畴；
- 根据团簇连通性、边界跨越性和剩余畴的空间分布分类构型；
- 对 `H_out*.dump` 进行数值积分；
- 对三次重复结果计算平均值、标准差和误差棒；
- 仅在相同 $R/L$、$L/D$、$N$ 和参考约定下比较每粒子相对自由能。

## 研究用途说明

该代码用于计算物理研究和方法开发，目前仍包含部分硬编码参数及历史格式兼容逻辑。将其用于大规模生产计算前，建议先对小体系完成以下验证：

- 初始化构型无重叠；
- 所有移动均满足硬核和边界约束；
- 压缩过程中堆积率单调且合理；
- 高耦合端位置和取向涨落符合预期；
- 更换积分网格、MC 步数和随机种子后结果在误差范围内稳定。

## 作者

- 陈艳霞
- 南开大学
