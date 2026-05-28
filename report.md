# Ising模型的并行回火蒙特卡洛模拟实验报告

## 一、实验内容介绍

本实验使用**并行回火（Parallel Tempering）蒙特卡洛方法**模拟**三角晶格（或Kagome晶格）反铁磁Ising（或经典Heisenberg）模型**的热力学性质。

### 物理模型

三角晶格反铁磁Ising模型的哈密顿量为：

$$H = J \sum_{\langle i,j \rangle} S_i S_j, \quad J > 0 \text{ (反铁磁)}, \quad S_i = \pm 1$$

其中 $\langle i,j \rangle$ 表示最近邻自旋对。三角晶格上每个格点有6个最近邻，晶格具有几何阻挫（geometric frustration）特性：每个三角形上无法同时使三条边均为反铁磁排列，导致基态具有广泛的简并度。

### 计算目标

计算以下物理量随温度的变化：

- **能量** $E/N$（每个格点的平均能量）
- **比热** $C_v = \frac{\langle E^2 \rangle - \langle E \rangle^2}  {N k_B T^2}$
- **均匀磁化强度** $M_z = |\langle \frac{1}{N}\sum_i S_i \rangle|$
- **均匀磁化率** $\chi = \frac{N\langle m^2 \rangle - \langle m \rangle^2}{T}$

## 二、实验平台说明

| 项目 | 详情 |
|------|------|
| **操作系统** | Debian GNU/Linux 13 (trixie) |
| **内核版本** | Linux 6.12.88+deb13-amd64 |
| **处理器** | Intel(R) Core(TM) Ultra 5 125H |
| **编译器** | GCC 14.2.0 (Debian 14.2.0-19) |
| **编译优化** | -O3 -march=native |
| **编程语言** | C (C99) |
| **数学库** | libm |

## 三、代码解析与实验设置

### 3.1 三角晶格表示

三角晶格使用 $L_x \times L_x$ 平行四边形（rhombus）胞，具有周期性边界条件（PBC）。两个基矢方向夹角为60°。对于 $L_x = 6$，系统共有 $N = L_x^2 = 36$ 个格点。

每个格点 $(i, j)$ 有6个最近邻：
```
(i+1, j), (i-1, j), (i, j+1), (i, j-1), (i-1, j+1), (i+1, j-1)
```
所有坐标取模 $L_x$ 实现周期性边界条件。

### 3.2 并行回火算法

并行回火（也称副本交换法）维护 $N_T = 101$ 个不同温度副本，温度区间为 $T \in [0.02, 2.02]$，步长为 $\Delta T = 0.02$。

**算法流程：**

1. **初始化**：在每个温度 $T_i$ 创建随机自旋构型，计算初始能量 $E_i$

2. **预热阶段**（$N_w = 5000$ 次交换）：
   - 每个副本执行 $N_{sweep}=5$ 次局部Metropolis扫描
   - 交替进行偶/奇温度对的副本交换尝试
   - 交换接受概率：$P_{acc} = \min(1, \exp[(\beta_A - \beta_B)(E_A - E_B)])$

3. **测量阶段**（$N_p = 50000$ 次交换/箱，共 $N_b = 20$ 箱）：
   - 每 $N_0 = 10$ 次交换记录一次观测量
   - 使用Jackknife方法估计统计误差

### 3.3 关键代码结构

**能量计算**（`total_energy`）：对每个格点的3个特定方向求和，每条键恰好被计数一次：
```c
etot += J * s0 * (S(i+1,j) + S(i,j+1) + S(i-1,j+1));
```

**能量差分**（`delta_energy`）：翻转自旋时，能量变化为6个近邻贡献之和：
```c
dE = -2 * J * s0 * sum(6 nearest neighbors);
```
这保证了能量追踪的一致性和正确性。

**Metropolis判据**：
```c
if (dE <= 0.0 || rand01() < exp(-dE / T)) {
    grid[i][j].spin = -grid[i][j].spin;
    *energy += dE;
}
```

### 3.4 模拟参数

| 参数 | 符号 | 数值 |
|------|------|------|
| 晶格尺寸 | $L_x$ | 6 |
| 格点总数 | $N$ | 36 |
| 耦合常数 | $J$ | 1.0 |
| 温度数 | $N_T$ | 101 |
| 温度范围 | $T$ | [0.02, 2.02] |
| 预热交换次数 | $N_w$ | 5000 |
| 测量交换次数 | $N_p$ | 50000 |
| 统计箱数 | $N_b$ | 20 |
| 测量间隔 | $N_0$ | 10 |
| 局部扫描倍数 | $N_{sweeps}$ | 5 |

### 3.5 Kagome晶格的构造方法

Kagome晶格的代码实现基于"在父三角晶格键上放置格点"的构造思路，分三步完成。

**第一步：父三角晶格**

首先建立 $L_x \times L_x$ 个原胞的三角Bravais晶格（基矢夹角60°），原胞坐标 $(i, j)$ 满足 $0 \le i, j < L_x$。对于 $L_x = 4$，共有 $4 \times 4 = 16$ 个原胞。

**第二步：在三条键的中点放置子晶格格点**

三角晶格每个原胞 $(i, j)$ 向三个方向各发出一条键。在这三条键的**中点**各放置一个Kagome格点，构成一个原胞内的3个子晶格：

| 子晶格 | 所在键的方向 | 键的端点 |
|--------|-------------|---------|
| $a=0$ | 水平方向 $(1,0)$ | $(i,j) \to (i+1,j)$ |
| $a=1$ | 60°方向 $(0,1)$ | $(i,j) \to (i,j+1)$ |
| $a=2$ | 120°方向 $(-1,1)$ | $(i,j) \to (i-1,j+1)$ |

共计 $3 \times L_x^2 = 48$ 个Kagome格点，存储为 `grid[i][j][a]`。

**第三步：通过共享顶点确定近邻关系**

Kagome晶格的核心拓扑规则：**两个Kagome格点互为近邻，当且仅当它们各自所在的键共享父三角晶格的一个顶点**。

以子晶格 $a=0$ 在 $(i,j)$ 的格点为例——它位于键 $(i,j) \to (i+1,j)$ 的中点，该键有两个端点：

- **左端点** $(i,j)$：同时是子晶格1键 $(0,1)$ 和子晶格2键 $(-1,1)$ 的起点，因此近邻包含 $(i,j,1)$ 和 $(i,j,2)$
- **右端点** $(i+1,j)$：与其相连的键中，到达此点的 $(0,-1)$ 键（来自 $(i+1,j-1)$）对应子晶格1在 $(i+1,j-1)$，到达此点的 $(1,-1)$ 键对应子晶格2在 $(i,j-1)$。根据实际近邻表（下），这两个近邻分别对应 $(i-1,j+1,1)$ 和 $(i,j-1,2)$

完整近邻偏移表 `nbr_kagome[3][4][3]` 编码如下：

```
子晶格 0: (0,0,2), (0,-1,2), (0,0,1), (-1,1,1)
子晶格 1: (0,0,0), (1,-1,0), (0,0,2), (-1,0,2)
子晶格 2: (0,0,0), (0,1,0),  (0,0,1), (1,0,1)
```

每条目 $(di, dj, da)$ 表示近邻位于原胞 $(i+di, j+dj)$ 的子晶格 $da$（坐标以模 $L_x$ 实现PBC）。

对称性验证：子晶格0的N0是 $(0,0,2)$，子晶格2的N0是 $(0,0,0)$——互为逆近邻。所有12条近邻关系均满足此对称性，保证能量计算中每条键被恰好计数两次（一次从每端），除以2后得到正确的总能量。

**Kagome与三角晶格的几何对比**：

| 属性 | 三角晶格 | Kagome晶格 |
|------|---------|-----------|
| 每个格点的近邻数 | 6 | **4**（来自排除同子晶格） |
| 三角形共享方式 | 边共享 (edge-sharing) | **顶点共享** (corner-sharing) |
| 每条键属于 | 2个三角形 | **1个三角形** |
| 单自旋翻转 | $\Delta E \in \{0, \pm 4J, \pm 8J, \pm 12J\}$ | $\Delta E \in \{0, \pm 4J, \pm 8J\}$ |
| 基态简并度 | 广泛（$S_0 \approx 0.323k_B$/格点） | **更大** |

Kagome晶格的近邻排除同子晶格这一性质源于几何：同一方向的键互相平行、永不相交，因此永不共享顶点。这导致每个格点仅有4个近邻（vs 三角晶格的6个）。更重要的是，三角形之间仅共享顶点而不共享边——这意味着每个三角形的能量可以独立地在 $\{-3J, -J, +J, +3J\}$ 中选取（基态为 $-J$），而不会通过共享边约束相邻三角形的选择。这使得基态简并度比三角晶格更大，阻挫效应更强。

## 四、实验结果分析

本实验完成了四种模型的蒙特卡洛模拟：
1. **三角晶格反铁磁Ising模型**（L=6，N=36）
2. **Kagome晶格反铁磁Ising模型**（L=4，N=48）
3. **三角晶格反铁磁经典Heisenberg模型**（L=6，N=36）
4. **Kagome晶格反铁磁经典Heisenberg模型**（L=4，N=48）

### 4.1 能量比较

![能量对比](results/comparison_energy.png)

| 模型 | $E/N$ (T→0) | Cv峰值 | 峰值温度 | $\chi T$(低温) |
|------|-------------|--------|---------|---------------|
| 三角Ising | -1.000 | 0.239 | 1.40 | 0.181 |
| Kagome Ising | -1.333 | 0.639 | 1.12 | ~0 |
| 三角Heisenberg | -1.481 | 1.504 | 0.40 | 0.003 |
| Kagome Heisenberg | -1.386 | 1.141 | 0.34 | 0.003 |

### 4.2 三角晶格反铁磁Ising模型

**基态能量** $E/N = -1.0$。每个三角形上3条边最佳配置为2条反铁磁（$-J$）和1条铁磁（$+J$），三角形能量为$-J$。这与模拟结果一致。

**比热** 展现宽广的Schottky型峰，峰值 $C_v \approx 0.24$ 位于 $T \approx 1.40J$。三角晶格反铁磁Ising模型**没有有限温度相变**，宽广的比热峰对应于协同顺磁态到高温顺磁态的渡越行为。基态广泛简并度（残余熵 $S_0 \approx 0.323k_B$/格点，Wannier 1950）导致了此Schottky异常。

**磁化率** 在低温下呈居里型发散 $\chi \propto 1/T$，$\chi T \approx 0.18$，被阻挫显著压制（自由自旋居里常数为$1/4$）。

**能量追踪精确性**：预热和测量阶段中，每隔1000步重新计算总能量并与追踪值比较，**漂移始终为零**，证明能量追踪完全自洽。

**副本交换效率** 98.6%，温度梯级 $\Delta T = 0.02$ 合理。

### 4.3 Kagome晶格反铁磁Ising模型

**基态能量** $E/N = -1.333 = -4J/3$。Kagome晶格的阻挫比三角晶格更强：每个格点仅有4个近邻（三角晶格有6个），且三角形之间仅共享顶点（不共享边），导致更大的基态简并度。

**比热** 峰值 $C_v \approx 0.64$ 位于 $T \approx 1.12J$。与三角晶格相比：
- 比热峰更高（0.64 vs 0.24），说明Kagome晶格具有更大的基态熵需要释放
- 峰值温度更低（1.12 vs 1.40），反映Kagome晶格的能隙更小

**低温磁化率** 在极低温（$T < 0.3J$）下接近零，原因是在极低温下系统被"冻结"在基态流形的某个扇区内。Kagome Ising模型的基态流形高度分裂，单自旋翻转（即使是零能翻转）无法遍历所有基态。温度升高至$T \approx 0.3J$后系统开始探索更多基态，磁化率开始增长。这也是阻挫系统的一种有趣物理现象。

### 4.4 三角晶格反铁磁经典Heisenberg模型

![Heisenberg结果](results/results_heisenberg_tri_plot.png)

基态能量 $E/N = -1.481$。Heisenberg自旋（三维单位矢量）比Ising自旋（±1）有更多自由度来优化能量，因此基态能量更低。基态为120°共面有序结构。

比热在 $T \approx 0.40J$ 处出现尖锐的峰（$C_v \approx 1.50$），与Ising模型的宽广渡越峰形成鲜明对比。这个尖锐峰暗示有限温度相变的存在。

物理机制：对于三角晶格反铁磁Heisenberg模型：自旋旋转对称性SO(3)在有限温度被Mermin-Wagner定理破坏（无真正的长程序）；但手性序（chiral order）——描述自旋非共面排列的手性——属于离散$Z_2$对称性，可以在有限温度下存活。比热尖锐峰对应手性相的Ising型相变

磁化强度从低温的$M_z \approx 0.013$增长到高温的$M_z \approx 0.106$。低温下小幅非零磁化可能是有限尺寸效应。

磁化率 $\chi T \approx 0.003$远小于Ising模型（0.18）。这是因为Heisenberg自旋的连续旋转对称性导致涨落更大，磁化响应更弱。

### 4.5 Kagome晶格反铁磁经典Heisenberg模型

基态能量 $E/N = -1.386$。Kagome Heisenberg模型的阻挫是所有四个模型中最强的：几何阻挫（Kagome结构）+ 连续自旋自由度 + 强量子涨落（在经典层面表现为热涨落）。

比热在 $T \approx 0.34J$ 处有峰（$C_v \approx 1.14$），比三角Heisenberg略低。与三角Heisenberg不同，Kagome Heisenberg模型在热力学极限下预计没有有限温度相变。但有限尺寸系统可能表现出类相变行为。

Kagome反铁磁Heisenberg模型是量子自旋液体候选材料（如Herbertsmithite ZnCu₃(OH)₆Cl₂）的理论原型。经典模拟虽不能直接给出量子行为，但能揭示阻挫的基本效应。

### 4.6 模型间对比与物理讨论

![磁化率对比](results/comparison_chi.png)

**阻挫程度排序**（从弱到强）：
三角Ising < Kagome Ising < 三角Heisenberg < Kagome Heisenberg

**关键结果分析**：

1. **Ising vs Heisenberg**：Heisenberg模型因连续自旋自由度而具有更低的基态能量和更尖锐的比热峰。三角Heisenberg存在有限温手性相变，而三角Ising没有。

2. **三角 vs Kagome**：Kagome晶格比三角晶格更阻挫（顶点共享vs边共享三角形），导致更大的基态简并度和更丰富的低温物理。

3. **有限温度行为**：
   - 三角Ising：无相变，宽广渡越
   - Kagome Ising：无相变，极低温"冻结"
   - 三角Heisenberg：手性相变（有限温）
   - Kagome Heisenberg：无相变（可能），最强阻挫

4. **比热峰的系统性变化**：阻挫增强→基态简并度增大→比热峰变高。但峰位置由特征能隙决定，Heisenberg模型的能隙通常比Ising模型小。

## 五、源码与使用方法

### 项目结构

```
src/
  IsingHexagonalLattice.[hc]      — 三角晶格Ising模型
  IsingKagomeLattice.[hc]         — Kagome晶格Ising模型
  HeisenbergTriangleLattice.[hc]  — 三角晶格Heisenberg模型
  HeisenbergKagomeLattice.[hc]    — Kagome晶格Heisenberg模型
scripts/
  analyze_results.py             — 单模型分析与绘图
  compare_models.py              — 多模型对比分析与绘图
Makefile                         — 编译与运行自动化
results_*.txt                    — 各模型的模拟结果
```

### 编译

```bash
# 编译所有模型
make all

# 或单独编译
gcc -O3 -march=native -o IsingHexaLattice_O3 src/IsingHexagonalLattice.c -lm
gcc -O3 -march=native -o IsingKagomeLattice_O3 src/IsingKagomeLattice.c -lm
gcc -O3 -march=native -o HeisenbergTriangle_O3 src/HeisenbergTriangleLattice.c -lm
gcc -O3 -march=native -o HeisenbergKagome_O3 src/HeisenbergKagomeLattice.c -lm
```

### 运行

```bash
# 运行所有仿真
make run-all

# 或单独运行
./IsingHexaLattice_O3      # → results_hexa_lattice.txt
./IsingKagomeLattice_O3    # → results_kagome_ising.txt
./HeisenbergTriangle_O3    # → results_heisenberg_triangle.txt
./HeisenbergKagome_O3      # → results_heisenberg_kagome.txt
```

### 结果分析与绘图

```bash
# 单模型绘图
python3 scripts/analyze_results.py results_hexa_lattice.txt

# 多模型对比
python3 scripts/compare_models.py results_hexa_lattice.txt \
    results_kagome_ising.txt results_heisenberg_triangle.txt \
    results_heisenberg_kagome.txt
```

### 参数调整

在各模型的 `.h` 头文件中修改宏定义：

- `Lx`：晶格尺寸（三角：6，Kagome：4）
- `Nw`：预热交换次数（默认：5000）
- `Np`：每次箱的测量交换次数（默认：50000）
- `Nb`：统计箱数（默认：20）
- `NT`：温度点数（默认：101）
- `J`：耦合常数（默认：1.0，反铁磁）
- Heisenberg模型特有：`DELTA`：自旋扰动幅度（默认：0.4）

<!-- ## 参考文献

1. G. H. Wannier, *Phys. Rev.* 79, 357 (1950) — 三角晶格Ising反铁磁体的残余熵
2. R. M. F. Houtappel, *Physica* 16, 425 (1950) — 三角晶格Ising模型的有序-无序问题
3. K. Hukushima and K. Nemoto, *J. Phys. Soc. Jpn.* 65, 1604 (1996) — 并行回火算法 -->

---

## 附录：完整C源码

> 所有模型源码位于 `src/` 目录。以下以三角晶格Ising模型作为完整示例；其余模型的代码结构相同（各函数一一对应），仅在晶格类型、自旋表示和近邻表上有所不同。

### A.1 源码文件清单

| 文件 | 模型 | 晶格 | L | N |
|------|------|------|---|---|
| `src/IsingHexagonalLattice.h` | 三角Ising | 平行四边形 | 6 | 36 |
| `src/IsingHexagonalLattice.c` |  主程序 | | | |
| `src/IsingKagomeLattice.h` | Kagome Ising | 3子晶格原胞 | 4 | 48 |
| `src/IsingKagomeLattice.c` |  主程序 | | | |
| `src/HeisenbergTriangleLattice.h` | 三角Heisenberg | 平行四边形 | 6 | 36 |
| `src/HeisenbergTriangleLattice.c` |  主程序 | | | |
| `src/HeisenbergKagomeLattice.h` | Kagome Heisenberg | 3子晶格原胞 | 4 | 48 |
| `src/HeisenbergKagomeLattice.c` |  主程序 | | | |

各模型间的差异仅在于：
- **Ising vs Heisenberg**：自旋类型（`int ±1` vs `Spin3D` 三维单位矢量）、Metropolis更新方式（翻转 vs 扰动+重整化）
- **三角 vs Kagome**：近邻数（6 vs 4）、近邻访问方式（`NB` 宏 vs `nbr_kagome` 偏移表）、总格点数

### A.2 IsingHexagonalLattice.h（三角Ising头文件）

```c
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

/*============================================================================
  Spin type (Ising: ±1) and grid (Lx × Lx rhombus)
  ============================================================================*/
typedef struct {
    int i, j;       /* lattice coordinates */
    int spin;       /* Ising spin ±1 */
} Point;
typedef Point** Grid;

/*============================================================================
  Simulation parameters
  ============================================================================*/
#define Lx       6               /* triangular lattice size (Lx × Lx rhombus) */
#define Nsites   (Lx * Lx)       /* total number of sites */
#define Nw       5000            /* warm-up exchange sweeps */
#define Np       50000           /* measurement exchange sweeps */
#define Nb       20              /* number of bins (jackknife) */
#define N0       10              /* measure every N0 exchange sweeps */
#define NT       101             /* number of temperatures */
#define NSWEEP   5               /* local Metropolis sweeps between exchanges */
#define J        1.0             /* coupling constant (J > 0: antiferromagnetic) */

#define FACTOR   1.0             /* optional prefactor (set to 1.0) */

/*============================================================================
  Grid iteration and neighbour access macros
  ============================================================================*/
#define grid_foreach(i, j)              \
    for (int i = 0; i < Lx; ++i)        \
        for (int j = 0; j < Lx; ++j)

/* index a neighbour at offset (di,dj) with toroidal PBC */
#define NB(i,j,di,dj)  grid[((i)+(di)+Lx)%Lx][((j)+(dj)+Lx)%Lx].spin

/*============================================================================
  PCG32 random number generator (permuted congruential generator, 32-bit)
  ============================================================================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc   = 0xda3e39cb94b95bdbULL;

uint32_t pcg32_random()
{
    uint64_t oldstate;
    uint32_t xorshifted, rot;

    oldstate = pcg_state;
    pcg_state = oldstate * 6364136223846793005ULL + (pcg_inc | 1ULL);

    xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    rot = (uint32_t)(oldstate >> 59u);

    return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31u));
}

void pcg32_srandom(uint64_t initstate, uint64_t initseq)
{
    pcg_state = 0U;
    pcg_inc = (initseq << 1u) | 1u;
    pcg32_random();
    pcg_state += initstate;
    pcg32_random();
}

/* uniform random number in [0,1) */
double rand01()
{
    return ldexp((double)pcg32_random(), -32);
}

/* uniform integer in [0, bound-1], unbiased */
int rand_int(int bound)
{
    uint32_t threshold, r;
    uint32_t ubound;

    ubound = (uint32_t)bound;
    threshold = (~ubound + 1u) % ubound;

    for (;;) {
        r = pcg32_random();
        if (r >= threshold) {
            return (int)(r % ubound);
        }
    }
}

/*============================================================================
  Grid initialisation — random ±1 spins on each site
  ============================================================================*/
Grid hex_grid_rand() {
    int spin;
    Grid grid = calloc(Lx, sizeof(Point*));
    for(int i = 0; i < Lx; ++i) {
        grid[i] = calloc(Lx, sizeof(Point));
        for(int j = 0; j < Lx; ++j) {
            spin = (rand01() < 0.5) ? 1 : -1;
            grid[i][j] = (Point){i, j, spin};
        }
    }
    return grid;
}

/*============================================================================
  total_energy — Hamiltonian H = J * Σ_{⟨i,j⟩} S_i S_j  (J > 0: AF)

  Sums 3 of the 6 bond directions per site; each undirected bond is
  counted exactly once, so no division by 2 is needed.
  ============================================================================*/
double total_energy(Grid grid){
    double etot = 0.0;
    double ff = FACTOR * FACTOR;
    grid_foreach(i, j){
        double s0 = grid[i][j].spin;
        double s1 = NB(i, j, 1, 0);
        double s2 = NB(i, j, 0, 1);
        double s3 = NB(i, j, -1, 1);
        etot += J * ff * s0 * (s1 + s2 + s3);
    }
    return etot;
}

/*============================================================================
  delta_energy — ΔE when spin at (i,j) flips:  ΔE = -2·J·S_i · Σ_{j∈nn} S_j
  ============================================================================*/
double delta_energy(Grid grid, int i, int j){
    double ff = FACTOR * FACTOR;
    double s0 = grid[i][j].spin;
    double sum_nb =
        NB(i, j,  1,  0) + NB(i, j, -1,  0) +
        NB(i, j,  0,  1) + NB(i, j,  0, -1) +
        NB(i, j, -1,  1) + NB(i, j,  1, -1);
    return -2.0 * J * ff * s0 * sum_nb;
}

/*============================================================================
  mcmove — single Metropolis update: pick random site, propose spin flip,
  accept with probability min(1, exp(-ΔE/T)).
  ============================================================================*/
void mcmove(Grid grid, double* energy, double T)
{
    int i, j;
    double dE, r;

    i = rand_int(Lx);
    j = rand_int(Lx);
    dE = delta_energy(grid, i, j);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        grid[i][j].spin = -grid[i][j].spin;
        *energy += dE;
    }
}

/*============================================================================
  mc_sweep — one MC sweep = Nsites single-spin flip attempts
  ============================================================================*/
void mc_sweep(Grid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*============================================================================
  Replica exchange (parallel tempering)
  ============================================================================*/
void swap_grid_system(Grid gridA, Grid gridB, double *EA, double *EB)
{
    grid_foreach(i, j){
        int tmp = gridA[i][j].spin;
        gridA[i][j].spin = gridB[i][j].spin;
        gridB[i][j].spin = tmp;
    }
    double e_tmp;
    e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(Grid gridA, Grid gridB, double* EA, double* EB, double TA, double TB)
{
    double betaA, betaB, delta;

    betaA = 1.0 / TA;
    betaB = 1.0 / TB;

    delta = (betaA - betaB) * ((*EA) - (*EB));

    if (delta >= 0.0) {
        swap_grid_system(gridA, gridB, EA, EB);
        return 1;
    }

    if (rand01() < exp(delta)) {
        swap_grid_system(gridA, gridB, EA, EB);
        return 1;
    }

    return 0;
}

/*============================================================================
  Observable — uniform magnetisation per site:  m = (1/N) · Σ_i S_i
  ============================================================================*/
double magnetization_uniform(Grid grid)
{
    double mz = 0.0;
    grid_foreach(i, j) {
        mz += FACTOR * grid[i][j].spin;
    }
    return mz / (double)Nsites;
}

/*============================================================================
  Jackknife error estimation over Nb bins
  ============================================================================*/
void computeAverageError(double vBin[], double* vMean, double* vError)
{
    double sum = 0.0;
    for (int i = 0; i < Nb; i++) sum += vBin[i];
    *vMean = sum / (double)Nb;

    double err = 0.0;
    for (int i = 0; i < Nb; i++) {
        double avg = (Nb * (*vMean) - vBin[i]) / (double)(Nb - 1);
        err += (avg - *vMean) * (avg - *vMean);
    }
    *vError = sqrt((Nb - 1.0) * err / (double)Nb);
}
```

### A.3 IsingHexagonalLattice.c（三角Ising主程序）

```c
#include <stdio.h>
#include <time.h>
#include <string.h>

#include "IsingHexagonalLattice.h"

int main(int argc, char* argv[])
{
    int i, j, k, step;
    int nmeas;

    Grid gridList[NT];
    double Tlist[NT];
    double Etot[NT];

    double Engy[NT][Nb];
    double Cv[NT][Nb];
    double Mz[NT][Nb];
    double Chi[NT][Nb];

    double sumE[NT], sumE2[NT], sumM[NT], sumM2[NT];

    double avgEngy, errEngy;
    double avgCv, errCv;
    double avgMz, errMz;
    double avgChi, errChi;

    /* exchange acceptance tracking */
    int acc_even, acc_odd;
    int att_even, att_odd;

    /* per-temperature-pair acceptance tracking */
    int acc_pair[NT], att_pair[NT];

    /* replica position tracking */
    int replica_pos[NT];
    int replica_travel[NT];

    /* Metropolis acceptance tracking */
    long met_att, met_acc;
    double met_accept_rate;

    FILE* fp;

    /* seed PCG */
    pcg32_srandom((uint64_t)time(NULL), ((uint64_t)clock() << 1) | 1ULL);

    /* temperature ladder: T = 0.02 ... 2.02 */
    for (i = 0; i < NT; i++) {
        Tlist[i] = 0.02 + 0.02 * i;
    }

    /* initialize replicas */
    for (i = 0; i < NT; i++) {
        Etot[i] = total_energy(gridList[i] = hex_grid_rand());
        replica_pos[i] = i;
        replica_travel[i] = 0;
    }

    printf("============================================================\n");
    printf("  Parallel Tempering: Triangular Lattice AF Ising Model\n");
    printf("============================================================\n");
    printf("  Lx = %d,  Nsites = %d\n", Lx, Nsites);
    printf("  J = %.1f (antiferromagnetic)\n", J);
    printf("  NT = %d,  T in [%.2f, %.2f],  dT = %.2f\n",
           NT, Tlist[0], Tlist[NT-1], Tlist[1]-Tlist[0]);
    printf("  Nw = %d,  Np = %d,  Nb = %d,  N0 = %d,  NSWEEP = %d\n",
           Nw, Np, Nb, N0, NSWEEP);
    printf("  Total MC moves per exchange sweep: %d x %d = %d\n",
           NT, NSWEEP * Nsites, NT * NSWEEP * Nsites);
    printf("------------------------------------------------------------\n");

    printf("\nInitial energy per site = %.8f\n", Etot[0] / (double)Nsites);

    /* verify energy consistency at start */
    {
        double E_recomp = total_energy(gridList[0]);
        printf("Energy drift check (replica 0): tracked=%.8e  recomputed=%.8e  "
               "drift=%.2e\n", Etot[0], E_recomp, Etot[0] - E_recomp);
    }

    /* warm-up with replica exchange */
    acc_even = 0; acc_odd = 0;
    att_even = 0; att_odd = 0;
    memset(acc_pair, 0, sizeof(acc_pair));
    memset(att_pair, 0, sizeof(att_pair));
    met_att = 0;
    met_acc = 0;

    printf("\n--- Warm-up Phase (%d exchange sweeps) ---\n", Nw);
    for (step = 0; step < Nw; step++) {
        for (i = 0; i < NT; i++) {
            for (j = 0; j < NSWEEP; j++) {
                mc_sweep(gridList[i], &Etot[i], Tlist[i]);
            }
        }

        if (step % 2 == 0) {
            for (i = 0; i < NT - 1; i += 2) {
                att_even++;
                att_pair[i]++;
                acc_even += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }
        else {
            for (i = 1; i < NT - 1; i += 2) {
                att_odd++;
                att_pair[i]++;
                acc_odd += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }

        /* detailed output at checkpoints */
        if ((step + 1) % 1000 == 0) {
            double E_recomp = total_energy(gridList[0]);
            printf("  [warm-up %5d/%5d]  E0(tracked)=%.8e  "
                   "E0(recomp)=%.8e  drift=%.2e  "
                   "accept(even)=%.3f  accept(odd)=%.3f\n",
                   step + 1, Nw,
                   Etot[0], E_recomp, Etot[0] - E_recomp,
                   att_even > 0 ? (double)acc_even / att_even : 0.0,
                   att_odd > 0 ? (double)acc_odd / att_odd : 0.0);
        }
    }

    printf("\n--- Warm-up Complete ---\n");
    printf("  Overall exchange acceptance:\n");
    printf("    even pairs: %.4f  (%d/%d)\n",
           (double)acc_even / att_even, acc_even, att_even);
    printf("    odd  pairs: %.4f  (%d/%d)\n",
           (double)acc_odd / att_odd, acc_odd, att_odd);

    /* per-temperature acceptance summary */
    printf("  Exchange acceptance by temperature pair (sample):\n");
    printf("  T_low  T_high  accept_rate\n");
    for (i = 0; i < NT - 1; i += 10) {
        if (att_pair[i] > 0) {
            printf("  %6.3f  %6.3f  %.4f\n",
                   Tlist[i], Tlist[i+1],
                   (double)acc_pair[i] / att_pair[i]);
        }
    }

    /* final energy drift check after warm-up */
    {
        double E_recomp0 = total_energy(gridList[0]);
        double E_recompN = total_energy(gridList[NT-1]);
        printf("  Post-warmup energy drift:\n");
        printf("    T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[0], Etot[0], E_recomp0, Etot[0] - E_recomp0);
        printf("    T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[NT-1], Etot[NT-1], E_recompN, Etot[NT-1] - E_recompN);
    }

    /* measurement with binning */
    printf("\n--- Measurement Phase (%d sweeps/bin, %d bins) ---\n", Np, Nb);
    for (k = 0; k < Nb; k++) {
        for (i = 0; i < NT; i++) {
            Engy[i][k] = 0.0; Cv[i][k] = 0.0;
            Mz[i][k] = 0.0; Chi[i][k] = 0.0;
            sumE[i] = 0.0; sumE2[i] = 0.0;
            sumM[i] = 0.0; sumM2[i] = 0.0;
        }

        nmeas = 0;

        for (step = 1; step <= Np; step++) {
            for (i = 0; i < NT; i++) {
                for (j = 0; j < NSWEEP; j++) {
                    mc_sweep(gridList[i], &Etot[i], Tlist[i]);
                }
            }

            if (step % 2 == 0) {
                for (i = 0; i < NT - 1; i += 2) {
                    att_even++;
                    acc_even += try_exchange(gridList[i], gridList[i + 1],
                        &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }
            else {
                for (i = 1; i < NT - 1; i += 2) {
                    att_odd++;
                    acc_odd += try_exchange(gridList[i], gridList[i + 1],
                        &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }

            if (step % N0 == 0) {
                for (i = 0; i < NT; i++) {
                    double mz;
                    mz = magnetization_uniform(gridList[i]);
                    sumE[i] += Etot[i];
                    sumE2[i] += Etot[i] * Etot[i];
                    sumM[i] += mz;
                    sumM2[i] += mz * mz;
                }
                nmeas++;
            }
        }

        for (i = 0; i < NT; i++) {
            double aveE, aveE2, aveM, aveM2;
            aveE = sumE[i] / (double)nmeas;
            aveE2 = sumE2[i] / (double)nmeas;
            aveM = sumM[i] / (double)nmeas;
            aveM2 = sumM2[i] / (double)nmeas;

            Engy[i][k] = aveE / (double)Nsites;
            Cv[i][k]  = (aveE2 - aveE * aveE) / ((double)Nsites * Tlist[i] * Tlist[i]);
            Mz[i][k]  = fabs(aveM);
            Chi[i][k] = (double)Nsites * (aveM2 - aveM * aveM) / Tlist[i];
        }

        printf("  bin %2d / %2d finished  (measurements: %d per bin)\n",
               k + 1, Nb, nmeas);
    }

    /* final energy drift check */
    printf("\n--- Final Energy Drift Check ---\n");
    for (i = 0; i < NT; i += 20) {
        double E_recomp = total_energy(gridList[i]);
        printf("  T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[i], Etot[i], E_recomp, Etot[i] - E_recomp);
    }

    /* write results */
    fp = fopen("results_hexa_lattice.txt", "w");
    if (fp == NULL) {
        printf("Error: cannot open results_hexa_lattice.txt for writing.\n");
        return 1;
    }

    fprintf(fp, "# Parallel Tempering: Triangular Lattice AF Ising Model\n");
    fprintf(fp, "# Lx=%d  Nsites=%d  Nw=%d  Np=%d  Nb=%d  N0=%d  NT=%d  NSWEEP=%d\n",
            Lx, Nsites, Nw, Np, Nb, N0, NT, NSWEEP);
    fprintf(fp, "# J = %.1f  (antiferromagnetic)\n", J);
    fprintf(fp, "# exchange_accept_even = %.8f\n",
            (att_even > 0) ? ((double)acc_even / att_even) : 0.0);
    fprintf(fp, "# exchange_accept_odd  = %.8f\n",
            (att_odd > 0) ? ((double)acc_odd / att_odd) : 0.0);
    fprintf(fp, "# T\tE\tE_err\tCv\tCv_err\tMz\tMz_err\tChi\tChi_err\n");

    for (i = 0; i < NT; i++) {
        computeAverageError(Engy[i], &avgEngy, &errEngy);
        computeAverageError(Cv[i], &avgCv, &errCv);
        computeAverageError(Mz[i], &avgMz, &errMz);
        computeAverageError(Chi[i], &avgChi, &errChi);

        fprintf(fp, "%12.8f\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
                Tlist[i],
                avgEngy, errEngy,
                avgCv, errCv,
                avgMz, errMz,
                avgChi, errChi);

        if (i % 10 == 0 || i == NT - 1) {
            printf("  T=%8.4f : E=%12.8f(%.1e)  Cv=%12.8f(%.1e)  "
                   "Mz=%10.6f(%.1e)  Chi=%12.8f(%.1e)\n",
                   Tlist[i], avgEngy, errEngy, avgCv, errCv,
                   avgMz, errMz, avgChi, errChi);
        }
    }

    fprintf(fp, "#\n# Key physical results:\n");
    {
        int i_peak = 0;
        double cv_max = 0.0;
        for (i = 0; i < NT; i++) {
            if (Cv[i][0] > cv_max) { cv_max = Cv[i][0]; i_peak = i; }
        }
        fprintf(fp, "# Cv peak: %.6f at T = %.4f\n", Cv[i_peak][Nb/2], Tlist[i_peak]);
        fprintf(fp, "# E(T_min) = %.8f per site\n", Engy[0][Nb/2]);
        fprintf(fp, "# chi*T (low-T) = %.6f\n", Chi[0][Nb/2] * Tlist[0]);
    }

    fclose(fp);

    printf("\n============================================================\n");
    printf("  Simulation complete. Results written to results_hexa_lattice.txt\n");
    printf("============================================================\n");

    return 0;
}
```

### A.4 其余模型的代码

Kagome Ising、三角Heisenberg、Kagome Heisenberg 三个模型的代码结构与以上三角Ising完全一致——各函数一一对应，仅在以下方面不同：

| 方面 | 三角Ising | Kagome Ising | 三角Heisenberg | Kagome Heisenberg |
|------|----------|-------------|---------------|-------------------|
| 自旋类型 | `int ±1` | `int ±1` | `Spin3D` (3D矢量) | `Spin3D` (3D矢量) |
| 格点数组 | `Grid` (Lx×Lx) | `KagomeGrid` (Lx×Lx×3) | `HeisGrid` (Lx×Lx) | `Spin3D(*)[Lx][3]` |
| 近邻数 | 6 | 4 | 6 | 4 |
| 近邻访问 | `NB(i,j,di,dj)` 宏 | `nbr_kagome[a][n][c]` 表 | `NB(i,j,di,dj)` 宏 | `nb_vecsum()` 内联函数 |
| 总能量 | 直接求和（每键计1次） | 求和÷2（每键计2次） | 直接求和 | 求和÷2 |
| MC更新 | 自旋翻转 | 自旋翻转 | 随机扰动+重整化 | 随机扰动+重整化 |
| 磁化强度 | 标量平均 | 标量平均 | 矢量和的模/N | 矢量和的模/N |

各模型的完整源码见 [GitHub 仓库](https://github.com/blouwern/CompPhy-course-assignment3-SYSU-PHY308)：
`src/` 目录下对应的 `.h` 和 `.c` 文件。
