# 三角晶格反铁磁Ising模型的并行回火蒙特卡洛模拟实验报告

## 一、实验内容介绍

本实验使用**并行回火（Parallel Tempering）蒙特卡洛方法**模拟**三角晶格（六角晶格）反铁磁Ising模型**的热力学性质。

### 物理模型

三角晶格反铁磁Ising模型的哈密顿量为：

$$H = J \sum_{\langle i,j \rangle} S_i S_j, \quad J > 0 \text{ (反铁磁)}, \quad S_i = \pm 1$$

其中 $\langle i,j \rangle$ 表示最近邻自旋对。三角晶格上每个格点有6个最近邻，晶格具有几何阻挫（geometric frustration）特性：每个三角形上无法同时使三条边均为反铁磁排列，导致基态具有广泛的简并度。

### 计算目标

计算以下物理量随温度的变化：
- **能量** $E/N$（每个格点的平均能量）
- **比热** $C_v = (\langle E^2 \rangle - \langle E \rangle^2) / (N k_B T^2)$
- **均匀磁化强度** $M_z = |\langle \frac{1}{N}\sum_i S_i \rangle|$
- **均匀磁化率** $\chi = N(\langle m^2 \rangle - \langle m \rangle^2) / T$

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

## 四、实验结果分析

### 4.1 能量随温度变化

![能量-温度曲线](results_plot.png)

能量从低温 $T \to 0$ 时的 $E/N = -1.0$ 单调增加到高温 $T = 2.02$ 时的 $E/N \approx -0.74$。

**基态能量分析**：对于三角晶格反铁磁Ising模型，每个三角形上有3条边，最佳配置为2条反铁磁（能量 $-J$）和1条铁磁（能量 $+J$），每个三角形的能量为 $-J$。每个格点参与6个三角形（即6条键），每条键被2个格点共享，因此每个格点的基态能量为 $E/N = -J = -1.0$，与模拟结果一致。

高温极限下，自旋完全无序，$E/N \to 0$。模拟结果显示出正确的趋势。

### 4.2 比热分析

比热 $C_v(T)$ 展现出**宽广的Schottky型峰**，峰值位于 $T \approx 1.3J$，峰值高度约为 $C_v \approx 0.24$（以 $k_B$ 为单位）。

**物理分析**：
- 三角晶格反铁磁Ising模型**没有有限温度的相变**
- 宽广的比热峰对应于从低温协同顺磁态（cooperative paramagnet）到高温顺磁态的**渡越（crossover）**行为
- 基态的广泛简并度（残余熵 $S_0 \approx 0.323k_B$ 每格点，Wannier 1950）导致了这种Schottky异常
- 系统在 $T=0$ 时仍保持有限熵，是一种"零温临界点"行为

**与一维Ising模型对比**：一维Ising模型比热的精确解在大约 $T \approx 0.4J$ 处有一个较窄的峰且向零温处趋于零；而三角晶格反铁磁Ising模型的比热峰更宽且位置更高，反映了阻挫导致的剩余熵释放过程。

### 4.3 磁化强度和磁化率

**均匀磁化强度** $M_z \approx 0$（$\sim 10^{-3}$ 量级）在所有温度下均接近零，符合反铁磁体无净磁矩的特征。

**均匀磁化率** $\chi(T)$ 在低温下呈现**居里型发散** $\chi \propto 1/T$：
- $T = 0.02$：$\chi = 8.998$，$\chi T \approx 0.180$
- $T = 0.10$：$\chi = 1.819$，$\chi T \approx 0.182$
- 乘积 $\chi T$ 在低温极限下趋于常数

$\chi T$ 常数约为 $0.18$，远小于自由自旋的居里常数 $C = N(g\mu_B)^2 / (4k_B) = 1/4$（Ising自旋）。这种**压制效应**直接源于几何阻挫——自旋不能自由地沿外场排列而不破坏反铁磁关联。

### 4.4 副本交换效率

偶/奇温度对的交换接受率均约为 **98.6%**，表明温度梯级选择合理（$\Delta T = 0.02$ 足够小），副本在温度空间中能够自由扩散，确保了良好的遍历性。

### 4.5 物理结论

1. 三角晶格反铁磁Ising模型因几何阻挫而**不存在有限温度相变**
2. 比热展现宽广的渡越峰，对应于基态简并度的逐步释放
3. 磁化率在低温下呈居里型发散，但有效居里常数被阻挫显著压制
4. 并行回火方法有效克服了低温下的临界慢化问题

## 五、源码与使用方法

### 编译

```bash
gcc -O3 -march=native -o IsingHexaLattice_O3 src/IsingHexagonalLattice.c -lm
```

### 运行

```bash
./IsingHexaLattice_O3
```

结果输出到 `results_hexa_lattice.txt`，包含各温度的 $E/N$、$C_v$、$M_z$、$\chi$ 及其误差估计。

### 参数调整

在 `src/IsingHexagonalLattice.h` 中修改宏定义：
- `Lx`：晶格尺寸
- `Nw`：预热交换次数
- `Np`：每次箱的测量交换次数
- `NT`：温度点数
- `J`：耦合常数

<!-- ## 参考文献

1. G. H. Wannier, *Phys. Rev.* 79, 357 (1950) — 三角晶格Ising反铁磁体的残余熵
2. R. M. F. Houtappel, *Physica* 16, 425 (1950) — 三角晶格Ising模型的有序-无序问题
3. K. Hukushima and K. Nemoto, *J. Phys. Soc. Jpn.* 65, 1604 (1996) — 并行回火算法 -->

---

## 附录：完整C源码

### IsingHexagonalLattice.h（头文件）

```c
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

typedef struct{
    int i;
    int j;
    int spin;
} Point;
typedef Point** Grid;

/*========================
  Parameters
========================*/
#define Lx 6                  /* triangular lattice size (Lx x Lx rhombus) */
#define Nsites (Lx * Lx)      /* total number of sites = 36 */

#define Nw 5000               /* warm-up exchange sweeps */
#define Np 50000              /* measurement exchange sweeps */
#define Nb 20                 /* number of bins */
#define N0 10                 /* measure every N0 exchange sweeps */

#define NT 101                /* number of temperatures */
#define NSWEEP 5              /* local Metropolis sweeps between exchanges */

#define J 1.0                 /* antiferromagnetic coupling */
#define FACTOR 1.0

#define grid_foreach(i, j)              \
    for(int i = 0; i < Lx; ++i)         \
    for(int j = 0; j < Lx; ++j)

/* macro for 6 neighbours on triangular lattice with toroidal PBC */
#define NB(i,j,di,dj)  grid[((i)+(di)+Lx)%Lx][((j)+(dj)+Lx)%Lx].spin

/*========================
  PCG32 random generator
========================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc = 0xda3e39cb94b95bdbULL;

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

/*========================
  triangular lattice initialization (Lx x Lx rhombus)
========================*/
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

/*========================
  Energy: H = J * sum_{<a,b>} S_a S_b   (antiferromagnetic J>0)
  total_energy sums 3 of 6 bond directions;
  each undirected bond is counted exactly once.
========================*/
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

/* energy change if spin at (i,j) is flipped */
double delta_energy(Grid grid, int i, int j){
    double ff = FACTOR * FACTOR;
    double s0 = grid[i][j].spin;
    double sum_nb =
        NB(i, j,  1,  0) + NB(i, j, -1,  0) +
        NB(i, j,  0,  1) + NB(i, j,  0, -1) +
        NB(i, j, -1,  1) + NB(i, j,  1, -1);
    return -2.0 * J * ff * s0 * sum_nb;
}

/*========================
  One local Metropolis move
========================*/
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

/* one MC sweep = Nsites single-spin attempts */
void mc_sweep(Grid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*========================
  Replica exchange
========================*/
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

/*========================
  Observables
========================*/
double magnetization_uniform(Grid grid)
{
    double mz = 0.0;
    grid_foreach(i, j){
        mz += FACTOR * grid[i][j].spin;
    }
    return mz / (double)Nsites;
}

/*========================
  Jackknife over bins
========================*/
void computeAverageError(double vBin[], double* vMean, double* vError)
{
    int i;
    double sum, avg, err;

    sum = 0.0;
    for (i = 0; i < Nb; i++) sum += vBin[i];
    *vMean = sum / (double)Nb;

    err = 0.0;
    for (i = 0; i < Nb; i++) {
        avg = (Nb * (*vMean) - vBin[i]) / (double)(Nb - 1);
        err += (avg - (*vMean)) * (avg - (*vMean));
    }

    *vError = sqrt((Nb - 1.0) * err / (double)Nb);
}
```

### 原始代码中的Bug及修正

在分析原始模拟结果时发现以下关键问题：

**Bug 1 — 周期性边界条件错误**：原始代码将三角晶格存放在三角形数组 `grid[Lx][Lx - i1]` 中，但 `pbc()` 函数仅做简单的一维回绕，不保证回绕后的坐标 $(i_1, i_2)$ 满足 $i_2 < L_x - i_1$（即位于有效三角形区域内）。经测试，126次近邻访问中有30次越界，读取未分配内存中的垃圾值。

**Bug 2 — `total_energy` 与 `delta_energy` 不一致**：原 `total_energy` 仅对3个方向求和，而 `delta_energy` 使用全部6个近邻计算能量变化，导致能量追踪产生系统性漂移。

**Bug 3 — 未初始化变量**：`magnetization_uniform` 中的 `npts` 未初始化为0。

**修正方案**：将晶格改为 $L_x \times L_x$ 平行四边形表示，使用标准环面周期性边界条件（对两坐标分别取模），保证所有36个格点的6个近邻均在有效范围内。

### IsingHexagonalLattice.c（主程序）

```c
#include <stdio.h>
#include <time.h>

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

    int acc_even, acc_odd;
    int att_even, att_odd;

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
    }

    printf("Initial energy per site = %.6f (T=%.2f)\n",
           Etot[0] / (double)Nsites, Tlist[0]);
    printf("Nsites = %d, Lx = %d\n", Nsites, Lx);

    /* warm-up with replica exchange */
    acc_even = 0; acc_odd = 0;
    att_even = 0; att_odd = 0;

    printf("Warm-up: %d exchange sweeps...\n", Nw);
    for (step = 0; step < Nw; step++) {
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

        if ((step + 1) % 500 == 0) {
            printf("  warm-up step %d / %d complete\n", step + 1, Nw);
        }
    }

    printf("Warm-up complete. Exchange acceptance: even=%.4f  odd=%.4f\n",
           (double)acc_even / att_even, (double)acc_odd / att_odd);

    /* measurement with binning */
    printf("Measurement: %d exchange sweeps, %d bins...\n", Np, Nb);
    for (k = 0; k < Nb; k++) {
        for (i = 0; i < NT; i++) {
            Engy[i][k] = 0.0;
            Cv[i][k] = 0.0;
            Mz[i][k] = 0.0;
            Chi[i][k] = 0.0;

            sumE[i] = 0.0;
            sumE2[i] = 0.0;
            sumM[i] = 0.0;
            sumM2[i] = 0.0;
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

        printf("bin %d / %d finished\n", k + 1, Nb);
    }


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

        printf("T = %8.4f : E = %12.8f  Cv = %12.8f  Mz = %12.8f  Chi = %12.8f\n",
               Tlist[i], avgEngy, avgCv, avgMz, avgChi);
    }

    fclose(fp);

    printf("\nResults written to results_hexa_lattice.txt\n");

    return 0;
}
```

### 使用方法

**编译：**
```bash
gcc -O3 -march=native -o IsingHexaLattice_O3 src/IsingHexagonalLattice.c -lm
```

**运行：**
```bash
./IsingHexaLattice_O3
```

结果输出到 `results_hexa_lattice.txt`，格式为空格分隔的表格，包含各温度下的 E/N、Cv、Mz、χ 及其误差估计（Jackknife方法）。

**参数调整**：编辑 `src/IsingHexagonalLattice.h` 中的宏定义 `Lx`, `Nw`, `Np`, `NT`, `J` 等可调整模拟规模和精度。
