# 第 10 章 θ 格式、Crank–Nicolson 与紧致格式

> 适用课程：微分方程数值解 ｜ 对应：微分方程数值解_第12次课、第13次课 ｜ 关键词：θ 加权格式、Crank–Nicolson、Douglas 格式、紧致格式、截断误差主项、von Neumann 分析、L2 稳定、最大模稳定、修正方程、Richardson 格式

## 0. 本章地图

本章只围绕一个方程——一维常系数扩散（热传导）方程 $u_t=a u_{xx}$（$a>0$）——把"两层六点"这一族格式（显式、隐式、加权平均）的精度与稳定性彻底讲透。第一条主线是把显式（前向 Euler，forward Euler）与隐式（后向 Euler，backward Euler）按权值 $\theta$ 与 $1-\theta$ 加权，得到 θ 加权格式（theta-weighted scheme），统一写成六点模板；第二条主线是把光滑真解代入已经"归一化"的差分式，在同一点作 Taylor 展开，用 PDE 把时间导数换成空间导数，一路展到第一个不能相消的非零项，由此得到三档结论：一般 $\theta$ 只有 $(2,1)$ 阶，$\theta=1/2$ 的 Crank–Nicolson（CN）格式是 $(2,2)$ 阶，而让低阶项整体消去的 Douglas 格式在 $\Delta t\asymp\Delta x^2$ 的网格路径上"整体四阶"；第三条主线换一个问法——误差会不会被放大——用 von Neumann（Fourier）方法求放大因子，解两个不等式得到 $L^2$ 稳定条件，再用"系数非负 + 三角不等式"得到更强的最大模稳定条件，最后用修正方程（modified equation）解释数值耗散与数值色散，并以 Richardson 三层格式作反例说明"二阶精度 ≠ 能用"。

知识链可以画成一条直线：方程与模态 $\to$ 六点模板 $\to$ 归一化残差 $\to$ Taylor 展开与消元 $\to$ 精度分档（$(2,1)$ / CN / Douglas）$\to$ 放大因子 $\to$ $L^2$ 条件与最大模条件 $\to$ Douglas 稳定区间 $\to$ 修正方程 $\to$ Richardson 反例。只要抓住"同一个六点模板"，后面所有结论都只是"展开到第几项"和"解哪个不等式"的差别。

## 1. 核心概念

### 1.1 扩散方程与 Fourier 模态衰减

本章的模型问题是一维常系数扩散方程

$$
u_t=a u_{xx},\qquad x\in(0,L),\ t>0,\ a>0,
$$

配以初值 $u(x,0)=u_0(x)$ 与适当的边界条件。$a$ 是扩散系数（diffusivity），量纲是"长度平方除以时间"，$a>0$ 保证这是正向扩散而不是反向热传导（backward heat equation，后者是病态的）。

**人话解释**：扩散方程描述的"热量摊平"过程没有方向偏好，热量从高处流向低处，波形只是变矮变胖，不会整体左右平移。先看精确解长什么样，才能决定差分格式该不该"偏心"。

取单个 Fourier 模态（Fourier mode）$u(x,t)=e^{i\omega x+\sigma t}$，其中 $\omega\in\mathbb{R}$ 是波数（wavenumber），$\sigma$ 待定。代入方程：

$$
\sigma e^{i\omega x+\sigma t}=a(i\omega)^2e^{i\omega x+\sigma t}=-\,a\omega^2e^{i\omega x+\sigma t},
$$

约去公共因子得 $\sigma=-a\omega^2$，于是

$$
u(x,t)=e^{-a\omega^2 t}\,e^{i\omega x},\qquad \operatorname{Re}u=e^{-a\omega^2 t}\cos(\omega x).
$$

这个式子包含两条关键信息：

1. **不传播**。空间因子 $e^{i\omega x}$ 的相位不随时间变化，波形不会像波动方程那样以某个波速左右平移；
2. **只衰减**。时间因子的指数是负实数，振幅按 $e^{-a\omega^2t}$ 单调衰减，且波数越大（波长越短、越高频）衰减越快。

把多个模态叠加，初值中的高频成分衰减得快、低频成分衰减得慢，所以解随时间越来越光滑。这条性质直接决定了空间离散的选型：既然解没有左右偏向，空间导数就应当用对称的中心差（central difference），而不该用偏左或偏右的单侧差。

【课堂强调】老师原话的大意是"这个波不会左右移动，只会站在原地、保持振幅衰减，看上去就逐渐光滑"。这句话是后面所有格式选择的物理依据，也是解释"为什么显式格式的稳定性条件是 $\Delta t$ 受限、而隐式格式不受限"的直观来源。

### 1.2 网格、差分算子与符号约定

取空间步长 $\Delta x=L/N$、时间步长 $\Delta t$，节点记为

$$
x_j=j\Delta x,\quad t_n=n\Delta t,\quad U^n_j\approx u(x_j,t_n),
$$

$U^n_j$ 是数值解，$u^n_j:=u(x_j,t_n)$ 是精确解在节点上的值（后面所有展开中的 $u$ 及其导数，若不另写取值点，均在 $(x_j,t_n)$ 取值）。三个基本差分算子：

$$
\delta^+_t U^n_j:=\frac{U^{n+1}_j-U^n_j}{\Delta t},\qquad
\delta^2_x U^n_j:=U^n_{j+1}-2U^n_j+U^n_{j-1},\qquad
D^2_xU^n_j:=\frac{\delta^2_xU^n_j}{\Delta x^2}.
$$

**符号约定的两个坑（务必先看清再读公式）**：

- 第 12 次课把**未除以 $\Delta x^2$** 的算子记作 $\delta^2_x$，把除过的记作 $D^2_x=\delta^2_x/\Delta x^2$；第 13 次课则直接把 $\delta^2_x$ 定义为**已经除以 $\Delta x^2$** 的版本。本章以第 12 次课的约定为主：$\delta^2_x$ 不除 $\Delta x^2$，凡是出现 $D^2_x$ 或显式写出 $1/\Delta x^2$ 的地方都是除过的版本。读别的书时，先看定义再对公式，否则稳定性条件会整体错位。
- 网格比（mesh ratio）本课记为

$$
\mu=\frac{\Delta t}{\Delta x^2},\qquad r:=a\mu=\frac{a\Delta t}{\Delta x^2}.
$$

不少教材把 $\mu$ 直接定义为 $a\Delta t/\Delta x^2$，两种写法只差一个因子 $a$。本章的稳定性条件一律写成含 $a\mu$ 的形式，例如"$a\mu\le 1/2$"；若你的书里 $\mu$ 已含 $a$，就要写成"$\mu\le1/2$"，不能再多乘一个 $a$。这是考试里最容易连带失分的一处记号问题。

### 1.3 显式格式与隐式格式

时间方向先用最简单的一阶向前差商 $\delta^+_t$，把 $u_t=au_{xx}$ 分别在旧层 $t_n$ 与新层 $t_{n+1}$ 离散，就得到两个古典格式。

**显式格式（explicit scheme，前向 Euler）**：右端空间项取旧层，

$$
\frac{U^{n+1}_j-U^n_j}{\Delta t}=a\,\frac{\delta^2_xU^n_j}{\Delta x^2}
\iff U^{n+1}_j=U^n_j+r\bigl(U^n_{j+1}-2U^n_j+U^n_{j-1}\bigr).
$$

它可逐点更新，每一步计算量极小；但时间只有一阶精度，且时间步长受稳定性限制。

**隐式格式（implicit scheme，后向 Euler）**：右端空间项取新层，

$$
\frac{U^{n+1}_j-U^n_j}{\Delta t}=a\,\frac{\delta^2_xU^{n+1}_j}{\Delta x^2}
\iff (1+2r)U^{n+1}_j-r\bigl(U^{n+1}_{j+1}+U^{n+1}_{j-1}\bigr)=U^n_j.
$$

新层的三个未知量彼此耦合，每走一步要解一个三对角线性方程组（tridiagonal system）；代价是单步更贵，回报是两种常用范数下都无条件稳定。

【课堂强调】"显式可逐点更新、隐式每步解方程组"只是计算结构上的差别；精度相同不代表代价相同，也不代表稳定性质相同。老师在回顾第二章时特意把这两点分开讲，因为后面 θ 格式正是要在"每步代价"与"稳定/精度"之间做连续调节。

### 1.4 θ 加权平均格式与六点模板

**动机**：显式格式每步便宜但受稳定性限制，隐式格式稳定但每步要解方程组。一个自然的想法是把两者按比例混合：给隐式部分权值 $\theta$，给显式部分权值 $1-\theta$。

**定义 1.1（θ 加权平均格式）** 设 $0\le\theta\le1$ 为给定权值，称

$$
\delta^+_tU^n_j=a\bigl[\theta\,D^2_xU^{n+1}_j+(1-\theta)\,D^2_xU^n_j\bigr]
$$

为 θ 加权平均格式，简称 θ 格式。等价地，按第 12 次课"$\delta^2_x$ 不除 $\Delta x^2$"的写法：

$$
\delta^+_tU^n_j=a\mu\bigl[\theta\,\delta^2_xU^{n+1}_j+(1-\theta)\,\delta^2_xU^n_j\bigr].
$$

乘开就是每个节点上的具体方程：

$$
\frac{U^{n+1}_j-U^n_j}{\Delta t}
=\frac{a}{\Delta x^2}\Bigl[\theta\bigl(U^{n+1}_{j+1}-2U^{n+1}_j+U^{n+1}_{j-1}\bigr)
+(1-\theta)\bigl(U^n_{j+1}-2U^n_j+U^n_{j-1}\bigr)\Bigr].
$$

**六点模板**：$t_{n+1}$ 层用 $j-1,j,j+1$ 三点，权值 $\theta$；$t_n$ 层也用 $j-1,j,j+1$ 三点，权值 $1-\theta$；一共六个点，所以 θ 格式常被称为**六点格式（six-point scheme）**。它仍然是**时间两层格式**：只涉及相邻的 $t_n$ 与 $t_{n+1}$ 两层，这一点与后面的三层 Richardson 格式形成对照。

三个端点值对应三个熟悉的格式：

| $\theta$ | 格式名称 | 时间精度 | $L^2$ 稳定性 |
|---|---|---|---|
| $0$ | 显式（前向 Euler） | 一阶 | 条件稳定，$a\mu\le1/2$ |
| $1/2$ | Crank–Nicolson（CN） | 二阶 | 无条件稳定 |
| $1$ | 全隐式（后向 Euler） | 一阶 | 无条件稳定 |
| $\theta\in(1/2,1)$ | 偏隐格式 | 一阶 | 无条件稳定 |
| $\theta\in(0,1/2)$ | 偏显格式 | 一阶 | 条件稳定 |

**常见误解**：以为"把两种格式加权，精度自然就高了"。事实上一般 $\theta$ 的时间精度仍是一阶（见 §2.1），加权只是把两种一阶时间格式混在一起；只有 $\theta=1/2$ 时一阶时间误差项恰好被消去，才升到二阶。另外，$\theta$ 乘的是**隐式部分**（$t_{n+1}$ 层的 $\delta^2_x$），$1-\theta$ 乘的是**显式部分**（$t_n$ 层）；若把两者颠倒，$\theta=1$ 就变成显式格式，后面"$\theta\ge1/2$ 无条件稳定"的结论会整体反向。

### 1.5 局部截断误差与阶数约定

**定义 1.2（局部截断误差）** 设 $u(x,t)$ 是扩散方程的光滑精确解。把 $u$ 代入 θ 格式，定义

$$
\tau^n_j=\frac{u(x_j,t_{n+1})-u(x_j,t_n)}{\Delta t}
-a\Bigl[\theta\,D^2_xu(x_j,t_{n+1})+(1-\theta)\,D^2_xu(x_j,t_n)\Bigr].
$$

若 $\tau^n_j=O(\Delta t^p+\Delta x^q)$，就说格式具有 $(q,p)$ 阶精度——**课程约定空间阶数写在前、时间阶数写在后**，所以"二一阶"是 $(2,1)$，不是 $(1,2)$。老师说明考试写反未扣分，但要求以后统一。

**三个必须分清的点**：

1. **必须先归一化**。若只把真解代入 $\tilde R^n_j=\delta^+_tu^n_j-a\mu[\theta\delta^2_xu^{n+1}_j+(1-\theta)\delta^2_xu^n_j]$（没有除以 $\Delta t$），得到的量比真正的截断误差大一个 $\Delta t$，直接用它判阶数会把时间阶数整体错一位。
2. **所有展开必须在同一点**。统一在 $(x_j,t_n)$ 展开；隐式项 $u^{n+1}$ 要先展成"$t_n$ 处的量与 $\Delta t$ 的幂"，再与显式项合并。
3. **"至多"与"恰是"**。只写 $O(\Delta t)+O(\Delta x^2)$ 而没有检查系数，只能说"从这些展开看到候选阶数"；若系数恰好为零，实际阶数会更高。只有写出**第一个非零主项**，才能宣布真正的阶数。

【课堂强调】老师说"一开始确实不知道要展开到第几项，目标就是让时空的主项出来、非零的系数必须出来；很可能展着展着发现有些项互相消掉，就不够，然后不停往下展。"所以正确的写法是：先给展开留空，发现主项系数为零就回到原式多展一项，而不是在最后硬写一个阶数。

### 1.6 Taylor 展开工具箱与时空导数换算

以下四组展开是本章全部推导的"零件库"，其中的导数若未另写取值点，均在 $(x_j,t_n)$ 取值。

**时间方向：**

$$
u^{n+1}_j=u+\Delta t\,u_t+\frac{\Delta t^2}{2}u_{tt}+\frac{\Delta t^3}{6}u_{ttt}+O(\Delta t^4),
$$

$$
\frac{u^{n+1}_j-u^n_j}{\Delta t}=u_t+\frac{\Delta t}{2}u_{tt}+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^3).
$$

**空间方向（中心差，保留到四阶）：**

$$
u^n_{j\pm1}=u\pm\Delta x\,u_x+\frac{\Delta x^2}{2}u_{xx}\pm\frac{\Delta x^3}{6}u_{xxx}+\frac{\Delta x^4}{24}u_{xxxx}\pm\frac{\Delta x^5}{120}u_{xxxxx}+\frac{\Delta x^6}{720}u_{xxxxxx}+O(\Delta x^7),
$$

两式相加，奇数阶项成对消去：

$$
\frac{\delta^2_xu}{\Delta x^2}=u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+\frac{\Delta x^4}{360}u_{xxxxxx}+O(\Delta x^6).
$$

**隐式项的时间展开**（先把 $D^2_xu$ 看成 $t$ 的函数，再在 $t_n$ 展开）：

$$
D^2_xu(x_j,t_{n+1})=D^2_xu+\Delta t\,\partial_tD^2_xu+\frac{\Delta t^2}{2}\partial_t^2D^2_xu+\cdots
=\Bigl(u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+\frac{\Delta x^4}{360}u_{xxxxxx}\Bigr)
+\Delta t\Bigl(u_{xxt}+\frac{\Delta x^2}{12}u_{xxxxt}\Bigr)+\frac{\Delta t^2}{2}u_{xxtt}+\cdots
$$

**时空导数换算**（用 PDE 把时间导数换成空间导数，这是消元的发动机）：

$$
a u_{xx}=u_t,\qquad a u_{xxxx}=u_{tt},\qquad a u_{xxxxxx}=u_{ttt},
$$

等价地 $a^2u_{xxxx}=u_{tt}$、$a^3u_{xxxxxx}=u_{ttt}$。更细的几条：

$$
a u_{xxt}=u_{tt},\qquad a u_{xxxxt}=\frac{u_{ttt}}{a},\qquad a u_{xxtt}=u_{ttt}.
$$

以第一条为例验证：$u_{tt}=(au_{xx})_t=a(u_t)_{xx}=a(au_{xx})_{xx}=a^2u_{xxxx}$，所以 $a u_{xxxx}=u_{tt}/a$；其余几条同理，都是"用 PDE 把时间导数换成空间导数"。做题时不必背，现场推即可，但**每换一次都要检查是否漏了 $a$ 的幂次**（这也是 Douglas 推导里最容易算错的地方）。

### 1.7 两种基本格式的稳定性复习：最大模与 Fourier

在进入 θ 格式之前，先把两个端点格式的稳定性用两套语言各算一遍。这两套语言后面会分别推广到整个 θ 族，所以必须先把"最小版本"吃透。

**最大模（maximum norm）视角**。显式格式写成

$$
U^{n+1}_j=rU^n_{j-1}+(1-2r)U^n_j+rU^n_{j+1},\qquad r=a\mu.
$$

这是三个旧层值的**凸组合（convex combination）**：当 $0\le r\le1/2$ 时，三个系数 $r,1-2r,r$ 都非负且和为 1，于是

$$
|U^{n+1}_j|\le r\|U^n\|_\infty+(1-2r)\|U^n\|_\infty+r\|U^n\|_\infty=\|U^n\|_\infty,
$$

在内点取最大即得 $\|U^{n+1}\|_\infty\le\|U^n\|_\infty$，这就是显式格式 $r\le1/2$ 的来源。隐式格式的系数是 $\frac{r}{1+2r},\frac{1}{1+2r},\frac{r}{1+2r}$，对任意 $r>0$ 都非负且和为 1，所以无条件最大模稳定。这一句话就把"为什么隐式不怕大时间步"讲完了。

**Fourier 视角**。代入单波模态 $U^n_j=\hat U^ne^{ij\xi}$（$\xi=\omega\Delta x$），并用

$$
\delta^2_xU^n_j=-4\sin^2\frac{\xi}{2}\,U^n_j,
$$

两种格式分别给出增长因子（growth factor）

$$
G_E=1-4r\sin^2\frac{\xi}{2},\qquad
G_I=\frac{1}{1+4r\sin^2\frac{\xi}{2}}.
$$

显式要求所有 $\xi$ 都有 $-1\le G_E\le1$。最坏情形在 $\sin^2(\xi/2)=1$（即 $\xi=\pi$，网格最速振荡），此时 $G_E=1-4r\ge-1\iff r\le1/2$。隐式则对任意 $\xi$ 都有 $0<G_I\le1$（只要 $r>0$），故无条件 $L^2$ 稳定。

【课堂强调】对这两个最基础的格式，最大模与 $L^2$ 模给出的条件恰好相同（都是 $r\le1/2$）；老师特别提醒，**这只是巧合**。其他格式在不同范数下可能有不同稳定条件——CN 与 Douglas 就是反例（§2.9、§2.10）。

### 1.8 边界条件、初值与方程组的组装

差分格式本身只写内点，真正上机还要把边界与初值接进去。这一步不影响精度阶，但错一处就整体算错，故单列。

**初值**：直接赋值 $U^0_j=u_0(x_j)$，$j=0,1,\dots,N$。

**Dirichlet 边界**：$U^n_0=g_0(t_n)$、$U^n_N=g_N(t_n)$ 是已知量。显式格式每步先更新内点再赋值边界；隐式格式则把边界贡献移到右端，例如 $j=1$ 的方程

$$
(1+2\theta r)U^{n+1}_1-\theta rU^{n+1}_2
=\bigl[1-2(1-\theta)r\bigr]U^n_1+(1-\theta)rU^n_2+\theta r\,g_0(t_{n+1})+(1-\theta)r\,g_0(t_n),
$$

其中 $g_0(t_{n+1})$ 出现在左端移项后的右端，$g_0(t_n)$ 本来就在右端。$j=N-1$ 同理，用 $g_N$。

**未知量个数**：内点共 $N-1$ 个，每步解一个 $(N-1)\times(N-1)$ 的三对角方程组（§3.6）。边界节点不进未知向量——若把边界值也当成未知量，矩阵会奇异或多出一行，方程组无解。

**Neumann 边界（补充）**：若给的是 $u_x(0,t)=g(t)$，引入虚拟节点 $x_{-1}$，用中心差 $\frac{U^n_1-U^n_{-1}}{2\Delta x}=g(t_n)$ 解出 $U^n_{-1}=U^n_1-2\Delta x\,g(t_n)$，再代入 $j=0$ 的方程消去虚拟点。这样边界条件仍保持二阶精度。

**常见误解**：以为"边界条件只影响边界点"。实际上边界值通过三对角矩阵的第一行、最后一行影响整个解；边界处理降阶（例如用单侧一阶差商）会把整体精度从二阶拉到一阶，这是上机题常见的扣分点。

### 1.9 局部截断误差、全局误差与舍入误差

三个"误差"经常被混着说，考试也爱在这里设陷阱。

- **局部截断误差（local truncation error）** $\tau^n_j$：假定第 $n$ 层完全准确，把精确解代入格式一步所产生的残量。它衡量"格式本身有多准"，本章算的都是它。
- **全局误差（global error）** $e^n_j=U^n_j-u(x_j,t_n)$：真实计算中误差从初值开始逐步累积的总效果。它衡量"最后算出来的有多准"。
- **舍入误差（round-off error）**：浮点运算的有限精度造成，量级约 $10^{-16}$，与 $\Delta t,\Delta x$ 无关，网格过密时反而占主导。

三者的关系是：若格式稳定，全局误差与局部截断误差同阶（Lax 等价定理，见 §2.13）；即 $\|e^n\|=O(\Delta t^p+\Delta x^q)$。所以"局部 $(2,2)$ 阶 + 稳定"才能推出"全局 $(2,2)$ 阶收敛"。

**最小例子**：显式 Euler 的局部误差是 $\frac{\Delta t}{2}u_{tt}+O(\Delta t^2)$，全局误差是一阶 $O(\Delta t)$——局部与全局同阶（都是时间一阶），不是"局部一阶所以全局二阶"之类的误解。CN 局部 $(2,2)$，在 $L^2$ 稳定前提下全局也是 $(2,2)$。

**易错点**：不要把"局部截断误差为 $O(\Delta t^2)$"直接说成"每步误差是 $\Delta t^2$ 所以 $N$ 步后是 $N\Delta t^2=\Delta t$、降一阶"。这个推理只在误差同号累加时成立；稳定性分析给出的界是 $\|e^n\|\le C(\Delta t^p+\Delta x^q)$，指数不变。误差累积的"阶"由稳定性估计控制，不是简单相加。

## 2. 定理、公式与适用条件

### 2.1 一般 θ 格式的截断误差主项：$(2,1)$ 阶

**定理 2.1** 设 $u$ 是 $u_t=au_{xx}$ 的光滑解，则 θ 格式的局部截断误差为

$$
\tau^n_j=\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}
+O\bigl(\Delta t^2+\Delta t\,\Delta x^2+\Delta x^4\bigr).
$$

**分步板书**（这是本章第一个必须自己会推的结论）。记

$$
A=\frac{u^{n+1}_j-u^n_j}{\Delta t},\qquad
B=aD^2_xu^n_j,\qquad
C=aD^2_xu^{n+1}_j,
$$

则 $\tau^n_j=A-\theta C-(1-\theta)B$。

*第一步：展开 $A$（只在时间方向）*

$$
A=u_t+\frac{\Delta t}{2}u_{tt}+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^3).
$$

*第二步：展开 $B$（先在空间方向展开，再用 PDE 降阶）*

$$
B=a\Bigl(u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+\frac{\Delta x^4}{360}u_{xxxxxx}\Bigr)+O(\Delta x^6)
=u_t+\frac{\Delta x^2}{12}\,u_{txx}+\frac{\Delta x^4}{360a^2}\,u_{ttt}+O(\Delta x^6).
$$

这里用了两条换算：$a u_{xxxx}=u_{tt}/a=u_{txx}$，所以 $a\cdot\frac{\Delta x^2}{12}u_{xxxx}=\frac{\Delta x^2}{12}u_{txx}$；以及 $a u_{xxxxxx}=u_{ttt}/a^2$，所以 $a\cdot\frac{\Delta x^4}{360}u_{xxxxxx}=\frac{\Delta x^4}{360a^2}u_{ttt}$。第二步的"半成品"是 $u_{txx}$，后面合并时统一换成 $u_{tt}$。

若需要四阶项（Douglas 推导要用），则补成

$$
B=u_t+\frac{\Delta x^2}{12}u_{txx}+\frac{\Delta x^4}{360a^2}u_{ttt}+O(\Delta x^6).
$$

*第三步：展开 $C$（先继承 $B$，再把新时间层展回 $t_n$）*

$$
C=u_t+\Delta t\,u_{tt}+\frac{\Delta t^2}{2}u_{ttt}+\frac{\Delta x^2}{12}u_{txx}+\frac{\Delta t\,\Delta x^2}{12}u_{ttxx}+O(\Delta t^3+\Delta t^2\Delta x^2+\Delta t\Delta x^4+\Delta x^6).
$$

*第四步：合并 $A-\theta C-(1-\theta)B$*

$u_t$ 的系数是 $1-\theta-(1-\theta)=0$，恰好抵消（这正是"相容性"的来源）。$u_{tt}$ 的系数是

$$
\frac{\Delta t}{2}-\theta\Delta t=\Bigl(\frac12-\theta\Bigr)\Delta t,
$$

$u_{txx}$ 的系数是 $-\theta\frac{\Delta x^2}{12}-(1-\theta)\frac{\Delta x^2}{12}=-\frac{\Delta x^2}{12}$。于是

$$
\tau^n_j=\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}+O(\Delta t^2+\Delta t\Delta x^2+\Delta x^4),
$$

其中用了 $u_{txx}=u_{tt}/a$。

**结论与适用边界**：

- 空间候选主项为 $-\frac{\Delta x^2}{12}u_{txx}$，系数恒非零（只要 $u_{txx}\not\equiv0$），所以**空间始终是二阶**；
- 当 $\theta\ne1/2$ 且 $\Delta t,\Delta x$ 独立趋零时，时间主项为 $\bigl(\frac12-\theta\bigr)\Delta t\,u_{tt}$，非零，故为 $(2,1)$ 阶；
- 当 $\theta=1/2$ 时时间一阶项消失，必须补出 $\Delta t^2$ 项（见 §2.2）；
- 若进一步令方括号整体为零，则两个候选主项同时消失，进入 Douglas 情形（见 §2.3）。

**注意**：不要写成"一般 $\theta$ 是 $(2,1)$ 阶"就完事。$\theta=1/2$ 与 Douglas 条件下阶数都更高，所以严格的说法是"$\theta\ne1/2$ 时为 $(2,1)$ 阶"。这句话在考卷上是区分"背结论"与"懂推导"的分水岭。

### 2.2 Crank–Nicolson 格式：$(2,2)$ 阶

**定理 2.2** 取 $\theta=1/2$，则 θ 格式的局部截断误差为

$$
\tau^{\mathrm{CN},n}_j=-\frac{\Delta x^2}{12}u_{txx}-\frac{\Delta t^2}{12}u_{ttt}+O(\Delta t^3+\Delta t\Delta x^2+\Delta x^4)
=-\frac{\Delta x^2}{12a}u_{tt}-\frac{\Delta t^2}{12}u_{ttt}+O(\Delta t^3+\Delta t\Delta x^2+\Delta x^4),
$$

即 $(2,2)$ 阶。

**证明的分步板书**。$\theta=1/2$ 时一阶时间项 $\bigl(\frac12-\theta\bigr)\Delta t\,u_{tt}=0$，所以必须回到 $A$ 与 $C$ 各多展一项：

- $A$ 中补出 $\frac{\Delta t^2}{6}u_{ttt}$；
- $C$ 中由 $u_t(t+\Delta t)=\cdots$ 补出 $\Delta t^2\cdot\frac12u_{ttt}$；
- $B$ 在旧时间层，没有纯 $\Delta t^2$ 项。

因此纯时间项的系数是

$$
\frac16-\frac{\theta}{2}=\frac16-\frac14=-\frac1{12}\quad(\theta=\tfrac12),
$$

即 $-\frac{\Delta t^2}{12}u_{ttt}$。空间项则与 §2.1 相同，为 $-\frac{\Delta x^2}{12}u_{txx}$。两个首项系数均非零，故为 $(2,2)$ 阶。

**计算形式**：

$$
\delta^+_tU^n_j=\frac{a\mu}{2}\bigl(\delta^2_xU^{n+1}_j+\delta^2_xU^n_j\bigr)
\iff \Bigl(1-\frac{a\mu}{2}\delta^2_x\Bigr)U^{n+1}_j=\Bigl(1+\frac{a\mu}{2}\delta^2_x\Bigr)U^n_j,
$$

其中 $\delta^2_x$ 是未除 $\Delta x^2$ 的版本。矩阵形式下左端是三对角阵，每步解一个三对角方程组。

**结构性解释**：CN 把 $t_n$ 与 $t_{n+1}$ 两层的空间二阶差取算术平均，等价于在时间中点 $t_{n+1/2}=t_n+\Delta t/2$ 处作中心离散。格式关于该中点对称，时间误差的奇次项成对消去，只剩偶数阶——这就是它能把时间精度提到二阶的原因。

**适用边界**：CN 是 $(2,2)$ 阶且无条件 $L^2$ 稳定（§2.8），工程上常用；但它对刚性问题（stiff problem）可能出现非物理振荡，且最大模并非无条件稳定（§2.9）。

### 2.3 时空消元与 Douglas 条件

CN 只让纯 $\Delta t$ 项消失，一般展开里还剩一个 $-\frac{\Delta x^2}{12}u_{txx}$。利用 $u_{txx}=u_{tt}/a$，可以把两个低阶项**合并成同一个导数**：

$$
\Bigl(\frac12-\theta\Bigr)\Delta t\,u_{tt}-\frac{\Delta x^2}{12}u_{txx}
=\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}.
$$

令方括号等于零，得到 **Douglas 参数条件（Douglas condition）**：

$$
\Bigl(\frac12-\theta_D\Bigr)\Delta t=\frac{\Delta x^2}{12a}
\iff 1-2\theta_D=\frac{\Delta x^2}{6a\Delta t}=\frac{1}{6a\mu}
\iff \theta_D=\frac12-\frac{1}{12a\mu},
$$

等价地 $a\mu=\dfrac{1}{6(1-2\theta_D)}$。

**参数范围**：要求 $0\le\theta_D<1/2$（真正含隐式部分），即

$$
0\le\frac12-\frac{1}{12a\mu}<\frac12
\iff \frac{1}{12a\mu}\le\frac12
\iff a\mu\ge\frac16.
$$

端点 $a\mu=1/6$ 对应 $\theta_D=0$，退化为一个特殊的显式选择；$a\mu\to\infty$ 时 $\theta_D\to1/2$。注意 $\theta_D<1/2$ 恒成立（只要 $a\mu>0$），所以 Douglas 格式永远落在"偏显"一侧，但它在 $L^2$ 意义下仍然无条件稳定（§2.8 会验证这一点，这是本章最反直觉的结论之一）。

**为什么叫"整体"四阶**：固定 $\mu$ 加密网格时 $\Delta t=\mu\Delta x^2$，时间与空间步长不再独立，$\Delta t^2\asymp\Delta x^4$、$\Delta t\Delta x^2\asymp\Delta x^4$，所有低阶余项都被"抬"到 $\Delta x^4$ 同阶。Douglas 条件也可写成

$$
\Delta x^2=6a(1-2\theta_D)\Delta t,
$$

于是目标不是分别宣布"时间几阶、空间几阶"，而是把所有同阶项合并后，寻找 $\Delta x^4$ 的**非零总系数**。

【复习推断】"整体四阶"这个说法的关键在"整体"二字：它是时空耦合后的单一 $\Delta x^4$ 幂次，不是"时间四阶 + 空间四阶"。考试若问"Douglas 几阶"，必须同时写出 $\Delta t$ 与 $\Delta x^2$ 的绑定关系，否则结论不成立。

### 2.4 Douglas 格式整体四阶的完整推导

这一节是本章计算量最大的部分，分四步：先写未用条件的总式，再用 Douglas 条件消去第一项，然后把剩余项统一化成 $u_{ttt}$，最后用 $\Delta x^2=6aq\Delta t$（记 $q=1-2\theta$）换成 $\Delta x^4$。

**第一步：足阶 Taylor 展开（三项都要多展一阶）**

$$
A=u_t+\frac{\Delta t}{2}u_{tt}+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^3),
$$

$$
B=u_t+\frac{\Delta x^2}{12}u_{txx}+\frac{\Delta x^4}{360a^2}u_{ttt}+O(\Delta x^6),
$$

$$
C=u_t+\Delta t\,u_{tt}+\frac{\Delta t^2}{2}u_{ttt}+\frac{\Delta x^2}{12}u_{txx}+\frac{\Delta t\Delta x^2}{12}u_{ttxx}+\frac{\Delta x^4}{360a^2}u_{ttt}
+O(\Delta t^3+\Delta t^2\Delta x^2+\Delta t\Delta x^4+\Delta x^6).
$$

其中 $B,C$ 的 $\Delta x^4$ 项来自 $a\cdot\frac{\Delta x^4}{360}u_{xxxxxx}=\frac{\Delta x^4}{360}\cdot\frac{u_{ttt}}{a^2}$（用了 $a u_{xxxxxx}=u_{ttt}/a^2$），即 $\frac{\Delta x^4}{360a^2}u_{ttt}$；这一步最容易漏掉 $1/a^2$。

**第二步：写出未用条件的总式**

$$
\tau^n_j=\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}
+\Bigl(\frac16-\frac{\theta}{2}\Bigr)\Delta t^2u_{ttt}
-\frac{\theta\,\Delta t\,\Delta x^2}{12}u_{ttxx}
-\frac{\Delta x^4}{360a^2}u_{ttt}
+O(\Delta t^3+\Delta t^2\Delta x^2+\Delta t\Delta x^4+\Delta x^6).
$$

**第三步：代入 Douglas 条件，把剩余项化为 $u_{ttt}$**

方括号为零；再用 $u_{ttxx}=u_{ttt}/a$，并记 $q=1-2\theta$、$\Delta x^2=6aq\Delta t$，于是

$$
\frac{\Delta x^2}{a\Delta t}=6q,\qquad \frac{\Delta x^4}{a^2\Delta t^2}=36q^2.
$$

提出 $\Delta t^2$：

$$
\tau_D=\Delta t^2\Bigl[\frac{1-3\theta}{6}-\frac{\theta q}{2}-\frac{q^2}{10}\Bigr]u_{ttt}+O(\Delta x^6).
$$

**第四步：通分**

$$
\frac{1-3\theta}{6}-\frac{\theta(1-2\theta)}{2}-\frac{(1-2\theta)^2}{10}
=\frac{1}{15}-\frac35\theta+\frac35\theta^2
=\frac{9\theta^2-9\theta+1}{15}.
$$

（通分过程：乘以 30 得 $5(1-3\theta)-15\theta(1-2\theta)-3(1-2\theta)^2$，展开为 $5-15\theta-15\theta+30\theta^2-3+12\theta-12\theta^2=2-18\theta+18\theta^2=2(9\theta^2-9\theta+1)$，再除以 30 即得。）

于是

$$
\boxed{\;\tau_D=\frac{\Delta t^2}{15}\bigl(9\theta^2-9\theta+1\bigr)u_{ttt}+O(\Delta x^6)\;}
$$

换成空间步长：

$$
\tau_D=\frac{9\theta^2-9\theta+1}{540a^2(1-2\theta)^2}\,\Delta x^4u_{ttt}+O(\Delta x^6).
$$

**余项为什么统一是 $O(\Delta x^6)$**：固定 $\mu$ 时 $\Delta t\asymp\Delta x^2$，故 $\Delta t^3\asymp\Delta x^6$、$\Delta t^2\Delta x^2\asymp\Delta x^6$、$\Delta t\Delta x^4\asymp\Delta x^6$，这些余项不会再污染四阶主项。

**为什么必须"先合并再消"**：一般展开里有两个看似独立的一阶项——时间来的 $(\frac12-\theta)\Delta t\,u_{tt}$ 与空间来的 $-\frac{\Delta x^2}{12}u_{txx}$。若只盯其中一个（例如只取 $\theta=1/2$ 消掉时间项），另一个仍是 $O(\Delta x^2)$，格式停在 $(2,2)$；只有先把它们合并成同一个 $u_{tt}$ 的系数，才可能"一次消两个"。这也是老师说的"前两项实际上是有联系的"：它们不是两个独立主项，而是同一个 $u_{tt}$ 的两部分，一部分来自时间离散、一部分来自空间离散。理解这一点，就不会把 Douglas 条件误记成"$\theta=1/2$ 再加点什么"，而会记成"让合并系数为零"。

**量纲自检**：$(\frac12-\theta)\Delta t$ 与 $\frac{\Delta x^2}{12a}$ 必须同量纲（都是时间），因为 $a$ 的量纲是"长度平方/时间"。若算出的 Douglas 条件里 $a$ 的幂次不对，先查量纲而不是重算代数。同理，最终主项 $\Delta x^4u_{ttt}$ 中 $u_{ttt}$ 的量纲是"$u$/时间$^3$"，乘以 $\Delta x^4$ 后要靠分母 $a^2$（量纲"长度$^4$/时间$^2$"）配平，得到"$u$/时间"，与 $u_t$ 一致——这也是检查 $1/a^2$ 有没有漏掉的最快办法。

**网格路径的三种取法（决定"几阶"到底在和谁比）**：

1. **$\Delta t,\Delta x$ 独立趋零**：本章 §2.1 的标准设定，得到 $(2,1)$。此时"时间一阶、空间二阶"是两个独立结论，可以分开说。
2. **$\Delta t\asymp\Delta x$（即 $\mu\to\infty$）**：时间项 $(\frac12-\theta)\Delta t$ 与空间项 $\frac{\Delta x^2}{12a}$ 不同阶，空间项更快趋于零，主项变成时间的 $O(\Delta t)$，整体只有一阶。这就是"加密网格时若时间步不肯按平方缩小，精度会被时间卡住"的定量版本。
3. **$\Delta t=\mu\Delta x^2$（固定 $\mu$）**：$\Delta t^2\asymp\Delta x^4$、$\Delta t\Delta x^2\asymp\Delta x^4$，时间与空间"同量级"，才能谈"整体四阶"。Douglas 条件正是在这条路径上把 $O(\Delta x^2)$ 的两项一起消掉，剩下的第一个非零项是 $\Delta x^4$。

【复习推断】考试若问"这个格式几阶"，而题目没有说明网格路径，默认按第 1 种（独立趋零）回答；若题目给了 $\Delta t=c\Delta x^2$ 或要求"整体四阶"，则必须按第 3 种处理，并在答案里写明"沿 $\Delta t\asymp\Delta x^2$ 的加密路径"。

**自检（用 $\theta=0$、$a\mu=1/6$）**：此时 $q=1$，$\tau_D=\frac{1}{540a^2}\Delta x^4u_{ttt}=\frac{a}{540}\Delta x^4u_{xxxxxx}$，与把 $\theta=0,a\mu=1/6$ 直接代入显式格式得到的 leading error 完全一致（§2.11 例 4.7 会再算一遍），说明上面的代数没有错。

### 2.5 四阶系数的非零性与特殊根

分母 $540a^2(1-2\theta)^2$ 中 $a>0$、$1-2\theta>0$，不会为零；真正需要检查的是分子

$$
P(\theta)=9\theta^2-9\theta+1=9\Bigl(\theta-\frac12\Bigr)^2-\frac54.
$$

**定理 2.3** 在 Douglas 条件且 $0\le\theta<1/2$ 下，若 $P(\theta)\ne0$，则格式具有整体四阶精度，主项为上式。$P(\theta)=0$ 当且仅当

$$
\theta=\frac{3\pm\sqrt5}{6},\qquad \theta^*=\frac{3-\sqrt5}{6}\approx0.127323,
$$

另一根 $\frac{3+\sqrt5}{6}\approx0.873$ 落在 $[0,1/2)$ 之外，故 Douglas 半区间内只剩 $\theta^*$ 一个特殊根。

**验证**：$9\theta^2-9\theta+1=0\Rightarrow\theta=\dfrac{9\pm\sqrt{81-36}}{18}=\dfrac{9\pm3\sqrt5}{18}=\dfrac{3\pm\sqrt5}{6}$。端点值 $P(0)=1$、$P(1)=1$、$P(1/2)=-5/4$，与抛物线形状一致。

**特殊根处的处理（必须写准的分寸）**：在 $\theta=\theta^*$ 时当前 $\Delta x^4$ 系数为零。这只说明"必须继续展开到更高阶才能确定真实主项"，**不自动证明下一阶是多少，也不意味着格式失效**。课堂没有完成这一步，本章也不把"六阶"等未经验证的说法写成结论。若强行用 Douglas 关系代入特殊根，得

$$
a\mu=\frac{1}{12(1/2-\theta^*)}=\frac{1}{2\sqrt5}\approx0.223607,
$$

即网格比被锁定在一个特定值；这一取值在 §2.10 的最大模区间 $[1/6,5/6]$ 之内，因此该点仍然稳定，只是精度需要重新判定。

**常见误解**：看到"$P(\theta^*)=0$"就宣布"六阶"。正确说法是"当前四阶主项为零，实际阶数待进一步展开确定"。这是本章最典型的"结论边界"问题。

### 2.6 Douglas 格式的算子形式与紧致形式

把 $\theta_D$ 代回 θ 格式，可以消去显式出现的 $\theta$。记 $r=a\mu$，则

$$
r\theta_D=\frac r2-\frac1{12},\qquad r(1-\theta_D)=\frac r2+\frac1{12}.
$$

于是

$$
\delta^+_tU^n=r\theta_D\delta^2_xU^{n+1}+r(1-\theta_D)\delta^2_xU^n
=\frac r2\delta^2_x\bigl(U^{n+1}+U^n\bigr)-\frac1{12}\delta^2_x\bigl(U^{n+1}-U^n\bigr).
$$

把最后一项移到左边，并用 $\delta^2_x(U^{n+1}-U^n)=\Delta t\,\delta^2_x\delta^+_tU^n$：

$$
\Bigl(1+\frac1{12}\delta^2_x\Bigr)\delta^+_tU^n_j=\frac r2\delta^2_x\bigl(U^{n+1}_j+U^n_j\bigr).
$$

这就是 **Douglas 格式的紧致形式（compact form）**：它相当于在 CN 格式的时间差商上再作用一个 $(1+\frac1{12}\delta^2_x)$ 的"紧致修正算子"。若用除过 $\Delta x^2$ 的 $D^2_x$ 写，则系数变为 $\frac{\Delta x^2}{12}$：

$$
\Bigl(1+\frac{\Delta x^2}{12}D^2_x\Bigr)\delta^+_tU^n_j=\frac a2D^2_x\bigl(U^{n+1}_j+U^n_j\bigr).
$$

**新旧层分离形式**（便于编程）：

$$
\Bigl[1-\Bigl(\frac r2-\frac1{12}\Bigr)\delta^2_x\Bigr]U^{n+1}
=\Bigl[1+\Bigl(\frac r2+\frac1{12}\Bigr)\delta^2_x\Bigr]U^n.
$$

$r>1/6$ 时左端 $\delta^2_x$ 的系数为负，新层仍需求解三对角方程组；$r=1/6$ 时该系数为零，退化为特殊显式更新 $U^{n+1}=(1+\frac16\delta^2_x)U^n$，这正是普通显格式在 $r=1/6$ 时的样子——说明参数代入与算子形式在端点一致。

**紧致格式为什么叫"紧致"**。【补充】紧致格式（compact scheme，又称 Hermite 格式）的一般思想是：不用加宽模板去换高阶，而是让差分算子本身带一个低阶修正因子，例如用 $\bigl(1+\frac{\Delta x^2}{12}D^2_x\bigr)$ 去"预补偿"中心差分的 $\frac{\Delta x^2}{12}u_{xxxx}$ 误差。这样模板仍只有三点（"紧"在模板宽度上），却能消掉 $\Delta x^2$ 项，把空间精度提到四阶。对热方程，紧致思想与"时空消元"结合就得到 Douglas 格式：时间上用 CN 的对称平均，空间上用 $(1+\frac{\Delta x^2}{12}D^2_x)$ 修正，再让 $\Delta t$ 与 $\Delta x^2$ 按 Douglas 关系绑定，误差主项被推到 $\Delta x^4$。所以 Douglas 格式可以看成"紧致空间离散 + 二阶时间离散 + 特定网格路径"的三合一。本课不展开 Hermite 插值的一般理论，只要求会认这个算子、会在给定 $\theta$ 时写出它的新旧层分离形式。

**怎样从 $\theta$ 形式快速认出紧致形式**。看 $\delta^+_tU$ 前的系数：若系数恒等于 1，是普通 CN；若系数是 $1+\frac{1}{12}\delta^2_x$（或除以 $\Delta x^2$ 后的 $1+\frac{\Delta x^2}{12}D^2_x$），就是紧致（Douglas）形式。因为

$$
r\theta_D=\frac r2-\frac1{12},\qquad r(1-\theta_D)=\frac r2+\frac1{12}
$$

中那个 $\pm\frac1{12}$ 正是紧致修正因子的来源：把它写成"$\frac r2$ 的对称部分 + $\frac1{12}$ 的反对称部分"，反对称部分移到左边就成了 $(1+\frac1{12}\delta^2_x)\delta^+_tU$。记住这个拆分，考场上就不必重新代入 $\theta_D$。

**关于"与作业形式对照"的边界**（第 12 次课 §3.6）：课堂上老师推出整体四阶后指出"这个特殊 $\theta$ 格式就是 Douglas 格式"，并试图与之前作业中的写法对照，提到"怎么感觉好像差个 $\mu$，哪里写错了"，随后下课。可以核实的只有两件事：$\theta$ 与网比的关系由低阶系数为零直接推出；本讲的 $\theta$ 形式与算子形式可以互相代入（上面的推导已给出）。**不能**宣称"老师已证明作业形式与本讲形式完全一致"，也不能猜补作业原式。复习时遇到这类"课堂未完成"的对照，正确处理是：先保留原始出处，再从定义独立重算，最后把"已证明 / 由画面可辨 / 仍需核对"分开陈述。

【课堂强调】老师课末试图把本讲的 θ 形式与作业板书的 Douglas 形式逐项对照，提到"差一个 $\mu$"，但下课时没有给出最终结论。本章只保留"两种写法在本文符号体系内可互相代入"这一可核实结论，不猜补作业原式，也不宣称课堂已经解决。

### 2.7 von Neumann 分析与放大因子

**思路**：截断误差回答"格式逼近方程有多准"，稳定性回答"误差会不会被放大"。von Neumann（Fourier）方法把误差拆成一系列单波模态，逐个看每一步放大多少倍；若所有波数的放大倍数都不超过 1，误差就不增长。

由于格式是线性的、系数是常数，不同波数互不耦合，只需考察单个模态

$$
U^n_j=\frac{1}{\sqrt{2\pi}}\lambda^n(\omega)e^{i\omega x_j},\qquad \omega\in\mathbb{R},
$$

其中 $1/\sqrt{2\pi}$ 只是归一化常数，真正随时间变化的是振幅因子 $\lambda(\omega)$，称为**放大因子（amplification factor）**：第 $n+1$ 层的振幅是第 $n$ 层的 $\lambda$ 倍。记 $\varphi=\omega\Delta x$，$s^2=\sin^2(\varphi/2)=\sin^2(\omega\Delta x/2)$。

**第一步：时间差**

$$
\delta^+_tU^n_j=\frac{1}{\sqrt{2\pi}}e^{i\omega x_j}\lambda^n\frac{\lambda-1}{\Delta t}.
$$

**第二步：空间二阶中心差**

$$
\delta^2_xU^n_j=U^n_{j+1}-2U^n_j+U^n_{j-1}
=\frac{1}{\sqrt{2\pi}}\lambda^ne^{i\omega x_j}\bigl(e^{i\varphi}-2+e^{-i\varphi}\bigr).
$$

用 Euler 公式 $e^{i\varphi}+e^{-i\varphi}=2\cos\varphi$，得

$$
e^{i\varphi}-2+e^{-i\varphi}=2\cos\varphi-2=-4\sin^2\frac{\varphi}{2},
$$

所以

$$
\delta^2_xU^n_j=-4\sin^2\frac{\varphi}{2}\,U^n_j
\quad\Longleftrightarrow\quad
D^2_xU^n_j=\frac{\delta^2_xU^n_j}{\Delta x^2}=-\frac{4}{\Delta x^2}\sin^2\frac{\varphi}{2}\,U^n_j.
$$

这一步是整个推导的技术核心：二阶中心差作用在单波上，等价于乘以一个只依赖波数的数（符号），微分算子因此变成一个代数因子。

**第三步：代入 θ 格式**

$$
\frac{\lambda-1}{\Delta t}\cdot\frac{1}{\sqrt{2\pi}}e^{i\omega x_j}\lambda^n
=a\Bigl[\theta\Bigl(-\frac{4}{\Delta x^2}s^2\Bigr)\lambda+(1-\theta)\Bigl(-\frac{4}{\Delta x^2}s^2\Bigr)\Bigr]\frac{1}{\sqrt{2\pi}}e^{i\omega x_j}\lambda^n.
$$

约去公共因子，两边乘 $\Delta t$，注意 $a\Delta t/\Delta x^2=a\mu=r$：

$$
\lambda-1=-4r s^2\bigl[\theta\lambda+(1-\theta)\bigr].
$$

整理得

$$
\boxed{\;\lambda(\omega)=\frac{1-4(1-\theta)r s^2}{1+4\theta r s^2}
=\frac{1-4(1-\theta)a\mu\sin^2\frac{\omega\Delta x}{2}}{1+4\theta a\mu\sin^2\frac{\omega\Delta x}{2}}\;}
$$

**分母恒正**：$\theta\in[0,1]$，$a>0$，$\mu>0$，$\sin^2\ge0$，所以 $1+4\theta a\mu s^2\ge1>0$，永远不为零。老师特意强调这一点，因为后面所有"去分母"的操作都依赖它。

**易错点**：$\lambda$ 不是常数，而是波数 $\omega$ 的函数。稳定性要求"对**所有** $\omega$ 都有 $|\lambda|\le1$"，不是"对某个 $\omega$ 成立"。求条件时要把 $s^2$ 在 $[0,1]$ 上取到最坏值 $\sin^2=1$，才能得到最苛刻的网格比限制。

### 2.8 $L^2$ 稳定性条件

**定义（离散 $L^2$ 模）**

$$
\|U^n\|_2=\Bigl(\Delta x\sum_j|U^n_j|^2\Bigr)^{1/2}.
$$

由 Parseval 恒等式（Parseval identity），离散 $L^2$ 模在 Fourier 空间等于各模态振幅平方和的积分：

$$
\Delta x\sum_j|U^n_j|^2\;\longleftrightarrow\;\int_{-\pi/\Delta x}^{\pi/\Delta x}|\hat U^n(\omega)|^2\,d\omega,
$$

而每个模态每步只乘一个 $\lambda(\omega)$，所以

$$
\int|\hat U^{n+1}|^2d\omega=\int|\lambda(\omega)|^2|\hat U^n|^2d\omega\le\max_\omega|\lambda|^2\int|\hat U^n|^2d\omega.
$$

因此若对每个波数都有 $|\lambda(\omega)|\le1$，则每个模态都不增长，叠加后 $\|U^{n+1}\|_2\le\|U^n\|_2$，这就是 $L^2$ 稳定。反过来，只要存在某个 $\omega_0$ 使 $|\lambda(\omega_0)|>1$，取初值只含该模态，就有 $\|U^n\|_2=|\lambda(\omega_0)|^n\|U^0\|_2\to\infty$，格式不稳定。这就是"逐个波数检查"合法且完备的原因：**线性 + 常系数**保证了不同波数互不耦合，最坏的那个波数决定整体。

**最小例子**：$\theta=0$、$a\mu=0.4$、$\xi=\pi$ 时 $G_E=1-4(0.4)=-0.6$，$|G_E|<1$，该模态衰减且每步变号（奇偶振荡）；$a\mu=0.6$ 时 $G_E=-1.4$，$|G_E|>1$，该模态指数增长——这就是显式格式在 $a\mu>1/2$ 时"高频先炸"的直观图像。也说明稳定性判据必须对所有 $\omega$ 成立，只看低频（$\xi\approx0$，$G_E\approx1$）会误判为稳定。

**定理 2.4（von Neumann 条件）** 对常系数线性差分格式，$L^2$ 稳定的充要条件是：存在与 $\Delta t$ 无关的常数 $C$，使得对任意 $\omega\in\mathbb{R}$，

$$
|\lambda(\omega)|\le1+C\Delta t.
$$

若 $\lambda$ 的表达式中不显含 $\Delta t$（本讲的 θ 格式即如此，$r=a\mu$ 已吸收），可取 $C=0$，条件强化为

$$
|\lambda(\omega)|\le1\qquad\forall\omega\in\mathbb{R}.
$$

老师把后一种称为"**严格的 von Neumann 条件**"。

由于本讲的 $\lambda$ 是实值（分子分母都是实数），$|\lambda|\le1$ 等价于 $-1\le\lambda\le1$。记 $r=a\mu>0$、$s^2=\sin^2(\omega\Delta x/2)\in[0,1]$、$D=1+4\theta rs^2>0$，则 $\lambda=\dfrac{1-4(1-\theta)rs^2}{D}$。

**右不等式 $\lambda\le1$**：

$$
\frac{1-4(1-\theta)rs^2}{D}\le1
\iff 1-4(1-\theta)rs^2\le1+4\theta rs^2
\iff -4(1-\theta)rs^2\le4\theta rs^2
\iff -4rs^2\le0,
$$

最后一步对任意 $r>0,s^2\ge0$ 恒成立，所以**右不等式不提供任何附加条件**。

**左不等式 $\lambda\ge-1$**：同样去分母（$D>0$），

$$
1-4(1-\theta)rs^2\ge-(1+4\theta rs^2)
\iff 2\ge4(1-2\theta)rs^2
\iff (1-2\theta)rs^2\le\frac12.
$$

左边关于 $s^2$ 是线性的，最坏情形在 $s^2=1$（即 $\omega\Delta x=\pi$，网格最速振荡模态），因此

$$
\boxed{\;(1-2\theta)a\mu\le\frac12\;}
$$

这就是全部稳定性条件。结构非常清楚：

- 若 $1-2\theta\le0$，即 $\theta\ge1/2$，左边非正，不等式对任意 $a\mu>0$ 自动成立，**无条件稳定**；
- 若 $1-2\theta>0$，即 $\theta<1/2$，则要求

$$
a\mu\le\frac{1}{2(1-2\theta)}.
$$

**特例核对**：$\theta=0$ 给出 $a\mu\le1/2$（显式格式的经典条件）；$\theta=1/2$ 给出 $0\le1/2$，无条件；$\theta=1$ 给出 $-a\mu\le1/2$，无条件。

**Douglas 的验证**：把 $1-2\theta_D=\dfrac{1}{6a\mu}$ 代入条件左边：

$$
(1-2\theta_D)a\mu=\frac{1}{6a\mu}\cdot a\mu=\frac16\le\frac12,
$$

恒成立。所以 Douglas 虽然 $\theta_D<1/2$（偏显），却仍然无条件 $L^2$ 稳定。这正是课堂上提出的疑问"偏显的格式理论上应该条件稳定，为什么代进去恒成立"的答案。

### 2.9 最大模稳定性与系数非负法

$L^2$ 模是"平均意义"的稳定：整体能量不增，但个别节点仍可能变大。最大模要求每一步、每个节点的绝对值都不超过上一层的最大值，是更强的逐点估计。证明方法不是 Fourier，而是最朴素的"系数非负 + 三角不等式"。

**第一步：把目标节点留左、其余全部移右**。从

$$
U^{n+1}_j=U^n_j+\theta r\bigl(U^{n+1}_{j+1}-2U^{n+1}_j+U^{n+1}_{j-1}\bigr)+(1-\theta)r\bigl(U^n_{j+1}-2U^n_j+U^n_{j-1}\bigr)
$$

把含 $U^{n+1}_j$ 的项移到左边：

$$
(1+2\theta r)U^{n+1}_j=\bigl[1-2(1-\theta)r\bigr]U^n_j+\theta r\bigl(U^{n+1}_{j+1}+U^{n+1}_{j-1}\bigr)+(1-\theta)r\bigl(U^n_{j+1}+U^n_{j-1}\bigr).
$$

这一步是全章关键：左边只有一个未知量 $U^{n+1}_j$，右边全是"已知层"或"同层邻居"。老师把原则说得很直白："不管显式还是隐式，最后要写成目标 $U^{n+1}_j$ 等于什么；只要不是目标，都扔到等号右边，然后要求右边系数大于等于零。"

**第二步：要求右端四个系数非负**

$$
1-2(1-\theta)r\ge0,\qquad \theta r\ge0,\qquad (1-\theta)r\ge0,\qquad 1+2\theta r>0.
$$

后两个在 $0\le\theta\le1$、$r>0$ 时自动成立，只有第一个给出实质限制：

$$
1-2(1-\theta)r\ge0\iff (1-\theta)a\mu\le\frac12.
$$

**第三步：取绝对值并用三角不等式**

$$
(1+2\theta r)\bigl|U^{n+1}_j\bigr|
\le\bigl[1-2(1-\theta)r\bigr]\bigl|U^n_j\bigr|
+\theta r\bigl(\bigl|U^{n+1}_{j+1}\bigr|+\bigl|U^{n+1}_{j-1}\bigr|\bigr)
+(1-\theta)r\bigl(\bigl|U^n_{j+1}\bigr|+\bigl|U^n_{j-1}\bigr|\bigr).
$$

把每个 $|U^m_k|$ 放大到该层最大模 $\|U^m\|_\infty=\max_k|U^m_k|$：

$$
(1+2\theta r)\bigl|U^{n+1}_j\bigr|
\le\bigl[1-2(1-\theta)r\bigr]\|U^n\|_\infty+2\theta r\|U^{n+1}\|_\infty+2(1-\theta)r\|U^n\|_\infty.
$$

关于 $\|U^n\|_\infty$ 的两项系数正好合成 1：$\bigl[1-2(1-\theta)r\bigr]+2(1-\theta)r=1$。于是

$$
(1+2\theta r)\bigl|U^{n+1}_j\bigr|\le\|U^n\|_\infty+2\theta r\|U^{n+1}\|_\infty.
$$

右端对每个 $j$ 都成立，左边取最大后仍成立；再把 $2\theta r\|U^{n+1}\|_\infty$ 移到左边，除以 $1+2\theta r$：

$$
\|U^{n+1}\|_\infty\le\|U^n\|_\infty.
$$

**定理 2.5（最大模稳定性）** 设 $0\le\theta\le1$、$a\mu>0$。当 $(1-\theta)a\mu\le1/2$ 时，θ 格式具有最大模稳定性；**仅当 $\theta=1$（全隐格式）时无条件**。$\theta<1$ 时条件为 $a\mu\le\dfrac{1}{2(1-\theta)}$。条件不满足时，上面的"系数非负"证明链断裂，不能据此断言稳定或不稳定，需另行分析。

**推论**：$\theta=0$ 给出 $a\mu\le1/2$（与 $L^2$ 条件相同）；$\theta=1/2$ 给出 $a\mu\le1$（此时 $L^2$ 已无条件，故最大模更严）；$\theta=1$ 无条件。

**两种模的条件对照**：

| $\theta$ | $L^2$ 条件 | 最大模条件 |
|---|---|---|
| $0$ | $a\mu\le1/2$ | $a\mu\le1/2$ |
| $1/4$ | $a\mu\le1$ | $a\mu\le2/3$ |
| $1/2$ | 无条件 | $a\mu\le1$ |
| $3/4$ | 无条件 | $a\mu\le2$ |
| $1$ | 无条件 | 无条件 |

对比可见：最大模的条件普遍更严，只有 $\theta=0$ 与 $\theta=1$ 两个端点重合。

**为什么"范数等价"救不了场**：在固定网格上，$\|U\|_\infty\le\Delta x^{-1/2}\|U\|_2$、$\|U\|_2\le\sqrt{L}\,\|U\|_\infty$，两种模确实等价；但等价常数依赖 $N=L/\Delta x$，网格加密时无界。稳定性要求的是"常数与网格无关"，所以在一个范数下稳定**不能**推出在另一个范数下稳定。这也是为什么必须分别证明 $L^2$ 稳定与最大模稳定，而不能用"有限维空间范数等价"一句话带过。

**两种模为什么不同**：$L^2$ 把各点误差平方求和再开方，局部增大可能被其他点的衰减"平均"掉；最大模盯的是最坏的那个点，不给平均的机会，所以条件更严。

**另一种看法（极值点论证）**：全隐格式 $(1+2r)U^{n+1}_j=U^n_j+r(U^{n+1}_{j+1}+U^{n+1}_{j-1})$ 可以这样读：$U^{n+1}_j$ 是 $U^n_j$ 与两个新层邻居的加权平均（权重 $1/(1+2r)$、$r/(1+2r)$、$r/(1+2r)$，和为 1）。加权平均不可能超过参与平均者的最大值，于是新层的最大值只能在边界取到；同理最小值也如此。这就给出无条件最大模稳定，且不需要任何系数不等式。对一般 $\theta$，若 $\theta<1$，$U^n_j$ 的系数 $1-2(1-\theta)r$ 可能为负，不再是加权平均，极值点论证失效，只能退回"系数非负"的条件。

【课堂强调】老师反复强调："先要求系数非负，才能把系数原样提出绝对值；否则放缩方向会反。"这是最大模证明的命门——若某个系数为负，$\bigl|\text{负系数}\times U\bigr|$ 不能直接放成"负系数 $\times$ 最大模"。

### 2.10 Douglas 格式的稳定区间：上界与下界

这是本章最细的一处"反转"：从 θ 格式看，Douglas 是偏显格式，$L^2$ 无条件稳定；但用最大模去证，却多出一个下界 $a\mu\ge1/6$。上界来自第一个系数非负，下界来自一个被默认掉的前提 $\theta\ge0$。

**上界**：把 $\theta_D=\frac12-\frac{1}{12a\mu}$ 代入最大模条件 $(1-\theta)a\mu\le1/2$。先算

$$
1-\theta_D=1-\Bigl(\frac12-\frac{1}{12a\mu}\Bigr)=\frac12+\frac{1}{12a\mu},
$$

再乘 $a\mu$：

$$
(1-\theta_D)a\mu=\frac12a\mu+\frac{1}{12}\le\frac12
\iff \frac12a\mu\le\frac{5}{12}
\iff a\mu\le\frac56.
$$

**下界**：最大模推导用了"右端所有系数非负"，其中两个系数是 $\theta a\mu$ 与 $(1-\theta)a\mu$。对一般 $\theta\in[0,1]$ 它们自动非负；但 Douglas 的 $\theta$ 不是事先给定的常数，而是随 $a\mu$ 变化的：

$$
\theta_D\ge0\iff \frac12-\frac{1}{12a\mu}\ge0\iff \frac{1}{12a\mu}\le\frac12\iff a\mu\ge\frac16.
$$

若 $a\mu<1/6$，则 $\theta_D<0$，系数 $\theta_Da\mu<0$，取绝对值那一步失效，最大模证明不成立。作业里要求 $a\mu\ge1/6$，正是补上了这个被默认的前提。

**定理 2.6** 在"系数非负"证明框架内，Douglas 格式具有最大模稳定性当且仅当

$$
\frac16\le a\mu\le\frac56.
$$

**数值感受（$a=1$）**：

| $a\mu$ | $\theta_D=\frac12-\frac{1}{12a\mu}$ | 最大模 | $L^2$ |
|---|---|---|---|
| $0.1$ | $\frac12-\frac{1}{1.2}\approx-0.333$ | 不满足（$\theta_D<0$，系数为负） | 稳定 |
| $1/6\approx0.167$ | $0$ | 满足（退化为显式） | 稳定 |
| $1/3$ | $1/4$ | 满足 | 稳定 |
| $5/6\approx0.833$ | $0.4$ | 满足（上界取等） | 稳定 |
| $1$ | $0.4167$ | 不满足（第一个系数为负） | 稳定 |

这张表是理解"为什么 $L^2$ 无下界"的最好材料：$a\mu=0.1$ 时 $\theta_D<0$，最大模证明失效，但 $L^2$ 依然稳定。

**为什么 $L^2$ 不需要下界**：$L^2$ 推导的关键一步是把放大因子分母 $D=1+4\theta a\mu s^2$ 作除数，只要求 $D>0$。即使 $\theta$ 取很小的负数，只要 $4|\theta|a\mu s^2<1$，分母仍为正。推导中只除了这个正数，从未要求 $\theta\ge0$。而 Douglas 的 $(1-2\theta_D)a\mu=1/6$ 与 $\theta$ 的符号无关，所以 $L^2$ 无条件成立，包括 $a\mu<1/6$、$\theta<0$ 的那一段。

一句话总结：**$L^2$ 只关心分母的正性（除法能不能做），最大模还关心分子的符号（绝对值能不能拆）**——这就是两个下界一个出现、一个不出现的根本原因。

**易错点**：说"Douglas 无条件稳定"时必须补充"$L^2$ 模"。它对最大模并不是无条件的，而是 $1/6\le a\mu\le5/6$。考试若只写"无条件稳定"而不指明模，容易被判不完整。

### 2.11 修正方程、数值耗散与数值色散

【补充】修正方程（modified equation）课堂没有展开，但它能把前面所有零散的误差项串成一条主线：差分格式实际在解的不是原方程，而是原方程加了一串高阶项。

**构造**：设 $u$ 是差分格式的精确解（在节点上与数值解相同，但看成光滑函数）。把 §2.1 的展开反过来用，令 $\tau^n_j=0$：

$$
(u_t-au_{xx})+\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}=0,
$$

即

$$
u_t=au_{xx}-\Bigl[\Bigl(\frac12-\theta\Bigr)\Delta t-\frac{\Delta x^2}{12a}\Bigr]u_{tt}+\cdots
$$

再用 $u_{tt}=a^2u_{xxxx}$：

$$
\boxed{\;u_t=au_{xx}+a\Delta x^2\Bigl[\frac1{12}-\Bigl(\frac12-\theta\Bigr)a\mu\Bigr]u_{xxxx}+O(\Delta x^4,\Delta x^2\Delta t,\Delta t^2)\;}
$$

括号记作 $c(\theta)=\frac1{12}-(\frac12-\theta)a\mu$，称为**有效扩散系数（effective diffusivity）**的修正量。它与 §2.3 中"合并 $u_{tt}$ 系数"是同一个括号、只差符号——并非巧合：让截断误差的 $u_{tt}$ 项消失，等价于让修正方程的 $u_{xxxx}$ 项消失。

**三种情形**：

- $c>0$：有效扩散增强，高频成分被额外抹平，称**数值耗散（numerical dissipation）**，对稳定性有利；
- $c<0$：有效扩散减弱，高频成分衰减变慢，称**反耗散（anti-dissipation）**；若 $c\omega^2>a$，甚至会出现负扩散；
- $c=0$：主项消失，格式精度提高一阶以上。

**对 θ 格式**：

| $\theta$ | $c(\theta)$ | 性质 |
|---|---|---|
| $0$ | $\frac1{12}-\frac12a\mu$ | $a\mu<1/6$ 时为正，数值耗散；$a\mu>1/6$ 时为负，反耗散（但 $a\mu\le1/2$ 内仍稳定） |
| $1/2$ | $\frac1{12}>0$ | 数值耗散（弱），$L^2$ 稳定；高频模态 $\lambda\to-1$，见下 |
| $1$ | $\frac1{12}+\frac12a\mu>0$ | 数值耗散（最强），与"全隐阻尼大"一致 |
| 使 $c=0$ 的 $\theta$ | $a\mu=\frac{1}{6(1-2\theta)}$ | 即 Douglas 关系，主项升到四阶 |

**CN 的"看似危险"**：$c(1/2)=1/12>0$，其实是**耗散**而非反耗散——有效扩散增强，高频被多抹平一点。真正需要解释的是另一件事：由放大因子

$$
\lambda=\frac{1-2r}{1+2r}\qquad(s^2=1),
$$

当 $r=a\mu$ 很大时 $\lambda\to-1$，高频模态几乎不衰减且每步变号，表现为网格尺度的奇偶振荡；但 $|\lambda|<1$ 恒成立（$r>0$），所以 $L^2$ 稳定、最大模却可能不满足（§2.9 的 $a\mu\le1$）。换句话说，CN 的麻烦不是"负扩散"，而是"高频阻尼不足 + 符号翻转"。

【复习推断】有些整理稿把 CN 标成"反耗散"，与公式 $c(1/2)=1/12>0$ 矛盾。判断耗散方向时以 $c(\theta)$ 的符号为准：$c>0$ 是额外阻尼（耗散），$c<0$ 才是反耗散。

**数值色散（numerical dispersion）**：若放大因子是复数 $\lambda=|\lambda|e^{-i\Psi(\omega)}$，则每一步有一个相位 $\Psi$。定义数值相速度 $c_{\text{num}}(\omega)=\dfrac{\Psi(\omega)}{\omega\Delta t}$。若 $c_{\text{num}}$ 随 $\omega$ 变化，不同波数的波以不同速度传播，波形逐渐散开，这就是数值色散。对 θ 格式，$\lambda$ 是实数，相位只有 $0$ 或 $\pi$：前者无相位误差，后者对应网格尺度的符号翻转（奇偶振荡），不是物理传播。因此 θ 格式的误差是纯振幅型（耗散/反耗散），没有通常意义的色散。到 Richardson 格式，$\lambda$ 变成复数，色散才真正出现。

**易错点**：修正方程描述的是"数值解在网格上实际满足的方程"，它的高阶项依赖 $\Delta t,\Delta x$，不能把它当成原 PDE 的精确等价。判断耗散/色散时可以用它；但若把高阶项丢掉后反过来宣称"格式精确满足 $u_t=au_{xx}$"，就犯了循环论证。

### 2.12 Richardson 三层格式及其无条件不稳定

讲完 θ 格式，老师用最后几分钟开了个新头：把时间方向也换成中心差，得到三层显式的 Richardson 格式。它的截断误差是二阶，看起来比显式 Euler 好，但对扩散方程却是无条件不稳定的。这个反例说明：精度高不等于能用，稳定性是独立的一道门槛。

**格式**：把离散焦点放在 $t_n$，时间导数用跨过 $t_n$ 的中心差：

$$
\frac{U^{n+1}_j-U^{n-1}_j}{2\Delta t}=a\,\frac{\delta^2_xU^n_j}{\Delta x^2}.
$$

它用到 $t_{n-1},t_n,t_{n+1}$ 三层，空间仍是 $j-1,j,j+1$ 三点，所以是一个**三层五点显式格式**；$U^{n+1}$ 只出现在左边、右边全是已知层，推进时不需要解方程。

**启动问题（三层格式的共性）**：三层格式需要两个初始层 $U^0$ 与 $U^1$，而 $U^1$ 不能由格式自身给出。实际计算中常用一步两层格式（显式 Euler 或 CN）先算出 $U^1$，再用 Richardson 递推。这样引入的启动误差若不低于格式本身的截断误差，会把整体精度拉低；补救办法是用足够高阶的两层格式启动，或对第一步做局部加密。【补充】这一点在考试中一般只要求指出"三层格式需要两个初值层"，不要求构造启动格式。

**时间中心差为什么是二阶**：把 $u^{n+1}$ 与 $u^{n-1}$ 分别在 $t_n$ 展开，相减，偶次项全部消去：

$$
u^{n+1}-u^{n-1}=2\Delta t\,u_t+\frac{\Delta t^3}{3}u_{ttt}+O(\Delta t^5)
\Longrightarrow
\frac{u^{n+1}-u^{n-1}}{2\Delta t}=u_t+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^4).
$$

**截断误差**：空间项仍用 §1.6 的展开，于是

$$
\tau^n_j=\frac{\Delta t^2}{6}u_{ttt}-\frac{a\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4),
$$

两项分别是 $O(\Delta t^2)$ 与 $O(\Delta x^2)$，故 Richardson 格式形式上具有 $(2,2)$ 阶精度——与 CN 同阶，而且完全显式。

**稳定性**：代入模态 $U^n_j=\lambda^ne^{i\omega x_j}$，略去归一化常数：

$$
\frac{\lambda^{n+1}-\lambda^{n-1}}{2\Delta t}=a\Bigl(-\frac{4}{\Delta x^2}s^2\Bigr)\lambda^n.
$$

两边乘 $2\Delta t$，记 $r=a\mu$：

$$
\lambda^{n+1}-\lambda^{n-1}=-8rs^2\lambda^n.
$$

同除以 $\lambda^{n-1}$，得到关于 $\lambda$ 的二次方程：

$$
\boxed{\;\lambda^2+8rs^2\lambda-1=0\;}
$$

两根之积为 $-1$。判别式 $64r^2s^4+4>0$，两根都是实数。若两根都满足 $|\lambda|\le1$，因乘积绝对值为 1，只能有 $|\lambda_1|=|\lambda_2|=1$；但此时乘积为 $+1$ 或 $-1$，而两根同号才能乘积为正，异号时一根为正、一根为负，负根小于 $-1$ 或正根大于 1（除非两根恰为 $\pm1$，对应 $s=0$ 的零波数）。

更直接地解出：

$$
\lambda=-4rs^2\pm\sqrt{16r^2s^4+1},
$$

取负号的那个根：

$$
\lambda_-=-4rs^2-\sqrt{16r^2s^4+1}<-1\qquad(s>0).
$$

所以只要存在非零波数，就有一个模态每步放大超过 1 倍。**格式无条件不稳定，与 $\Delta t,\Delta x$ 取多小无关。**

【课堂强调】Richardson 是上机作业的一部分，要求同学们自己动手验证"二阶精度却不能用"的现象；本节课只开了头，没有展开稳定性证明。上面的二次方程证明可作为该作业的理论依据。

**对照表**：

| 项目 | θ 格式 | Richardson 格式 |
|---|---|---|
| 时间层数 | 两层 | 三层 |
| 时间精度 | 一阶（$\theta=1/2$ 时二阶） | 二阶 |
| 空间精度 | 二阶 | 二阶 |
| 推进方式 | 显式或解三对角 | 完全显式 |
| $L^2$ 稳定性 | $\theta\ge1/2$ 无条件 | 无条件不稳定 |

### 2.13 【补充】相容性、稳定性与收敛性的关系

本课反复在"精度"与"稳定性"之间划线，这里把这条线背后的逻辑讲清楚（属于知识库补充，不是课堂原话）。

- **相容性（consistency）**：$\tau^n_j\to0$（当 $\Delta t,\Delta x\to0$），即差分格式在极限下逼近原 PDE。本章算出的所有主项，本质都是在验证相容性并给出相容阶。
- **稳定性（stability）**：对任意初值，$\|U^n\|\le C\|U^0\|$，$C$ 与 $\Delta t$ 无关。$L^2$ 稳定与最大模稳定是两种不同的稳定性。
- **收敛性（convergence）**：固定节点 $(x_j,t_n)$，$U^n_j\to u(x_j,t_n)$。

**Lax 等价定理（Lax equivalence theorem）**：对适定的线性初值问题，相容 + 稳定 $\iff$ 收敛。它解释了为什么本章要把两件事都算一遍：

1. Richardson 格式相容且 $(2,2)$ 阶，但不稳定，所以**不收敛**——这不是矛盾，而是定理的另一半；
2. 显式格式相容，只在 $a\mu\le1/2$ 时稳定，所以只在满足条件时收敛；
3. CN 相容且 $L^2$ 无条件稳定，故 $L^2$ 意义下无条件收敛。

**误差估计的形式**：若格式 $(q,p)$ 阶且稳定，则

$$
\|U^n-u(\cdot,t_n)\|\le C\bigl(\Delta t^p+\Delta x^q\bigr),
$$

$C$ 依赖真解的高阶导数与时间区间长度，但与网格无关。这条估计说明"阶数"是收敛速度的指数，而不是某一步的误差大小；也说明为什么局部截断误差要写成"第一个非零主项"——那个主项正是误差估计里的常数的来源。

**一句话**：精度回答"每一步差多少"，稳定性回答"差的那一点点会不会被放大"，收敛回答"最终能不能逼近"。三者缺一不可。

## 3. 算法 / 解题步骤

### 3.1 求任一格式截断误差主项的四步通法

1. **归一化**：把差分式除以 $\Delta t$（或写成 $\delta^+_t$ 形式），使它与 $u_t-au_{xx}=0$ 一一对应。漏除 $\Delta t$ 会让时间阶数整体错一位。
2. **同点展开**：所有真解值与导数统一在 $(x_j,t_n)$ 展开；隐式项先按 $t$ 展开，再按 $\Delta t$ 展开。
3. **PDE 消元**：用 $u_t=au_{xx}$ 及其推论（$u_{tt}=a^2u_{xxxx}$、$u_{ttt}=a^3u_{xxxxxx}$ 等）把时间导数换成空间导数，寻找可抵消项。
4. **主项核验**：写出第一个非零系数；若参数使之为零，回到第 2 步续展一阶，直到出现非零项为止。

### 3.2 判定 θ 格式阶数的流程

1. 写出一般展开 $\tau=[(\frac12-\theta)\Delta t-\frac{\Delta x^2}{12a}]u_{tt}+O(\Delta t^2+\Delta t\Delta x^2+\Delta x^4)$。
2. 若 $\theta\ne1/2$：时间一阶项非零，判 $(2,1)$，结束。
3. 若 $\theta=1/2$：时间一阶项为零，补出 $\Delta t^2$ 项，得 $-\frac{\Delta t^2}{12}u_{ttt}-\frac{\Delta x^2}{12a}u_{tt}$，判 $(2,2)$（CN）。
4. 若进一步令 $(\frac12-\theta)\Delta t=\frac{\Delta x^2}{12a}$：进入 Douglas，写出 $q=1-2\theta$，用 $\Delta x^2=6aq\Delta t$ 把剩余项化为 $\Delta x^4u_{ttt}$，检查 $P(\theta)=9\theta^2-9\theta+1$ 是否为零。
5. 若 $P(\theta)\ne0$：判整体四阶；若 $P(\theta)=0$：只能判"当前四阶系数为零，需继续展开"，不得宣布六阶。

### 3.3 von Neumann 稳定性判定步骤

1. 代入 $U^n_j=\lambda^ne^{i\omega x_j}$，用 $\delta^2_xU=-\frac{4}{\Delta x^2}\sin^2\frac{\omega\Delta x}{2}U$ 化简。
2. 约去公共因子，解出 $\lambda(\omega)$。
3. 检查分母是否恒正（保证除法合法）。
4. 解 $-1\le\lambda\le1$ 两支不等式，注意最坏情形取 $s^2=1$。
5. 按 $1-2\theta$ 的符号分"无条件/条件"两支，写出条件。

### 3.4 最大模稳定性证明步骤

1. 把格式写成"$U^{n+1}_j$ 留左、其余移右"。
2. 列出右端所有系数，要求非负（这一步决定了条件）。
3. 两边取绝对值，用三角不等式把绝对值分配到各项（系数非负才能原样提出）。
4. 把 $|U^m_k|$ 放大到 $\|U^m\|_\infty$，合并同层系数（通常恰好合成 1）。
5. 移项、除以正系数，得 $\|U^{n+1}\|_\infty\le\|U^n\|_\infty$。

### 3.5 手算 Douglas 参数与主项的步骤

1. 由 $\theta_D=\frac12-\frac{1}{12a\mu}$ 算 $\theta_D$（先算 $a\mu$）。
2. 算 $q=1-2\theta_D$，并验证 $\Delta t=\Delta x^2/(6aq)$ 与题给 $\mu$ 一致。
3. 算 $P(\theta_D)=9\theta_D^2-9\theta_D+1$，判断是否为零。
4. 代 $\tau_D=\frac{\Delta t^2}{15}P(\theta_D)u_{ttt}$ 或 $\frac{P(\theta_D)}{540a^2q^2}\Delta x^4u_{ttt}$，写出数值系数。
5. 用 $\theta=0$、$a\mu=1/6$ 的自检快速验算代数。

### 3.6 用追赶法（Thomas 算法）解隐式步的三对角方程组

θ 格式在 $\theta>0$ 时每一步都要解

$$
a_jU^{n+1}_{j-1}+b_jU^{n+1}_j+c_jU^{n+1}_{j+1}=d_j,\qquad j=1,\dots,N-1,
$$

其中 $a_j=c_j=-\theta r$、$b_j=1+2\theta r$、$d_j=(1-\theta)rU^n_{j-1}+[1-2(1-\theta)r]U^n_j+(1-\theta)rU^n_{j+1}$（两端 $a_1=c_{N-1}=0$，Dirichlet 边界值已并入右端）。三对角系统用追赶法（Thomas algorithm）在 $O(N)$ 次运算内求解：

1. **前向消元**：令 $c'_1=c_1/b_1$、$d'_1=d_1/b_1$；对 $j=2,\dots,N-1$，

$$
c'_j=\frac{c_j}{b_j-a_jc'_{j-1}},\qquad
d'_j=\frac{d_j-a_jd'_{j-1}}{b_j-a_jc'_{j-1}}.
$$

2. **回代**：$U_{N-1}=d'_{N-1}$；对 $j=N-2,\dots,1$，

$$
U_j=d'_j-c'_jU_{j+1}.
$$

**手算验证（接例 4.9）**：$a=c=-0.25$、$b=1.5$、$d=(0.60355,0.85355,0.60355)$。

- $j=1$：$c'_1=-0.25/1.5=-0.166667$，$d'_1=0.60355/1.5=0.402367$；
- $j=2$：分母 $=1.5-(-0.25)(-0.166667)=1.458333$，$c'_2=-0.25/1.458333=-0.171429$，$d'_2=(0.85355+0.25\times0.402367)/1.458333=0.654271$；
- $j=3$：分母 $=1.5-(-0.25)(-0.171429)=1.457143$，$d'_3=(0.60355+0.25\times0.654271)/1.457143=0.526456$；
- 回代：$U_3=0.526456$，$U_2=0.654271+0.171429\times0.526456=0.744520$，$U_1=0.402367+0.166667\times0.744520=0.526454$。

与例 4.9 的对称解法完全一致，说明追赶法没有引入误差。

### 3.7 稳定性判定的三个快速检查

1. **单调性检查**：$\lambda(X)=\dfrac{1-4(1-\theta)X}{1+4\theta X}$（$X=a\mu s^2$）关于 $X$ 单调递减，因为

$$
\frac{d\lambda}{dX}=\frac{-4(1-\theta)(1+4\theta X)-4\theta(1-4(1-\theta)X)}{(1+4\theta X)^2}
=\frac{-4}{(1+4\theta X)^2}<0.
$$

所以最坏情形一定在 $X$ 最大处，即 $s^2=1$、$X=a\mu$。这比"逐点讨论"更快，也能避免漏掉端点。

2. **端值检查**：$\theta=0$ 应回到 $a\mu\le1/2$，$\theta=1/2$ 应无条件，$\theta=1$ 应无条件。三个端点对不上，说明不等式解错。

3. **量纲检查**：所有稳定性条件必须是"$a\mu$ 与纯数比较"，因为 $a\mu=a\Delta t/\Delta x^2$ 无量纲。若条件里出现 $\Delta t$ 或 $\Delta x$ 单独一项，必错。

## 4. 典型例题

### 例 4.1 一般 θ 的主项（$a=2,\ \theta=1/3$）

**题**：取 $a=2$、$\theta=1/3$，在 $\Delta t$ 与 $\Delta x$ 独立趋零时，写出首个低阶主项并判断阶数。

**解**：代入公式

$$
\tau=\Bigl[\Bigl(\frac12-\frac13\Bigr)\Delta t-\frac{\Delta x^2}{12\cdot2}\Bigr]u_{tt}+O(\Delta t^2+\Delta t\Delta x^2+\Delta x^4)
=\Bigl(\frac{\Delta t}{6}-\frac{\Delta x^2}{24}\Bigr)u_{tt}+\cdots
$$

两个系数 $1/6\ne0$、$-1/24\ne0$，故为 $(2,1)$ 阶。

**验算**：$\frac12-\frac13=\frac16$ ✓；$\frac{1}{12a}=\frac{1}{24}$ ✓。

### 例 4.2 CN 主项的数值系数（$a=3,\ \Delta x=0.1,\ \Delta t=0.02$）

**题**：取 $a=3$、$\Delta x=0.1$、$\Delta t=0.02$，写出 CN 的两个二阶主项系数。

**解**：由

$$
\tau_{\mathrm{CN}}=-\frac{\Delta x^2}{12a}u_{tt}-\frac{\Delta t^2}{12}u_{ttt}+\cdots
$$

得

$$
-\frac{\Delta x^2}{12a}=-\frac{0.01}{36}=-\frac{1}{3600},\qquad
-\frac{\Delta t^2}{12}=-\frac{0.0004}{12}=-\frac{1}{30000}.
$$

所以

$$
\tau_{\mathrm{CN}}=-\frac{1}{3600}u_{tt}-\frac{1}{30000}u_{ttt}+\cdots
$$

两个系数均非零，对应空间、时间均为二阶。

**验算**：$\Delta x^2=0.01$，$12a=36$，$0.01/36=1/3600$ ✓；$\Delta t^2=0.0004$，除以 12 得 $1/30000$ ✓。

### 例 4.3 Douglas 参数与四阶系数（$a=2,\ \mu=1/3$）

**题**：取 $a=2$、$\mu=1/3$，求 $\theta_D$，并写出四阶主项。

**解**：先算

$$
\theta_D=\frac12-\frac{1}{12\cdot2\cdot(1/3)}=\frac12-\frac18=\frac38,
$$

$$
q=1-2\theta_D=1-\frac34=\frac14,\qquad \Delta t=\mu\Delta x^2=\frac{\Delta x^2}{3}.
$$

用紧致关系核对：$\Delta x^2/(6aq)=\Delta x^2/(6\cdot2\cdot\frac14)=\Delta x^2/3$ ✓。

$$
P(\theta_D)=9\Bigl(\frac38\Bigr)^2-9\Bigl(\frac38\Bigr)+1=\frac{81}{64}-\frac{216}{64}+\frac{64}{64}=-\frac{71}{64}\ne0.
$$

系数非零，因此该参数组合沿固定 $\mu$ 加密时整体四阶。主项：

$$
\tau_D=\frac{\Delta t^2}{15}P(\theta_D)u_{ttt}=\frac{\Delta x^4}{9}\cdot\frac{1}{15}\cdot\Bigl(-\frac{71}{64}\Bigr)u_{ttt}
=-\frac{71}{8640}\Delta x^4u_{ttt}+O(\Delta x^6).
$$

**验算**：$\Delta t^2=\Delta x^4/9$；$9\cdot15\cdot64=8640$ ✓。

### 例 4.4 四种 θ 的 $L^2$ 判定

**题**：分别判断 $\theta=0,\ 1/4,\ 1/2,\ 1$ 及 Douglas 取值下 θ 格式的 $L^2$ 稳定性。

**解**：统一用 $(1-2\theta)a\mu\le1/2$。

1. $\theta=0$：$a\mu\le1/2$，显式格式的经典条件；
2. $\theta=1/4$：$\frac12a\mu\le\frac12\Rightarrow a\mu\le1$；
3. $\theta=1/2$：左边为 0，无条件；
4. $\theta=1$：左边 $-a\mu<0$，无条件；
5. Douglas：$(1-2\theta_D)a\mu=\frac16\le\frac12$，无条件。

**结论**：随着 $\theta$ 从 0 增到 $1/2$，允许的网格比从 $1/2$ 增到无穷；跨过 $1/2$ 后不再有约束。

### 例 4.5 三种典型 θ 的最大模条件

**题**：求 $\theta=0,\ 1/2,\ 1$ 时 θ 格式的最大模稳定条件，并与 $L^2$ 条件比较。

**解**：用 $(1-\theta)a\mu\le1/2$。

1. $\theta=0$：$a\mu\le1/2$，与 $L^2$ 相同；
2. $\theta=1/2$：$\frac12a\mu\le\frac12\Rightarrow a\mu\le1$；而 $L^2$ 已无条件，故最大模更严；
3. $\theta=1$：左边为 0，无条件，与 $L^2$ 一致。

所以只有在两个端点 $\theta=0$ 与 $\theta=1$，两种模的条件才重合；中间区域最大模严格更严。

### 例 4.6 Douglas 的最大模区间

**题**：证明 Douglas 格式具有最大模稳定性当且仅当 $1/6\le a\mu\le5/6$（在系数非负证明的框架内）。

**解**：**充分性**。若 $1/6\le a\mu\le5/6$，则 $\theta_D=\frac12-\frac{1}{12a\mu}\in[0,\frac12)$，两个邻居系数 $\theta_Da\mu$、$(1-\theta_D)a\mu$ 均非负；又

$$
(1-\theta_D)a\mu=\frac12a\mu+\frac1{12}\le\frac12,
$$

故系数非负条件全部满足，最大模不增。

**必要性**（在"必须系数非负"的框架内）。若 $a\mu<1/6$，则 $\theta_D<0$，系数 $\theta_Da\mu<0$，取绝对值那一步失效；若 $a\mu>5/6$，则 $\frac12a\mu+\frac1{12}>\frac12$，第一个系数为负，同样失效。故区间为 $[1/6,5/6]$。

**对比**：$L^2$ 条件 $(1-2\theta_D)a\mu=1/6\le1/2$ 对整个区间（甚至 $a\mu<1/6$、$\theta_D<0$）都成立。

### 例 4.7 显式格式 $a\mu=1/6$ 的修正方程

**题**：对显式格式（$\theta=0$），取 $a\mu=1/6$，求修正方程到首个非零项，并判断它是耗散还是反耗散。

**解**：在 $c(\theta)=\frac1{12}-(\frac12-\theta)a\mu$ 中令 $\theta=0$：

$$
c(0)=\frac1{12}-\frac12\cdot\frac16=\frac1{12}-\frac1{12}=0.
$$

主项消失，必须再展开一阶。由 §2.1 保留到 $u_{ttt}$：

$$
\tau^n_j=\Bigl[\frac{\Delta t^2}{6}-\frac{\Delta x^4}{360a^2}\Bigr]u_{ttt}+O(\Delta x^6).
$$

用 $\Delta t=\Delta x^2/(6a)$：

$$
\frac{\Delta t^2}{6}=\frac{\Delta x^4}{216a^2},\qquad
\frac{\Delta x^4}{216a^2}-\frac{\Delta x^4}{360a^2}=\Delta x^4\cdot\frac{5-3}{1080a^2}=\frac{\Delta x^4}{540a^2}.
$$

再把 $u_{ttt}$ 换回空间导数（$u_{ttt}=a^3u_{xxxxxx}$）：

$$
\tau^n_j=\frac{a\Delta x^4}{540}u_{xxxxxx}+O(\Delta x^6).
$$

修正方程为

$$
u_t=au_{xx}-\frac{a\Delta x^4}{540}u_{xxxxxx}+\cdots
$$

符号为负，六阶导数项起数值耗散作用，但量级只有 $O(\Delta x^4)$，比一般显式格式的 $O(\Delta x^2)$ 小得多。这也说明 $a\mu=1/6$ 是显式格式精度最高的网格比。

### 例 4.8 Richardson 格式的不稳定（手算）

**题**：取 $a\mu=1/2$、最坏模态 $s^2=1$，求 Richardson 格式的放大因子并判断稳定性。

**解**：二次方程 $\lambda^2+4\lambda-1=0$，根为

$$
\lambda=-2\pm\sqrt5,\qquad \lambda_-=-2-\sqrt5\approx-4.236.
$$

$|\lambda_-|>1$，故不稳定；$s^2=1$ 对应 $\omega\Delta x=\pi$，即网格最速振荡模态。取 $a\mu=1/10$ 时 $\lambda^2+0.8\lambda-1=0$，$\lambda_-=-0.4-\sqrt{1.16}\approx-1.477$，仍然超 1——说明对任何正 $a\mu$ 都有 $|\lambda_-|>1$，无条件不稳定。

### 例 4.9 手算一步 CN 格式（可完整验算）

**题**：取 $L=1$、$N=4$、$a=1$、$r=a\mu=1/2$（故 $\Delta x=0.25$、$\Delta t=r\Delta x^2=0.03125$），初值 $u_0(x)=\sin(\pi x)$，边界 $u(0,t)=u(1,t)=0$。用 CN 格式走一步，求内点 $U^1_1,U^1_2,U^1_3$，并与精确解比较。

**思路**：先把 CN 写成"左端三对角、右端显式"的形式，再代入具体数。$\theta=1/2$ 的格式为

$$
\Bigl(1-\frac r2\delta^2_x\Bigr)U^{n+1}_j=\Bigl(1+\frac r2\delta^2_x\Bigr)U^n_j,\qquad \frac r2=\frac14.
$$

**板书过程**。

*第一步：算右端*。初值在三个内点：$U^0_1=U^0_3=\sin\frac{\pi}{4}=\frac{\sqrt2}{2}\approx0.70711$，$U^0_2=\sin\frac{\pi}{2}=1$，$U^0_0=U^0_4=0$。

$$
\delta^2_xU^0_1=U^0_2-2U^0_1+U^0_0=1-1.41421=-0.41421,
$$
$$
\delta^2_xU^0_2=U^0_3-2U^0_2+U^0_1=0.70711-2+0.70711=-0.58579,
$$

$\delta^2_xU^0_3=-0.41421$（对称）。于是右端

$$
b_1=0.70711+\tfrac14(-0.41421)=0.60355,\quad
b_2=1+\tfrac14(-0.58579)=0.85355,\quad
b_3=0.60355.
$$

*第二步：写左端矩阵*。展开 $\bigl(1-\frac r2\delta^2_x\bigr)$ 得 $(1+r)U^{n+1}_j-\frac r2(U^{n+1}_{j-1}+U^{n+1}_{j+1})$，即 $1.5U^{n+1}_j-0.25(U^{n+1}_{j-1}+U^{n+1}_{j+1})$。方程组为

$$
\begin{pmatrix}
1.5 & -0.25 & 0\\
-0.25 & 1.5 & -0.25\\
0 & -0.25 & 1.5
\end{pmatrix}
\begin{pmatrix}U^1_1\\U^1_2\\U^1_3\end{pmatrix}
=\begin{pmatrix}0.60355\\0.85355\\0.60355\end{pmatrix}.
$$

*第三步：解方程组*。由对称性设 $U^1_1=U^1_3=t$、$U^1_2=m$，则

$$
1.5t-0.25m=0.60355,\qquad -0.5t+1.5m=0.85355.
$$

第一式解出 $t=0.40237+0.16667m$，代入第二式：

$$
-0.20118-0.08333m+1.5m=0.85355\Rightarrow1.41667m=1.05473\Rightarrow m=0.74452,
$$

$$
t=0.40237+0.12409=0.52645.
$$

所以 $(U^1_1,U^1_2,U^1_3)\approx(0.5265,\ 0.7445,\ 0.5265)$。

*第四步：与精确解比较*。精确解为 $u(x,t)=e^{-a\pi^2t}\sin(\pi x)$，在 $t=\Delta t=0.03125$ 时

$$
e^{-\pi^2\times0.03125}=e^{-0.30843}\approx0.7346,
$$

故精确值为 $(0.7346\times0.70711,\ 0.7346,\ 0.7346\times0.70711)\approx(0.5194,\ 0.7346,\ 0.5194)$。数值解略大（0.5265 对 0.5194，相对误差约 1.4%），符合 CN 在该网格下的精度水平。

**验算**：把解代回第一式，$1.5\times0.52645-0.25\times0.74452=0.78968-0.18613=0.60355$ ✓；代回第二式，$-0.25\times0.52645+1.5\times0.74452-0.25\times0.52645=-0.26323+1.11678=0.85355$ ✓。方程组确实被满足。

**变式**：若把 $\theta$ 改成 1（全隐），左端系数变为 $1+2r=2$、右端变为 $U^n_j$，同样手算可得更"钝"的一步（数值偏小），说明全隐格式的数值耗散更强；若 $\theta=0$，则完全显式，$U^1_j=U^0_j+r\delta^2_xU^0_j$，一步即可算出，但需要 $r\le1/2$ 才稳定——本题恰好取在边界 $r=1/2$。

### 例 4.10 从 $\theta_D$ 写出算子形式（$a=2,\ \mu=1/3$）

**题**：取 $a=2$、$\mu=1/3$（同例 4.3），写出 Douglas 格式的算子形式，并验证 $r\theta_D$ 与 $r(1-\theta_D)$ 的拆分。

**解**：$r=a\mu=2/3$，$\theta_D=3/8$。先算

$$
r\theta_D=\frac23\cdot\frac38=\frac14,\qquad
r(1-\theta_D)=\frac23\cdot\frac58=\frac5{12}.
$$

用拆分公式核对：$\frac r2-\frac1{12}=\frac13-\frac1{12}=\frac14$ ✓；$\frac r2+\frac1{12}=\frac13+\frac1{12}=\frac5{12}$ ✓。于是 θ 形式

$$
\delta^+_tU^n=\frac14\delta^2_xU^{n+1}+\frac5{12}\delta^2_xU^n
$$

可整理为紧致形式

$$
\Bigl(1+\frac1{12}\delta^2_x\Bigr)\delta^+_tU^n=\frac r2\delta^2_x\bigl(U^{n+1}+U^n\bigr)
=\frac13\delta^2_x\bigl(U^{n+1}+U^n\bigr),
$$

新旧层分离形式为

$$
\Bigl(1-\frac14\delta^2_x\Bigr)U^{n+1}=\Bigl(1+\frac5{12}\delta^2_x\Bigr)U^n.
$$

**验算**：把分离形式展开，$U^{n+1}-\frac14\delta^2U^{n+1}=U^n+\frac5{12}\delta^2U^n$，移项得 $U^{n+1}-U^n=\frac14\delta^2U^{n+1}+\frac5{12}\delta^2U^n$，正是上面的 θ 形式 ✓。因为 $r=2/3>1/6$，左端 $\delta^2_x$ 系数 $-\frac14\ne0$，新层仍需解三对角方程组。

### 例 4.11 CN 的修正方程与"反耗散为什么不可怕"

**题**：取 $\theta=1/2$、$a=1$、$\Delta x=0.1$，写出 CN 的修正方程主项，并求最高可分辨波数处有效扩散是否为正。

**解**：$c(1/2)=\frac1{12}-0\cdot a\mu=\frac1{12}>0$，故

$$
u_t=au_{xx}+\frac{a\Delta x^2}{12}u_{xxxx}+\cdots
$$

即修正方程比原方程多一个正扩散项，属反耗散（有效扩散减弱，衰减变慢，但不反向）。最高可分辨波数 $\omega_{\max}=\pi/\Delta x=10\pi$，于是

$$
c\omega_{\max}^2=a\Delta x^2\cdot\frac1{12}\cdot\frac{\pi^2}{\Delta x^2}=\frac{a\pi^2}{12}\approx0.822<a=1.
$$

所以 $a-c\omega^2\ge0.178>0$，有效扩散始终为正，不会出现负扩散。这就是 CN 在 $L^2$ 意义下始终稳定的"物理版"解释：反耗散只让高频衰减变慢，没有让它们增长。

**注意**：$\Delta x$ 在 $c\omega^2$ 中恰好抵消，所以这个结论与网格无关，只依赖 $\pi^2/12<1$ 这个纯数事实。

### 例 4.12 特殊根与网格比的核对（$a=1$）

**题**：取 $a=1$，在 Douglas 条件且 $\theta=\theta^*$ 时求 $\mu$，验证四阶系数为零，并判断该点是否最大模稳定。

**解**：$\theta^*=\frac{3-\sqrt5}{6}\approx0.127323$，$\frac12-\theta^*=\frac{\sqrt5}{6}$。由

$$
a\mu=\frac{1}{12(1/2-\theta^*)}=\frac{1}{12\cdot\sqrt5/6}=\frac{1}{2\sqrt5}\approx0.223607
$$

得 $\mu\approx0.223607$（$a=1$）。核对 Douglas 关系：$q=1-2\theta^*=\frac{\sqrt5}{3}\approx0.745356$，$\Delta t=\frac{\Delta x^2}{6aq}=\frac{\Delta x^2}{2\sqrt5}=\mu\Delta x^2$ ✓。

再算 $P(\theta^*)=9(\theta^*)^2-9\theta^*+1$。由 $\theta^*$ 是方程 $9\theta^2-9\theta+1=0$ 的根，直接得 $P=0$。因此当前 $\Delta x^4$ 主项为零，**不能**宣布整体四阶（也不能宣布六阶），必须继续展开。

稳定性：$a\mu=0.2236\in[1/6,5/6]=[0.1667,0.8333]$，故在系数非负框架内最大模稳定；$L^2$ 无条件稳定。所以这个特殊点是"稳定但精度待定"，而不是"格式失效"。

**变式**：另一根 $\frac{3+\sqrt5}{6}\approx0.873$ 不在 $[0,1/2)$ 内，对应 $\theta>1/2$，不满足 Douglas 的"偏显"设定，故本章不讨论。

## 5. 易错点与反例

**易错点 1：忘记除以 $\Delta t$，把"紧凑格式"直接当残差。** 若只把真解代入 $\tilde R^n_j=\delta^+_tu^n_j-a\mu[\cdots]$ 而不除 $\Delta t$，得到的量比真正的 $\tau$ 大一个 $\Delta t$，时间阶数会整体错一位（把 $(2,1)$ 读成 $(2,2)$）。正确做法：先归一化成 $\tau=\frac{u^{n+1}-u^n}{\Delta t}-a[\cdots]$ 再展开。

**易错点 2：$\theta$ 加权的对象颠倒。** $\theta$ 乘的是隐式部分（$t_{n+1}$ 层的 $D^2_x$），$1-\theta$ 乘的是显式部分（$t_n$ 层）。颠倒后 $\theta=1$ 变成显式格式，"$\theta\ge1/2$ 无条件稳定"的结论整体反向。

**易错点 3：$\mu$ 的定义。** 本课 $\mu=\Delta t/\Delta x^2$，条件写 $a\mu\le1/2$。若你把 $\mu$ 定义成 $a\Delta t/\Delta x^2$，条件应写成 $\mu\le1/2$，不能再多乘一个 $a$。两种写法混用，整道稳定性题连带失分。

**易错点 4：只写 $O$ 不写系数。** "$\tau=O(\Delta t)+O(\Delta x^2)$ 所以是 $(2,1)$"这句话在 $\theta=1/2$ 时是错的：$O(\Delta t)$ 的系数恰为零，实际是 $O(\Delta t^2)$。必须写出第一个非零系数才能定阶。

**易错点 5：把 $\theta=1/2$ 的空间项也当成二阶"升级"。** CN 只把时间从一阶升到二阶，空间仍是二阶（主项 $-\frac{\Delta x^2}{12a}u_{tt}$ 没变）。不要写成"CN 是 $(4,4)$"或"CN 空间四阶"。

**易错点 6：Douglas 情形下漏掉 $\Delta t\Delta x^2$ 项或 $1/a^2$。** Douglas 时 $\Delta t\Delta x^2\asymp\Delta x^4$，必须显式写出系数；$B,C$ 的 $\Delta x^4$ 项系数是 $\frac{1}{360a^2}$ 而不是 $\frac{a}{360}$。漏一个因子，四阶系数就错。

**易错点 7：把"整体四阶"当成"时间四阶、空间四阶"。** Douglas 的四阶是在 $\Delta t=\Delta x^2/[6a(1-2\theta)]$ 已被表出的前提下得到的；若在固定 $\mu$ 之外另取时间步长，结论立刻失效。

**易错点 8：特殊根处宣布"六阶"。** $P(\theta^*)=0$ 只说明当前 $\Delta x^4$ 系数为零，真实主项需要继续展开验证。课堂没有完成这一步，不能替课堂下结论。

**易错点 9：把"$L^2$ 无条件"当成"最大模无条件"。** CN 的 $L^2$ 无条件，但最大模仍要 $a\mu\le1$；Douglas 的"无条件"只指 $L^2$，最大模要 $1/6\le a\mu\le5/6$。

**易错点 10：最大模证明中系数为负仍取绝对值。** 若右端某系数为负，$|\text{负系数}\cdot U|\le\text{负系数}\cdot\|U\|_\infty$ 方向是反的，整个放缩链断裂。Douglas 的下界 $a\mu\ge1/6$ 正是为此。

**易错点 11：Richardson 的"二阶精度所以能用"。** 它是 $(2,2)$ 阶，却无条件不稳定。精度与稳定性是两道独立的门槛，判断格式好坏必须同时给两条结论。

**易错点 12：修正方程符号写反。** 由 $\tau$ 反推修正方程时，$u_t=au_{xx}-\tau+\cdots$，符号容易写反；用 $\theta=0,a\mu=1/6$ 的自检（主项应为零）可快速发现。

**反例（精度高但不能用）**：Richardson 格式，$\tau=O(\Delta t^2+\Delta x^2)$，但放大因子一根恒小于 $-1$，任何网格都发散。这说明"相容 + 高阶"不能推出"收敛"，稳定性必须单独验证。

**反例（阶数被误判）**：取 $\theta=1/2$，若只看 $O(\Delta t)$ 就宣布"时间一阶"，会把 CN 误判为 $(2,1)$；实际主项是 $-\frac{\Delta t^2}{12}u_{ttt}$，为 $(2,2)$。这正说明"系数为零必须续展"。

## 6. 考点清单

【课堂强调】（老师明示"要考/重点"）：

1. **θ 格式的构造与三种特例**：能写出加权式，说明 $\theta=0,1,1/2$ 分别对应显式、全隐、CN。题型：填空/简答。
2. **一般 θ 的 $(2,1)$ 阶**：能独立完成 Taylor 展开，指出 $\Delta t$ 主项不能消。题型：证明/计算。
3. **CN 的 $(2,2)$ 阶**：能写出主项 $-\frac{\Delta x^2}{12}u_{xxxx}-\frac{\Delta t^2}{12}u_{ttt}$（等价形式）。题型：证明。
4. **时空消元与 Douglas**：会推 $1-2\theta=1/(6a\mu)$，说明整体四阶。题型：大题。
5. **放大因子的推导**：从模态代入到 $\lambda(\omega)$ 的全过程不能跳步。题型：证明。
6. **$L^2$ 稳定性条件**：会解两个不等式，给出 $\theta\ge1/2$ 与 $\theta<1/2$ 两分支。题型：计算/证明。
7. **最大模稳定性**：会写系数非负式、取绝对值、放缩到最大模。题型：证明。
8. **Douglas 的 $[1/6,5/6]$**：能区分上界（系数）与下界（$\theta\ge0$）。题型：证明/辨析。
9. **Richardson 的无条件不稳定**：会写二次方程 $\lambda^2+8rs^2\lambda-1=0$ 并说明一根超 1。题型：证明。
10. **修正方程与耗散**：会由 Taylor 项反推 $u_{xxxx}$ 系数，判断耗散方向。题型：计算/判断。

【复习推断】（根据课堂反复强调与作业布置推断，非老师原话）：

- 三档精度（一般 θ / CN / Douglas）的"连续展开"是本章最可能的大题，建议按 §2.1 → §2.2 → §2.4 的顺序背推导骨架，而不是背结论。
- 稳定性部分最可能考"两种模的对比"与"Douglas 为什么 $L^2$ 无下界"这两个辨析题。
- Richardson 很可能以上机题或判断题出现：给一个 $(2,2)$ 阶格式问"能不能用"，答案必须同时写精度与稳定性。

**按题型复习的建议**：【复习推断】若时间只够过一遍，优先级是"一般 θ 主项 → CN 主项 → Douglas 条件与主项"（占分最多，且是同一套 Taylor 骨架的三次复用），其次是"放大因子推导 → $L^2$ 两分支"（步骤固定，容易拿满），最后是"最大模系数非负证明"与"Douglas 区间"（细节多、易失分）。修正方程与 Richardson 属于性价比高的"记忆型考点"，背结论即可，不必重推每个系数。

### 6.1 一表串联四种参数选择

下表把本章所有精度结论压缩成一张"选择 → 主项 → 阶数"的对照，考前默写这张表即可自查。

| 选择 | 主项（导数均在 $(x_j,t_n)$） | 局部精度 | 备注 |
|---|---|---|---|
| 一般 $\theta\ne1/2$ | $\bigl[(\frac12-\theta)\Delta t-\frac{\Delta x^2}{12a}\bigr]u_{tt}$ | $(2,1)$ | 通常情形；$\theta=1/2$ 或系数为零时需续展 |
| $\theta=0$ | $\bigl(\frac{\Delta t}{2}-\frac{\Delta x^2}{12a}\bigr)u_{tt}$ | $(2,1)$ | 显式；稳定条件 $a\mu\le1/2$ |
| $\theta=1/2$ | $-\frac{\Delta x^2}{12a}u_{tt}-\frac{\Delta t^2}{12}u_{ttt}$ | $(2,2)$ | CN；$L^2$ 无条件稳定 |
| $\theta=1$ | $-\bigl(\frac{\Delta t}{2}+\frac{\Delta x^2}{12a}\bigr)u_{tt}$ | $(2,1)$ | 全隐；两种模都无条件稳定 |
| $\theta=\theta_D$ | $\frac{P(\theta_D)}{540a^2(1-2\theta_D)^2}\Delta x^4u_{ttt}$ | 整体四阶* | *要求 $0\le\theta_D<1/2$、$P(\theta_D)\ne0$、固定 $\mu$ |

**四步通法再压缩成一句话**：归一化（除以 $\Delta t$）→ 同点展开（全部在 $(x_j,t_n)$）→ PDE 消元（把 $u_{tt}$、$u_{ttt}$ 换成空间导数）→ 主项核验（写出第一个非零系数，为零就续展）。

**四个高频失误**（第 12 次课 §4.1 总结）：① 紧凑格式忘记除以 $\Delta t$；② 把 $(2,1)$ 写成时间二阶；③ 只看到大 $O$ 就宣布阶数；④ Douglas 情形下漏掉 $\Delta t\Delta x^2$ 项或把 $1/a^2$ 写成 $a$。

## 7. 三分钟自测

**1.** 写出 θ 格式，并说明 $\theta=0,\ 1,\ 1/2$ 各对应什么格式。

> 答案要点：$\delta^+_tU^n_j=a[\theta D^2_xU^{n+1}_j+(1-\theta)D^2_xU^n_j]$；$\theta=0$ 前向 Euler（显式），$\theta=1$ 后向 Euler（全隐），$\theta=1/2$ Crank–Nicolson（对称平均）。

**2.** 为什么一般 θ 只有 $(2,1)$ 阶？$\theta=1/2$ 时主项是什么、为什么升到二阶？

> 答案要点：展开后 $u_{tt}$ 的系数是 $(\frac12-\theta)\Delta t$；只要 $\theta\ne1/2$ 就非零，时间误差为一阶，空间中心差始终二阶，故 $(2,1)$。$\theta=1/2$ 时该项消失，$\tau=-\frac{\Delta x^2}{12a}u_{tt}-\frac{\Delta t^2}{12}u_{ttt}+O(\cdots)$，时间最低阶变成 $\Delta t^2$，故时空均二阶。

**3.** 求使 $u_{tt}$ 项为零的 $\theta$，并说明 Douglas 的阶。

> 答案要点：令 $(\frac12-\theta)\Delta t=\frac{\Delta x^2}{12a}$，得 $1-2\theta=1/(6a\mu)$，$\theta_D=\frac12-\frac{1}{12a\mu}$。此时 $\Delta t$ 被 $\Delta x^2$ 表出，$\Delta x^4$ 主项为 $\frac{9\theta^2-9\theta+1}{540a^2(1-2\theta)^2}\Delta x^4u_{ttt}$，称整体四阶（需 $P(\theta_D)\ne0$）。

**4.** 写出 θ 格式的放大因子，并指出分母为什么恒正。

> 答案要点：$\lambda(\omega)=\dfrac{1-4(1-\theta)a\mu s^2}{1+4\theta a\mu s^2}$，$s^2=\sin^2(\omega\Delta x/2)$。分母 $\ge1$，因为 $\theta\in[0,1]$、$a\mu>0$、$s^2\ge0$。

**5.** 证明 $\theta\ge1/2$ 时 $L^2$ 无条件稳定，并写出 $\theta<1/2$ 的条件。

> 答案要点：由 $\lambda\ge-1$ 得 $(1-2\theta)a\mu s^2\le1/2$。$\theta\ge1/2$ 时左边非正，自动成立；$\theta<1/2$ 时取 $s^2=1$，得 $a\mu\le1/[2(1-2\theta)]$。

**6.** 最大模稳定性的条件是什么？为什么 $\theta=1$ 无条件？

> 答案要点：右端系数非负要求 $(1-\theta)a\mu\le1/2$。$\theta=1$ 时该系数为 0，条件变成 $0\le1/2$，故无条件。

**7.** Douglas 的最大模区间为什么是 $[1/6,5/6]$？$L^2$ 为什么没有下界？

> 答案要点：上界由 $(1-\theta_D)a\mu=\frac12a\mu+\frac1{12}\le\frac12$ 得 $a\mu\le5/6$；下界由 $\theta_D\ge0$ 得 $a\mu\ge1/6$。$L^2$ 只要求分母 $1+4\theta a\mu s^2>0$，不要求 $\theta\ge0$，所以无下界。

**8.** Richardson 格式精度几阶、稳定吗？显式格式（$\theta=0$）的修正方程何时升到四阶？

> 答案要点：Richardson 为 $(2,2)$ 阶；模态代入得 $\lambda^2+8a\mu s^2\lambda-1=0$，两根之积为 $-1$，负根 $<-1$，故无条件不稳定。显式格式修正方程为 $u_t=au_{xx}+a\Delta x^2(\frac1{12}-\frac12a\mu)u_{xxxx}+\cdots$，当 $a\mu=1/6$ 时 $u_{xxxx}$ 系数为零，主项升到 $O(\Delta x^4)$，修正方程为 $u_t=au_{xx}-\frac{a\Delta x^4}{540}u_{xxxxxx}+\cdots$。

<!-- 关键词：θ 加权格式 theta scheme Crank–Nicolson CN 格式 Douglas 格式 紧致格式 compact scheme Hermite 格式 截断误差 truncation error Taylor 展开 整体四阶 网格比 mesh ratio von Neumann 分析 放大因子 amplification factor Fourier 模态 L2 稳定性 最大模稳定性 系数非负法 修正方程 modified equation 数值耗散 numerical dissipation 数值色散 Richardson 三层格式 无条件不稳定 特殊根 -->
