# 第 9 章 von Neumann（Fourier）稳定性分析

> 适用课程：微分方程数值解 ｜ 对应：微分方程数值解_第11次课（课本 2.3 节） ｜ 关键词：von Neumann 分析、傅里叶方法、放大因子、增长因子、增长矩阵、L2 模稳定性、分片常值延拓、Parseval 恒等式、模态解、CFL 条件、显格式、隐格式

## 0. 本章地图

### 0.1 本章解决什么问题

在引入 von Neumann 分析的操作流程时，已经给出了一套做法：假设数值解是一个单频简谐波，代入差分格式，算出相邻两层振幅之比，得到放大因子，再看它是否受控。但当时留下一个没有回答的问题：**凭什么可以假设解是单个的波？** 一般初值并不是简谐波，而是各种波的叠加，这样假设难道不是把问题做窄了吗？

本章的全部工作就是回答这个「为什么」，并把这套操作上升为一条完整的判据链。回答的工具是**傅里叶积分理论（Fourier integral theory）**（对纯初值问题）与**傅里叶级数理论（Fourier series）**（对周期问题）。逻辑分两条主线：

1. **理论主线**：离散网格函数 → 分片常值延拓成平方可积函数 → 傅里叶变换到频域 → 在频域上「逐频率」看振幅被放大多少。这条线回答「为什么单波假设合法」。
2. **计算主线**：直接把模态解 $u_j^n=\hat u^n e^{-i\omega j\Delta x}$ 代入格式，约掉公因子，一步得到增长因子 $\lambda(\omega)$。这条线回答「实际怎么算」。

两条路的结论完全一样。理论主线是真实的理论背景，计算主线只是形式化的简化推导；考试计算用简化版，被问「为什么」时搬出理论主线。

### 0.2 知识链

双层线性常系数格式的统一写法 → 网格函数与离散 $\ell^2_{\Delta x}$ 模 → 分片常值延拓（保模） → 傅里叶变换对与平移性质 → Parseval 恒等式 → 恒等式链「离散模 = 连续模 = 频域模」 → 增长因子 $\lambda(\omega)$ → $\hat u^n=[\lambda]^n\hat u^0$ → 第一定理（$|\lambda|^n\le K$ 充要） → von Neumann 条件（$|\lambda|\le 1+C\Delta t$） → 严格条件（$C=0$，即 $|\lambda|\le1$） → 显式 FTCS 例题（$\mu\le 1/2$） → 隐式格式与增长矩阵（补充拓展）。

### 0.3 符号约定

- 空间均匀剖分，步长 $\Delta x$，节点 $x_j=j\Delta x$（$j\in\mathbb Z$）；时间步长 $\Delta t$，$t_n=n\Delta t$。
- $u_j^n$ 表示 $u(x_j,t_n)$ 的数值近似；$u^n=\{u_j^n\}_{j\in\mathbb Z}$ 表示第 $n$ 层的整个网格向量。
- 离散 $\ell^2_{\Delta x}$ 模：$\displaystyle\|u^n\|_{\ell^2_{\Delta x}}=\Big(\Delta x\sum_{j=-\infty}^{+\infty}|u_j^n|^2\Big)^{1/2}$，不致混淆时简写为 $\|u^n\|_2$。
- $\tilde u^n(x)$：$u^n$ 的分片常值延拓；$\hat u^n(\omega)$：$\tilde u^n$ 的傅里叶变换；$\omega$ 为波数（频率）。
- $\theta:=\omega\Delta x$ 为无量纲相位；由于 $\lambda$ 关于 $\omega$ 以 $2\pi/\Delta x$ 为周期，只需考察 $\theta\in[-\pi,\pi]$。
- $a_s,b_s$：双层格式新层、旧层的系数；$l_0,r_0,l_1,r_1$ 为左右跨度指标（两套独立）。
- $\lambda(\omega)$：增长因子（放大因子）；$K$：与 $\Delta t,\omega$ 无关的界常数；$C$：von Neumann 常数；$T$：终止时刻。
- 热方程模型：$u_t=au_{xx}$（$a>0$），网格比 $\mu=\dfrac{a\Delta t}{\Delta x^2}$；对流方程模型：$u_t+au_x=0$，库朗数 $\nu=\dfrac{a\Delta t}{\Delta x}$。

### 0.4 覆盖说明与标记约定

本章覆盖第 11 次课（课本 2.3 节）的全部 11 个小节：本讲导读与适用对象、双层线性常系数格式的统一写法、网格函数与分片常值延拓、傅里叶变换与 Parseval 恒等式、增长因子的严格推导、模态解代入法、显格式例题与 CFL 条件、$L^2$ 模稳定性的充要条件、von Neumann 条件、严格 von Neumann 条件（$C=0$）、答题模板与易错点。讲义事实上只把**显式 FTCS** 一个格式推到底；为了回应「显式/隐式格式的稳定性条件、增长矩阵」这一学习要求，本章另以【补充】形式给出隐式 BTCS、Crank–Nicolson 与增长矩阵的标准处理，全部标注清楚，不计入课堂原话。

标记约定：讲义中老师明确反复强调的，写成【课堂强调】；整理者根据题型与作业做出的判断，写成【复习推断】；讲义之外为便于理解而补充的内容，写成【补充】。

## 1. 核心概念

### 1.1 双层线性常系数格式（two-level linear constant-coefficient scheme）

**人话解释。** 所谓「双层」，就是递推式里只出现「新的一层 $n+1$」和「旧的一层 $n$」，不碰更早的 $n-1$ 层；「线性常系数」就是系数都是常数，不带 $u$、$j$、$n$ 的乘积或非线性项。绝大多数热传导、扩散类格式都能塞进这个模子。

**严格定义。** 若差分格式可写成

$$
\sum_{s=-l_0}^{r_0} a_s\,u_{j+s}^{n+1}=\sum_{s=-l_1}^{r_1} b_s\,u_{j+s}^{n},
$$

其中 $a_s,b_s$ 为常数（可含 $\Delta t,\Delta x$），$a_0$ 与 $b_0$ 不同时全为零，则称之为**双层线性常系数格式**。左端涉及 $j-l_0,\dots,j+r_0$ 共 $l_0+r_0+1$ 个新层点，右端涉及 $j-l_1,\dots,j+r_1$ 共 $l_1+r_1+1$ 个旧层点。

**为什么左右指标必须分开写。** 新层与旧层涉及的邻点范围可以不同：显格式的左端往往只有 $a_0\ne0$（$l_0=r_0=0$），而隐格式的左端常常更宽（例如 BTCS 的 $a_{\pm1}\ne0$）。很多同学图省事写成同一套 $l,r$，后面读系数时就会漏项，增长因子直接算错。

**最小例子（读系数）。** 对 $u_t=au_{xx}$ 的显式 FTCS 格式，两边乘 $\Delta t$ 并移项得

$$
u_j^{n+1}=\mu u_{j-1}^n+(1-2\mu)u_j^n+\mu u_{j+1}^n,\qquad \mu=\frac{a\Delta t}{\Delta x^2}.
$$

对照通式：左端 $l_0=r_0=0$，$a_0=1$；右端 $l_1=r_1=1$，$b_{-1}=\mu$，$b_0=1-2\mu$，$b_1=\mu$。这个「读系数」的动作，后面推增长因子时要反复用。

**常见误解。** 其一，把「双层」理解成「二阶精度」——两者毫无关系。其二，把非齐次项（源项）也塞进 $a_s,b_s$——源项不参与稳定性分析，先去掉。其三，认为隐式格式不能写成这种形式——恰恰相反，隐式格式只是左端的 $a_{\pm1}\neq0$ 而已。

### 1.2 网格函数与离散 $L^2$ 模

**人话解释。** 同一时间层上的所有离散值排成一个「无限长的向量」，就是网格函数。衡量它「有多大」，不能简单把各点平方相加，而要乘上每点所代表的长度 $\Delta x$，这样才和连续函数的积分对应。

**严格定义。** 同一时间层的全部离散值构成**网格函数（grid function）**

$$
u^n=\{u_j^n\}_{j=-\infty}^{+\infty},
$$

其**离散 $\ell^2_{\Delta x}$ 模**定义为

$$
\|u^n\|_{\ell^2_{\Delta x}}:=\Big(\Delta x\sum_{j=-\infty}^{+\infty}|u_j^n|^2\Big)^{1/2}.
$$

**为什么必须乘 $\Delta x$。** 乘 $\Delta x$ 是让它成为积分的离散对应物：$\sum_j(\cdot)\Delta x\to\int_{\mathbb R}(\cdot)\,\mathrm dx$。若不乘 $\Delta x$，当 $\Delta x\to0$ 时这个量会发散，无法与连续模比较，后面的 Parseval 等式也接不上。

**最小例子。** 设区间长度为 $L$，被分成 $N$ 个长度为 $\Delta x=L/N$ 的小区间，每个节点取值都为 $1$。则 $\|u\|_{\ell^2_{\Delta x}}^2=\Delta x\cdot N=L$，即模为 $\sqrt L$，正好等于常数函数 $1$ 在 $[0,L]$ 上的 $L^2$ 模。这说明乘 $\Delta x$ 后离散模与连续模量级一致。

**常见误解。** 漏乘 $\Delta x$ 是最常见的错误，后果是：$\Delta x$ 减半时模会虚假地增大 $\sqrt2$ 倍，稳定性判据全部失真。另一个误解是把 $|u_j^n|^2$ 直接写成 $(u_j^n)^2$ 而丢掉模——数值解可以是复数（在对流问题中尤其如此），复数的平方与模的平方不是一回事。

### 1.3 分片常值延拓（piecewise-constant extension）

**人话解释。** 离散点是一串孤立的数，没法直接做傅里叶变换。办法是：以每个节点为中心，向左右各延伸半个步长，把该点的值「抹平」成一小段常数，于是整串离散值变成了一条阶梯状的函数。这一步是整章的技术枢纽。

**构造。** 在相邻两整节点之间插入**半步点**

$$
x_{j+\frac12}:=x_j+\frac{\Delta x}{2}=\Big(j+\frac12\Big)\Delta x,
$$

于是 $x_j$ 恰落在小区间 $I_j:=[x_{j-\frac12},x_{j+\frac12})$ 的正中，且 $|I_j|=\Delta x$。定义**分片常值延拓（阶梯函数）**

$$
\tilde u^n(x):=u_j^n,\qquad x\in I_j=\Big[x_{j-\frac12},x_{j+\frac12}\Big).
$$

即在每个以 $x_j$ 为中心、长为 $\Delta x$ 的小区间上，函数值恒等于该点的离散值。在半步点处左右极限不等、函数值无定义，但这些点只有零测度，不影响积分。

**核心等式：延拓不改变模。** 按 $L^2(\mathbb R)$ 模的定义，并利用 $\tilde u^n$ 在每个 $I_j$ 上是常数：

$$
\|\tilde u^n\|_{L^2(\mathrm dx)}^2
=\int_{-\infty}^{+\infty}|\tilde u^n(x)|^2\,\mathrm dx
=\sum_{j=-\infty}^{+\infty}\int_{I_j}|\tilde u^n(x)|^2\,\mathrm dx
=\sum_{j=-\infty}^{+\infty}|u_j^n|^2\int_{I_j}\mathrm dx
=\sum_{j=-\infty}^{+\infty}|u_j^n|^2\Delta x
=\|u^n\|_{\ell^2_{\Delta x}}^2.
$$

两边开方即得 $\|\tilde u^n\|_{L^2(\mathrm dx)}=\|u^n\|_{\ell^2_{\Delta x}}$。关键一步是「区间长度恰好为 $\Delta x$」，这正是插入半步点的目的。

**一句话记住。** 分片常值延拓是「保模」的：离散 $\ell^2_{\Delta x}$ 模 $=$ 延拓后函数的 $L^2(\mathbb R)$ 模，二者完全相等，既不大也不小。于是「离散网格函数的 $L^2$ 模有界」等价于「$\tilde u^n\in L^2(\mathbb R)$」，从而可以合法地做傅里叶变换。

**常见误解。** 延拓不是插值：它不构造光滑曲线，而是构造阶梯函数；在节点处取值恰好等于离散值，是因为节点是小区间中点，不是因为它「连接了相邻点」。另外，不要在半步点上纠结函数值，那些点测度为零。

### 1.4 傅里叶变换对与波数

**人话解释。** 傅里叶变换把「关于位置 $x$ 的函数」翻译成「关于波数 $\omega$ 的函数」，就像把一段音乐分解成不同音高的成分。每个 $\omega$ 对应一个纯简谐波，变换后的值 $\hat u^n(\omega)$ 就是该波的复振幅。

**定义。** 因为 $\tilde u^n\in L^2(\mathbb R)$，由傅里叶积分理论存在唯一的频域函数 $\hat u^n(\omega)$，二者由一对变换相联系：

$$
\hat u^n(\omega)=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\tilde u^n(x)\,e^{+i\omega x}\,\mathrm dx,
\qquad
\tilde u^n(x)=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\hat u^n(\omega)\,e^{-i\omega x}\,\mathrm d\omega .
$$

其中 $\omega\in\mathbb R$ 称为**波数（wave number）**。

**约定说明（很重要）。** 本课板书与投影统一采用以 $e^{+i\omega x}$ 为核的正变换，因此逆变换核为 $e^{-i\omega x}$；相应地，时域平移 $+h$ 在频域表现为乘以 $e^{-i\omega h}$。这正是投影上出现的 $\sum_s a_s e^{-i\omega s\Delta x}\hat u^{n+1}=\sum_s b_s e^{-i\omega s\Delta x}\hat u^n$ 的来历。若改用另一种约定（核为 $e^{-i\omega x}$），全部指数变号、增长因子取复共轭，$|\lambda|$ 不变，稳定性结论完全一致。答题时只要前后统一即可，但同一份卷子里不能混用。

**物理意义：为什么「单波假设」合理。** 把逆变换读一遍：

$$
\tilde u^n(x)=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\underbrace{\hat u^n(\omega)}_{\text{该波数的振幅}}\underbrace{e^{-i\omega x}}_{\text{该波数的单波}}\,\mathrm d\omega .
$$

任意平方可积函数都可以写成无穷多个简谐波的叠加；对每个固定的 $\omega$，被积函数就是一个波数为 $\omega$ 的纯简谐波，其振幅正是 $\hat u^n(\omega)$，积分则是对所有波数求和（叠加）。所以「解是单个简谐波」并不是限制，而是「逐频率分解」中的一片。

**为什么可以逐频率单独检查。** 因为格式线性且常系数，不同频率之间不耦合：把一个单波代入格式，出来的仍是同一波数的单波，只是振幅被乘了一个只依赖 $\omega$ 的数。于是「每一个频率的振幅都不被放大」就等价于「整个叠加不被放大」。这就是 von Neumann 分析高效的根本原因。

**波数、波长与网格能分辨的频率。【补充】** 波数 $\omega$ 与波长 $\ell$ 的关系是 $\ell=2\pi/|\omega|$。网格只能分辨波长不短于 $2\Delta x$ 的波，对应 $|\omega|\le\pi/\Delta x$，即 $|\theta|=|\omega|\Delta x\le\pi$。这就是为什么只需考察 $\theta\in[-\pi,\pi]$：超出这个范围的 $\omega$ 与某个 $|\theta|\le\pi$ 的模态在网格上完全等价（频谱混叠，aliasing）。$\theta=\pi$ 对应波长 $2\Delta x$ 的锯齿波，是网格能表示的最高频，也是 von Neumann 判据中最容易失稳的模态。

**常见误解。** 把 $\omega$ 当成「角频率」而把 $e^{-i\omega x}$ 写成 $e^{-i\omega t}$——本章的自变量是空间 $x$，$\omega$ 是空间波数。另一个误解是以为不同频率会相互作用；线性常系数格式下它们严格解耦，非线性格式下才不成立。还有一种误解是认为 $\omega$ 可以取任意大且彼此独立；离散网格上超过 Nyquist 波数的模态会发生混叠，实际只需检查 $|\theta|\le\pi$。

### 1.5 Parseval 恒等式与恒等式链

**人话解释。** 傅里叶变换只是把函数换了一种「坐标」来表示，函数的总能量（模的平方）不应该改变。Parseval 恒等式说的就是这件事。

**Parseval 恒等式。** 对 $\tilde u^n\in L^2(\mathbb R)$，

$$
\|\tilde u^n\|_{L^2(\mathrm dx)}^2=\int_{-\infty}^{+\infty}|\tilde u^n(x)|^2\,\mathrm dx
=\int_{-\infty}^{+\infty}|\hat u^n(\omega)|^2\,\mathrm d\omega
=\|\hat u^n\|_{L^2(\mathrm d\omega)}^2 .
$$

两边积分变量不同（左边关于 $x$，右边关于 $\omega$），但数值完全相同。这条恒等式在傅里叶分析里也叫 Plancherel 定理。【补充】它可由傅里叶逆变换代入并交换积分次序得到，本质是「傅里叶变换是 $L^2$ 上的等距同构」。

**恒等式链：离散模 → 连续模 → 频域模。** 把保模等式与 Parseval 连起来：

$$
\|u^n\|_{\ell^2_{\Delta x}}
=\|\tilde u^n\|_{L^2(\mathrm dx)}
=\|\hat u^n\|_{L^2(\mathrm d\omega)} .
$$

这条链是整章的逻辑主干：从离散点值出发，先「长直延拓」成关于 $x$ 的函数，再做傅里叶变换变成关于 $\omega$ 的函数；于是可以通过分析频域上 $\hat u^n$ 的 $L^2$ 模，去控制离散函数的 $L^2$ 模。

**为什么非要绕这一圈。** 离散模随时间的演化很难直接算（要处理整个向量、整个矩阵）；而频域上每一个 $\omega$ 是独立的标量问题，只需比较一个复数 $\lambda(\omega)$ 的模。绕这一圈的代价是引入傅里叶变换，收益是把「矩阵/向量」问题降维成「标量」问题。

**周期情形的平行结论。** 对周期问题，把上面的「傅里叶积分」换成「傅里叶级数」即可，其余逻辑一字不改：延拓、展开成级数、逐模式比较振幅。此时单波 $e^{-i\omega j\Delta x}$ 本身就是合法的本征函数，技术细节比纯初值问题更干净。

### 1.6 模态解（normal mode）与增长因子（amplification factor）

**人话解释。** 既然解是各种单波的叠加，那我只盯住其中一个波数 $\omega$，看它跑一个时间步以后振幅变成原来的几倍。这个倍数就是增长因子。

**模态解（单波）的设法。** 令

$$
u_j^n=\hat u^n\,e^{-i\omega j\Delta x},\qquad \omega\in\mathbb R,
$$

其中 $\hat u^n$ 是该波数在第 $n$ 层的复振幅。这里必须写 $e^{-i\omega j\Delta x}$ 而不是 $e^{-i\omega j}$：因为物理坐标是 $x_j=j\Delta x$，$\omega$ 是空间波数，量纲必须与 $x$ 匹配。这个表达式【课堂强调】老师说「你需要背的，但是其中波数是任意的」。

**增长因子的定义。** 把模态解代入双层格式，两边都含公共因子 $e^{-i\omega j\Delta x}$，约掉后得 $\hat u^{n+1}=\lambda(\omega)\hat u^n$，于是

$$
\lambda(\omega):=\frac{\hat u^{n+1}(\omega)}{\hat u^n(\omega)}
=\frac{\displaystyle\sum_{s=-l_1}^{r_1} b_s\,e^{-i\omega s\Delta x}}
{\displaystyle\sum_{s=-l_0}^{r_0} a_s\,e^{-i\omega s\Delta x}},
\qquad \forall\omega\in\mathbb R .
$$

**$\lambda$ 的三个要点（答题时要写全）。**

1. $\lambda$ 只依赖 $\omega$（以及 $\Delta x,\Delta t$），不依赖 $j$ 和 $n$——这是常系数格式的好处；
2. $\lambda$ 是复数，含义是「同一波数的单波走一个时间步，振幅放大多少倍」；
3. 定义式对任意 $\omega\in\mathbb R$ 成立，因为分解式中所有波数都要被检查。

**递推解释。** 由定义立刻有 $\hat u^{n+1}=\lambda\hat u^n$，逐层展开得

$$
\hat u^n(\omega)=[\lambda(\omega)]^n\,\hat u^0(\omega).
$$

即：第 $n$ 层频谱 $=$ 初始频谱乘增长因子的 $n$ 次方。整个稳定性问题至此压缩为「$\lambda(\omega)$ 的模是否受控」。

**与符号多项式的关系。【补充】** 记 $a(z)=\sum_s a_s z^s$、$b(z)=\sum_s b_s z^s$，则 $\lambda(\omega)=b(e^{-i\omega\Delta x})/a(e^{-i\omega\Delta x})$，即两个差分算子的**符号（symbol）**之比。这一观点在双曲型方程的 Fourier 分析里很常用。

**最小例子。** 对 1.1 的 FTCS 格式，$a(z)=1$，$b(z)=\mu z^{-1}+(1-2\mu)+\mu z$，故

$$
\lambda(\omega)=\mu e^{i\omega\Delta x}+(1-2\mu)+\mu e^{-i\omega\Delta x}.
$$

记 $\theta=\omega\Delta x$，用 $e^{i\theta}+e^{-i\theta}=2\cos\theta$ 即得 $\lambda=1-2\mu+2\mu\cos\theta$。这说明「读系数—代指数—合并」三步就能算出增长因子。

**常见误解。** 把分子分母写反（分子应为旧层系数 $b$，分母为新层系数 $a$）；把 $e^{-i\omega s\Delta x}$ 写成 $e^{-i\omega s}$（漏掉 $\Delta x$）；以及忘记 $\lambda$ 是复数，直接拿实部判稳定性。

### 1.7 增长矩阵（growth matrix）【补充】

**人话解释。** 当未知量不是一个标量而是一个向量（例如方程组、多层格式化成一阶系统），每个频率上的振幅不再是一个复数，而是一个向量；放大关系就由一个矩阵描述，这个矩阵叫增长矩阵。

**定义。** 设 $U_j^n\in\mathbb R^m$ 满足向量型的双层线性常系数格式。设模态解 $U_j^n=\hat U^n e^{-i\omega j\Delta x}$，代入后约去公因子得

$$
\hat U^{n+1}=G(\omega)\,\hat U^n,
$$

称 $m\times m$ 矩阵 $G(\omega)$ 为**增长矩阵（growth matrix）**。逐层展开有 $\hat U^n=[G(\omega)]^n\hat U^0$。

**稳定性判据。** 格式稳定当且仅当存在与 $\omega,\Delta t$ 无关的常数 $K$，使得

$$
\|[G(\omega)]^n\|\le K,\qquad \forall\omega,\ \forall n\ \text{满足}\ n\Delta t\le T .
$$

若 $G(\omega)$ 可对角化，特征值为 $\lambda_1(\omega),\dots,\lambda_m(\omega)$，则条件等价于每个特征值满足标量的 von Neumann 条件 $|\lambda_k(\omega)|\le 1+C\Delta t$。若 $G$ 非正规（不可对角化或特征向量接近线性相关），谱半径条件只是必要条件，不足以保证一致有界，需要直接估计 $\|G^n\|$。

**最小例子。** 对 $u_t=Au_{xx}$（$A$ 为对称正定矩阵），FTCS 的增长矩阵为

$$
G(\omega)=I-4\mu\sin^2\frac{\theta}{2}\,A,
\qquad \mu:=\frac{\Delta t}{\Delta x^2},
$$

这里把扩散系数并入了 $A$ 的特征值，故 $\mu$ 不含 $a$（与标量情形 $\mu=a\Delta t/\Delta x^2$ 的区别仅在于此）。

若 $A$ 的特征值为 $a_1,\dots,a_m$，则 $G$ 的特征值为 $\lambda_k=1-4\mu a_k\sin^2(\theta/2)$。稳定性要求对每个 $k$ 都有 $\mu a_k\le 1/2$，即最坏情形由最大特征值决定：$\mu\,a_{\max}\le 1/2$。

**常见误解。** 认为「所有特征值的模都 $\le1$ 就一定稳定」。对正规矩阵这是对的；对非正规矩阵则不然（见 5.2 的反例）。这是从标量推广到方程组时最容易踩的坑。

### 1.8 本章所说的「稳定性」是哪一个

**人话解释。** 稳定性就是「初值或中途的小扰动，会不会被格式越放越大」。衡量误差大小可以用最大模，也可以用 $L^2$ 模；本章只谈后者。

**严格定义（$L^2$ 模稳定性）。** 称格式在离散 $L^2$ 模意义下**稳定（stable）**，若存在常数 $K>0$，它与 $\Delta t,\Delta x$ 无关（可依赖终止时刻 $T$），使得对所有满足 $n\Delta t\le T$ 的 $n$ 和所有初值 $u^0$，都有

$$
\|u^n\|_{\ell^2_{\Delta x}}\le K\,\|u^0\|_{\ell^2_{\Delta x}} .
$$

**为什么本节只谈 $L^2$ 模。** 老师说得直接：最大模也行、$L^2$ 模也行，但 2.3 节仅限于 $L^2$ 模。原因很实在：傅里叶方法天然给出的是「能量型」平方和估计，而不是逐点估计——Parseval 恒等式只对平方可积函数成立，最大模没有对应的频域等式。

**「稳定性」不是「解稳定」。** 这里衡量的是**格式**对扰动的传播是否受控，与原微分方程本身的稳定性（例如热方程是耗散的）是两件事。一个稳定的格式可以算一个不稳定的方程（此时它照样把误差放大，只是放大率有界）；一个不稳定的格式也可能碰巧在短时间给出像样的结果。

**与收敛性的关系。【补充】** 在线性常系数、适定初值问题的框架下，Lax 等价定理给出「相容 $+$ 稳定 $\Longleftrightarrow$ 收敛」。本章只解决「稳定」这一半，相容性由截断误差分析另证。

**三个「任意」缺一不可。** 定义里的 $K$ 必须对任意层数 $n$（只要求 $n\Delta t\le T$）、任意波数 $\omega$、且与 $\Delta t$ 无关。若 $K$ 随 $\Delta t\to0$ 而爆炸，「稳定」就失去了意义——因为加密网格时误差上界反而失控。

### 1.9 适用对象：为什么只能是纯初值问题与周期问题

**硬边界。** von Neumann 分析只适用于两类问题：

1. **纯初值问题（pure initial-value problem）**：计算区域 $-\infty<x<+\infty$，没有边界，因而没有边界条件；
2. **周期边值问题（periodic boundary-value problem）**：虽有边界，但边界条件以周期形式给出，此时把傅里叶积分换成傅里叶级数。

它**不适用于**一般的有界区域配非周期边界条件的问题——那里必须用矩阵（特征值）方法或能量方法。

**为什么边界会破坏这套分析。** 傅里叶模态 $e^{-i\omega x}$ 是整个实轴上的「平移不变」函数；常系数格式在平移下不变，所以一个模态代入后仍是同一模态。边界一旦出现（例如 Dirichlet 条件 $u(0)=u(L)=0$），平移不变性被破坏：模态在边界处被反射，不同 $\omega$ 之间开始耦合，「逐频率独立检查」的前提不再成立。周期边界是例外，因为周期延拓后平移不变性仍然成立。

**周期情形的技术优势。** 在周期问题中，$e^{-i\omega j\Delta x}$ 是格式的合法本征函数（$\omega$ 取离散值 $2\pi k/L$），单波初值本身属于离散 $L^2$ 空间，2.4 节必要性证明里「单波不在 $\ell^2$ 里」的技术麻烦自动消失。除此之外，延拓、变换、逐模式比较振幅的逻辑一字不改。

**常见误解。** 认为「只要网格足够细，有界问题也能用 von Neumann 判据」。加密网格不能消除边界反射；von Neumann 条件对有界非周期问题只是必要条件，可能给出过于乐观的结论。

## 2. 定理、公式与适用条件

### 2.1 平移性质（shift property）

**定理。** 设 $\mathcal F$ 为 1.4 节定义的正变换，则对任意 $h\in\mathbb R$，

$$
\mathcal F[\tilde u(\cdot+h)](\omega)=e^{-i\omega h}\,\mathcal F[\tilde u](\omega).
$$

即「时域平移 $h$」等价于「频域乘以 $e^{-i\omega h}$」。

**证明（分步板书）。** 由定义，

$$
\mathcal F[\tilde u(\cdot+h)](\omega)=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\tilde u(x+h)\,e^{+i\omega x}\,\mathrm dx .
$$

作换元 $y=x+h$，即 $x=y-h$、$\mathrm dx=\mathrm dy$：

$$
=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\tilde u(y)\,e^{+i\omega(y-h)}\,\mathrm dy
=e^{-i\omega h}\cdot\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty}\tilde u(y)\,e^{+i\omega y}\,\mathrm dy
=e^{-i\omega h}\hat u(\omega).
$$

**符号别写反。** 换元后指数为 $+i\omega(y-h)=+i\omega y-i\omega h$，因此提出的是 $e^{-i\omega h}$，这正是投影与板书上的 $e^{-i\omega s\Delta x}$。若写反，增长因子会差一个复共轭；虽然 $|\lambda|$ 不变、结论不变，但过程自相矛盾，阅卷会扣分。

**适用边界。** 该性质对 $L^2(\mathbb R)$ 中的函数成立（平移不改变可积性）；对周期函数改用傅里叶级数时，对应性质是「平移 $h$ 乘以 $e^{-i\omega h}$」，形式完全相同。

### 2.2 增长因子通式的严格推导（四步）

本节把双层格式「翻译」成频域上振幅之间的递推关系，共四步。

**第一步：对格式两边做分片常值延拓。** 注意 $u_{j+s}^n=\tilde u^n(x_{j+s})=\tilde u^n(x_j+s\Delta x)$，于是格式变成函数等式

$$
\sum_{s=-l_0}^{r_0} a_s\,\tilde u^{n+1}(x_j+s\Delta x)
=\sum_{s=-l_1}^{r_1} b_s\,\tilde u^n(x_j+s\Delta x).
$$

这一步为什么「免费」成立：因为 $\tilde u^n$ 在每个小区间上是常数，而 $x_j$ 恰是该区间的中点，故 $\tilde u^n(x_j)=u_j^n$——函数在中点的值就等于那个离散值。所以把离散值换成函数值，一个字都没改。

**第二步：把 $x_j$ 释放成自由的 $x$。** 由于阶梯函数在整段小区间上是常数（不只是在中点取那个值），故

$$
\sum_{s=-l_0}^{r_0} a_s\,\tilde u^{n+1}(x+s\Delta x)
=\sum_{s=-l_1}^{r_1} b_s\,\tilde u^n(x+s\Delta x),
\qquad \text{对几乎所有的 }x\in\mathbb R .
$$

「几乎处处」指除去半步点 $x_{j+1/2}$ 这些零测集（那里函数值本身没有定义）。这一步的合法性来自：对每个固定 $j$，$x$ 可在 $I_j$ 内任意变动而阶梯函数值不变；而 $j$ 又是任意的，所以并起来几乎处处成立。

**第三步：两边做傅里叶变换，并用平移性质。** 把位移性质逐项用到上式：$\tilde u^{n+1}(x+s\Delta x)$ 对应 $e^{-i\omega s\Delta x}\hat u^{n+1}(\omega)$，$\tilde u^n(x+s\Delta x)$ 对应 $e^{-i\omega s\Delta x}\hat u^n(\omega)$。因 $a_s,b_s$ 为常数可搬入求和，得

$$
\sum_{s=-l_0}^{r_0} a_s\,e^{-i\omega s\Delta x}\,\hat u^{n+1}(\omega)
=\sum_{s=-l_1}^{r_1} b_s\,e^{-i\omega s\Delta x}\,\hat u^n(\omega).
$$

**第四步：定义增长因子。** 把 $\hat u^{n+1}$ 解出来：

$$
\lambda(\omega):=\frac{\hat u^{n+1}(\omega)}{\hat u^n(\omega)}
=\frac{\displaystyle\sum_{s=-l_1}^{r_1} b_s\,e^{-i\omega s\Delta x}}
{\displaystyle\sum_{s=-l_0}^{r_0} a_s\,e^{-i\omega s\Delta x}},
\qquad \forall\omega\in\mathbb R .
$$

**分母不为零的前提。** 该推导要求 $\sum_s a_s e^{-i\omega s\Delta x}\neq0$。对隐式格式，这正是「隐式方程可解」的频域版本；若某个 $\omega$ 使分母为零，则该频率上的振幅方程退化，格式本身有问题。实际格式（如 BTCS）分母为 $1+4\mu\sin^2(\theta/2)\ge1$，不会为零。

**结论的意义。** 至此，整个稳定性问题被压缩成一句：**$\lambda(\omega)$ 的模是否受控**。而 $\lambda$ 只依赖 $\omega$，与网格点 $j$、层数 $n$ 无关，这就是常系数格式的威力。

### 2.3 模态解代入法与严格推导的等价性

**算法：模态解（单波）代入法，三步。**

1. **设解**：令 $u_j^n=\hat u^n e^{-i\omega j\Delta x}$，$\omega\in\mathbb R$ 任意，$\hat u^n$ 为该波数在第 $n$ 层的复振幅。
2. **代入**：把模态解代入格式的左右两边。
3. **约公因子**：两边都含公共因子 $e^{-i\omega j\Delta x}$（与求和指标 $s$ 无关），约掉即得 $\hat u^{n+1}=\lambda(\omega)\hat u^n$。

**三行推导摊开。** 代入左端：

$$
\sum_{s=-l_0}^{r_0} a_s\,u_{j+s}^{n+1}
=\sum_{s=-l_0}^{r_0} a_s\,\hat u^{n+1}e^{-i\omega(j+s)\Delta x}
=\Big(\sum_{s=-l_0}^{r_0} a_s e^{-i\omega s\Delta x}\Big)\hat u^{n+1}e^{-i\omega j\Delta x}.
$$

代入右端：

$$
\sum_{s=-l_1}^{r_1} b_s\,u_{j+s}^{n}
=\Big(\sum_{s=-l_1}^{r_1} b_s e^{-i\omega s\Delta x}\Big)\hat u^{n}e^{-i\omega j\Delta x}.
$$

两端相等，约去公共因子 $e^{-i\omega j\Delta x}\neq0$：

$$
\Big(\sum_{s=-l_0}^{r_0} a_s e^{-i\omega s\Delta x}\Big)\hat u^{n+1}
=\Big(\sum_{s=-l_1}^{r_1} b_s e^{-i\omega s\Delta x}\Big)\hat u^{n},
$$

与 2.2 第三步的结果逐字相同，故 $\lambda$ 相同。

**两条路的关系。** 老师说得很明确：简化版本与傅里叶积分理论的完整版本结论一模一样，只不过完整推导太复杂，一般不会写得这么复杂，就用简化版本；真实的这个理论背景是完整推导版本。

**答题时怎么写才不失分。**

- 考场计算增长因子：用简化版（模态解代入），这是标准做法；
- 若题目问「为什么可以假设单波解」：必须搬出「保模延拓 $+$ 傅里叶变换 $+$ Parseval」这条完整逻辑链（1.3–1.5 节）；
- 若题目要求「严格证明」：写四步延拓—变换推导（2.2 节）。

**常见误解。** 以为简化版「不严格」所以不能用——它只是把频域推导的每一步压缩了，结论严格成立；真正的限制是格式必须线性常系数，非线性或变系数时模态解不再解耦。

### 2.4 第一定理：$L^2$ 模稳定性的充要条件

【课堂强调】老师说「这个定理本身比较重要」。

**定理（双层格式 $L^2$ 模稳定性的充要条件）。** 设格式（1.1 节）的增长因子为 $\lambda(\omega)$。则该格式在离散 $L^2$ 模意义下稳定，当且仅当存在与 $\Delta t$（及 $\omega$）无关的常数 $K>0$，使得

$$
|\lambda(\omega)|^n\le K,\qquad \forall\omega\in\mathbb R,\quad \forall n\ \text{满足}\ n\Delta t\le T .
$$

**三个「任意」缺一不可。**

1. **对任意波数 $\omega\in\mathbb R$**：初值分解里所有频率都要被控住，漏一个高频就可能爆掉；
2. **对任意层数 $n$**：$n$ 可随 $\Delta t\to0$ 趋于无穷，不能给 $n$ 设上限（只要求 $n\Delta t\le T$）；老师说「这个 $N$ 次方你也不能做任何的限制，你要允许 $N$ 趋于无穷」；
3. **常数 $K$ 与 $\Delta t$ 无关**：这是「一致有界」的关键；若 $K$ 随 $\Delta t\to0$ 爆炸，则不稳定。

**充分性（「右推左」）：条件 $\Rightarrow$ 稳定。**

第 1 步：把目标翻译成频域。要证的稳定性是 $\|u^n\|_{\ell^2_{\Delta x}}\le K\|u^0\|_{\ell^2_{\Delta x}}$。由恒等式链（1.5 节），它等价于

$$
\|\hat u^n\|_{L^2(\mathrm d\omega)}\le K\,\|\hat u^0\|_{L^2(\mathrm d\omega)} .
$$

第 2 步：逐点估计。由 $\hat u^{n+1}=\lambda\hat u^n$，对每个固定 $\omega$ 迭代 $n$ 次：

$$
|\hat u^n(\omega)|=|\lambda(\omega)|^n\,|\hat u^0(\omega)|\le K\,|\hat u^0(\omega)| .
$$

这里用了条件 $|\lambda(\omega)|^n\le K$，它对每个 $\omega$ 成立。

第 3 步：平方并积分（提升为模估计）。

$$
\|\hat u^n\|_{L^2(\mathrm d\omega)}^2=\int_{\mathbb R}|\hat u^n(\omega)|^2\,\mathrm d\omega
\le K^2\int_{\mathbb R}|\hat u^0(\omega)|^2\,\mathrm d\omega
=K^2\|\hat u^0\|_{L^2(\mathrm d\omega)}^2 .
$$

开方得 $\|\hat u^n\|\le K\|\hat u^0\|$。再由恒等式链换回离散模：$\|u^n\|_{\ell^2_{\Delta x}}\le K\|u^0\|_{\ell^2_{\Delta x}}$。

**关键动作：把 $K$ 提到积分号外。** 因为 $|\lambda(\omega)|^n\le K$ 对 $\omega$ 一致成立（这正是条件的内容），所以 $K$ 与 $\omega$ 无关，可以提到积分外。这是「一致有界 $\Rightarrow$ 模有界」的标准手法；如果 $K$ 依赖 $\omega$，积分后就会失控。

**必要性（「左推右」）：稳定 $\Rightarrow$ 条件。** 证明是构造性的：对每个固定的 $\omega$，专门挑一个该频率的单波作初值，看它被放大多少。

第 1 步：取单波初值。固定任意 $\omega\in\mathbb R$，取

$$
u_j^0=\hat u^0 e^{-i\omega j\Delta x},\qquad j\in\mathbb Z,\quad \hat u^0\neq0 .
$$

第 2 步：单波性在格式下保持。因格式线性常系数，模态解代入后 $j$ 的依赖只剩 $e^{-i\omega j\Delta x}$，故对一切 $n$：

$$
u_j^n=\hat u^n e^{-i\omega j\Delta x},\qquad \hat u^n=[\lambda(\omega)]^n\hat u^0 .
$$

第 3 步：算两层离散模之比。

$$
\|u^n\|_{\ell^2_{\Delta x}}^2=\Delta x\sum_j|\hat u^n|^2
=|\lambda(\omega)|^{2n}\Delta x\sum_j|\hat u^0|^2
=|\lambda(\omega)|^{2n}\|u^0\|_{\ell^2_{\Delta x}}^2,
$$

故 $\|u^n\|_{\ell^2_{\Delta x}}=|\lambda(\omega)|^n\|u^0\|_{\ell^2_{\Delta x}}$。

第 4 步：用稳定性把比值控住。若格式稳定，则存在 $K$ 使 $\|u^n\|\le K\|u^0\|$，结合上式得 $|\lambda(\omega)|^n\le K$，对一切 $n$ 成立。由于 $\omega$ 任意，故对一切 $\omega\in\mathbb R$ 成立。

**一个技术细节：单波初值不在 $\ell^2$ 里。** 严格地说，$u_j^0=\hat u^0e^{-i\omega j\Delta x}$ 的模恒为常数，其 $\ell^2_{\Delta x}$ 模发散（无限多个相同大小的项相加）。严格处理需用「在 $[-N,N]$ 上取单波、其余取零」的截断再令 $N\to\infty$，或改用周期问题上的傅里叶级数（此时单波是合法的本征函数）。老师说这一步是「构造的方法」；考试通常只要求点明「构造性证明、取单波为初值」，但知道这个细节会显得更严谨。

**几何意义。** 把 $\lambda(\omega)$ 看成复平面上随 $\omega$ 移动的点。稳定性要求这整条曲线（$\omega$ 遍历 $[-\pi/\Delta x,\pi/\Delta x]$）落在单位闭圆盘内；严格条件还要求它不贴着边界来回跑。FTCS 的 $\lambda$ 是实轴上的线段 $[1-4\mu,1]$：$\mu<1/2$ 时整段在圆盘内，$\mu=1/2$ 时左端点恰好落在 $-1$，$\mu>1/2$ 时左端点跑到圆盘外。

**适用边界。** 定理对双层线性常系数格式、纯初值或周期问题成立；对多层格式需先化成一阶方程组（此时用增长矩阵）；对有界非周期边界问题，边界会引入额外的反射机制，von Neumann 条件只是必要条件。

### 2.5 von Neumann 条件：可直接使用的判据

**为什么需要第二个定理。** 第一定理虽充要，但要求验证「$|\lambda|^n\le K$ 对一切 $n$」，实际上没法直接算：$n$ 任意，还要先对 $\omega$ 取上确界再取 $n$ 次方。于是需要一个等价的、只涉及 $\lambda$ 本身的条件。

【课堂强调】老师说「这个是一个比较实用的」。

**定理（von Neumann 条件）。** 格式在离散 $L^2$ 模意义下稳定，当且仅当存在与 $\omega$、$\Delta t$ 均无关的常数 $C\ge0$，使得

$$
|\lambda(\omega)|\le 1+C\Delta t,\qquad \forall\omega\in\mathbb R .
$$

**必要性：由「$n$ 次方受控」推出「一次方受控」。**（老师板书逐行）

第 1 步：取一个特殊的 $n$。令

$$
N:=\Big\lfloor\frac{T}{\Delta t}\Big\rfloor\quad(\text{向下取整}),
$$

其中 $T$ 为给定终止时刻。则 $N\Delta t\le T$，故 $n=N$ 是第一定理允许的层数，于是

$$
|\lambda|^N\le K\ \Longrightarrow\ |\lambda|\le K^{1/N}.
$$

第 2 步：把 $K^{1/N}$ 线性化（Bernoulli 不等式）。由 $n=0$ 时条件给出 $1\le K$，故 $K\ge1$。对 $K\ge1$、$N\ge1$，由 Bernoulli 不等式

$$
\Big(1+\frac{K}{N}\Big)^N\ge 1+N\cdot\frac{K}{N}=1+K\ge K,
$$

两边开 $N$ 次方得 $K^{1/N}\le 1+\dfrac{K}{N}$。

第 3 步：把 $1/N$ 换成 $\Delta t$。由取整定义 $N=\lfloor T/\Delta t\rfloor>\dfrac{T}{\Delta t}-1$。只要 $\Delta t$ 不太大（例如 $\Delta t\le T/2$，实际计算总是如此），就有

$$
N>\frac{T}{\Delta t}-1\ge\frac{T}{2\Delta t}
\ \Longrightarrow\ \frac{1}{N}<\frac{2\Delta t}{T}.
$$

第 4 步：合并。

$$
|\lambda|\le K^{1/N}\le 1+\frac{K}{N}\le 1+\frac{2K}{T}\Delta t=1+C\Delta t,
\qquad C:=\frac{2K}{T}.
$$

$C$ 只依赖 $K$ 与 $T$，与 $\omega$、$\Delta t$ 无关，正合条件的要求。

**充分性：由「一次方受控」反推「$n$ 次方受控」。**（老师说「从右到左自个儿就更好整」）

设 $|\lambda(\omega)|\le 1+C\Delta t$ 成立。对任意满足 $n\Delta t\le T$ 的 $n$：

$$
|\lambda(\omega)|^n\le(1+C\Delta t)^n .
$$

用基本不等式 $\ln(1+x)\le x$（$x\ge0$）得 $1+C\Delta t\le e^{C\Delta t}$，故

$$
(1+C\Delta t)^n\le e^{Cn\Delta t}\le e^{CT}.
$$

取 $K:=e^{CT}$（与 $\omega,\Delta t$ 无关），即得第一定理的条件。

**两个定理的逻辑关系，一句话总结。** 第一定理与 von Neumann 条件是同一件事的两种写法：前者「$n$ 次方受控」，后者「一次方受控（允许 $1+C\Delta t$ 的松弛）」。证明的核心技巧只有两个：取 $N=\lfloor T/\Delta t\rfloor$ 把 $n$ 次方降成一次方，以及指数化 $e^{CT}$ 把 $n$ 次方升回去。

**为什么允许 $1+C\Delta t$ 而不是直接 $1$。** 因为许多格式（如 Crank–Nicolson 的某些变体、含低阶项的格式）在一个时间步内会有 $O(\Delta t)$ 量级的温和增长；只要这个增长随 $\Delta t\to0$ 消失，$n$ 步累积起来仍被 $e^{CT}$ 控制，不影响稳定性。硬要求 $|\lambda|\le1$ 会把这类本可用的格式误判为不稳定。

### 2.6 严格 von Neumann 条件：取 $C=0$ 的含义

**定理（严格 von Neumann 条件）。** 若增长因子 $\lambda$ 本身不显含 $\Delta t$（只含 $\omega\Delta x$、$\mu$ 之类），通常可取 $C=0$，得到

$$
|\lambda(\omega)|\le1,\qquad \forall\omega\in\mathbb R .
$$

**老师说法的准确含义。** 老师原话大意：一般情况下，如果 $\lambda$ 里根本没有 $\Delta t$ 这一项，就像黑板上推的显格式，$\lambda$ 最后是 $1$ 减去某个东西（经由 $\mu$ 与 $\Delta t$ 相关），没有直接包含 $\Delta t$ 这一项，通常可取 $C$ 等于 $0$，也就是得到了严格 von Neumann 条件。

**$C=0$ 到底省掉了什么。** $C=0$ 意味着「不容许任何随时间增长的松弛」。从 2.5 节第 2 步看，$C$ 出现的唯一位置是把 $K^{1/N}$ 放大成 $1+K/N$；取 $C=0$ 等价于把界定常数取成 $K=1$，于是稳定性退化为

$$
\|u^n\|_{\ell^2_{\Delta x}}\le\|u^0\|_{\ell^2_{\Delta x}},
$$

即后续时刻解的模严格不超过初始时刻——「模不增」，是更强的（充分）要求。一般情形下 $K$ 可能大于 $1$，允许模温和增长（上界 $K=e^{CT}$）。

**为什么「不显含 $\Delta t$ 就能取 $C=0$」在逻辑上成立。** 若 $\lambda$ 与 $C$ 都不依赖 $\Delta t$，而 $|\lambda|\le1+C\Delta t$ 对一切足够小的 $\Delta t>0$ 成立，则令 $\Delta t\to0^+$ 即得 $|\lambda|\le1$。这不是近似，而是取极限。反之，若 $\lambda$ 显含 $\Delta t$（例如 $\lambda=1-c\Delta t$），则不能这样取极限，必须保留 $1+C\Delta t$ 的松弛。

**注意逻辑方向。** 严格条件 $|\lambda|\le1$ 是**充分**条件，不是必要条件；von Neumann 条件 $|\lambda|\le1+C\Delta t$ 才是充要的。说「$C=0$ 时 $|\lambda|\le1$ 等价于稳定」只在「$\lambda$ 不显含 $\Delta t$ 且可去松弛」的语境下成立。

**一张表理清 $C$、$K$、结论的对应。**

| 条件 | 界定常数 | 稳定性结论 |
|---|---|---|
| $|\lambda|^n\le K$（第一定理） | $K>0$ | $\|u^n\|\le K\|u^0\|$ |
| $|\lambda|\le1+C\Delta t$（von Neumann） | $K=e^{CT}$ | $\|u^n\|\le e^{CT}\|u^0\|$ |
| $|\lambda|\le1$（严格，$C=0$） | $K=1$ | $\|u^n\|\le\|u^0\|$（模不增） |

**常见误解。** 只写「$C=0$ 时 $|\lambda|\le1$」，却说不出 $C$ 与 $K$ 的对应关系（$K=e^{CT}$，$C=0\Rightarrow K=1$），这是讲义点名的第 8 条易错点。

### 2.7 显式 FTCS 的稳定性定理

**定理。** 对模型方程 $u_t=au_{xx}$（$a>0$），显式 FTCS 格式

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}=a\,\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}
$$

的增长因子为

$$
\lambda(\omega)=1-4\mu\sin^2\frac{\omega\Delta x}{2},\qquad \mu=\frac{a\Delta t}{\Delta x^2},
$$

它在 $L^2$ 模意义下稳定当且仅当

$$
\mu\le\frac12
\qquad\Longleftrightarrow\qquad
\Delta t\le\frac{\Delta x^2}{2a}
\qquad\Longleftrightarrow\qquad
2a\Delta t\le\Delta x^2 .
$$

**证明。** 见 4.1 节的完整板书；核心是 $\lambda$ 为实数，$|\lambda|\le1$ 等价于 $-1\le1-4\mu\sin^2(\theta/2)\le1$，右半边自动成立，左半边给出 $4\mu\sin^2\le2$ 对一切 $\theta$ 成立，取 $\sin^2=1$ 的最坏情形即得 $\mu\le1/2$。

**这个结论与矩阵方法「一模一样」。** 【课堂强调】老师特意点明：这个结论与此前用矩阵分析（特征值）推出的结论一模一样，都是 $\mu\le1/2$。考试若同时问两种方法，务必指出结论一致性：矩阵（特征值）方法与傅里叶（增长因子）方法对常系数、纯初值或周期问题是等价的。矩阵方法把格式写成 $u^{n+1}=Cu^n$，要求 $C$ 的谱半径 $\le1$；傅里叶方法要求 $|\lambda(\omega)|\le1$ 对一切 $\omega$。二者本质是同一件事的两种视角。

**$\mu$ 的物理含义：为什么显格式必须「时间步足够小」。** 条件说明 $\Delta t\le\Delta x^2/(2a)$，即 $\Delta t=O(\Delta x^2)$。这是抛物型方程显格式的典型限制：空间步长减半，时间步长要减到四分之一。直观原因：显格式一个时间步内只让信息从相邻一个网格点传过来，而热传导在时间 $\Delta t$ 内的影响范围是 $\sqrt{2a\Delta t}$，必须被 $\Delta x$ 盖住。

**$a<0$ 的情形。** 若 $a<0$（反向热方程），则 $\mu<0$，$\lambda=1-4\mu\sin^2(\theta/2)\ge1$，且仅当 $\theta=2k\pi$（即 $\sin(\theta/2)=0$）时取等号，其余模态 $|\lambda|>1$，故对任何 $\Delta t>0$ 都不稳定。这与反向热方程本身的不适定性一致：格式不稳定只是方程不适定的数值反映。

### 2.8 隐式格式的稳定性【补充】

讲义只把显格式推到底，但「显式/隐式格式的稳定性条件」是对比考点，故补充两个标准隐式格式。

**（1）隐式 BTCS（backward Euler）。** 格式为

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}=a\,\frac{u_{j+1}^{n+1}-2u_j^{n+1}+u_{j-1}^{n+1}}{\Delta x^2}.
$$

整理成双层形式：$-\mu u_{j-1}^{n+1}+(1+2\mu)u_j^{n+1}-\mu u_{j+1}^{n+1}=u_j^n$。代入模态解，左端系数因子为 $1+2\mu-\mu(e^{i\theta}+e^{-i\theta})=1+2\mu-2\mu\cos\theta=1+4\mu\sin^2(\theta/2)$，故

$$
\lambda(\omega)=\frac{1}{1+4\mu\sin^2\dfrac{\theta}{2}} .
$$

显然 $0<\lambda\le1$，对一切 $\mu>0$ 成立，故 **BTCS 无条件稳定（unconditionally stable）**。并且当 $\mu$ 很大时高频模态被强烈衰减（$\theta=\pi$ 时 $\lambda=1/(1+4\mu)$），这是隐式格式的耗散性。

**（2）Crank–Nicolson（CN）。** 格式为

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}
=\frac{a}{2}\left(\frac{\delta^2u^{n+1}}{\Delta x^2}+\frac{\delta^2u^n}{\Delta x^2}\right),
\qquad \delta^2u_j=u_{j+1}-2u_j+u_{j-1}.
$$

整理后代入模态解得

$$
\lambda(\omega)=\frac{1-2\mu\sin^2\dfrac{\theta}{2}}{1+2\mu\sin^2\dfrac{\theta}{2}} .
$$

分母 $1+2\mu\sin^2(\theta/2)$ 恒正；记 $x=2\mu\sin^2(\theta/2)\ge0$，则 $\lambda=\dfrac{1-x}{1+x}$，由 $|1-x|\le1+x$ 得 $|\lambda|\le1$ 对一切 $\mu>0$ 成立，**CN 也无条件稳定**。但与 BTCS 不同：当 $\mu\sin^2(\theta/2)\to\infty$（即 $x\to\infty$）时 $\lambda\to-1$，高频模态不被衰减，只做符号交替的振荡，因此 CN 在强刚性情形下可能出现非物理振荡。

**对比要点（答题必写）。** 显格式稳定域是条件性的（$\mu\le1/2$，$\Delta t=O(\Delta x^2)$），隐格式是无条件稳定的；但「无条件稳定」只保证误差不放大，不保证精度——$\Delta t$ 取太大时截断误差仍然很大。稳定性与精度是两件事。

**隐式格式的代价。** 每一步要解一个线性方程组（对一维问题通常是三对角方程组，可用追赶法 $O(N)$ 求解）；显格式每步只需 $O(N)$ 次算术运算但步长受限于 $\Delta x^2$。实际选型要在「每步成本」与「步数」之间权衡。

### 2.9 增长矩阵情形的判据【补充】

**定理（向量型 von Neumann 判据）。** 设增长矩阵为 $G(\omega)$。格式稳定当且仅当存在与 $\omega,\Delta t$ 无关的 $K$，使 $\|[G(\omega)]^n\|\le K$ 对一切 $\omega$ 与 $n\Delta t\le T$ 成立。

**可对角化的情形。** 若 $G(\omega)=P(\omega)\Lambda(\omega)P^{-1}(\omega)$，$\Lambda=\mathrm{diag}(\lambda_1,\dots,\lambda_m)$，则

$$
\|G^n\|\le\|P\|\,\|P^{-1}\|\,\max_k|\lambda_k|^n .
$$

只要 $\|P\|\|P^{-1}\|$ 对 $\omega,\Delta t$ 一致有界，稳定性就等价于每个特征值满足标量 von Neumann 条件。对称矩阵情形 $\|P\|=\|P^{-1}\|=1$，条件最干净。

**非正规的情形。** 若 $P$ 的条件数随 $\Delta t\to0$ 爆炸，或 $G$ 有非平凡的 Jordan 块，则谱半径 $\le1$ 只是必要条件。典型反例见 5.2 节：$G=\begin{pmatrix}1&1\\0&1\end{pmatrix}$ 的谱半径 $=1$，但 $G^n=\begin{pmatrix}1&n\\0&1\end{pmatrix}$ 无界。这时必须直接估计 $\|G^n\|$，或引用 Kreiss 矩阵定理（要求 resolvent 一致有界）。

**应用示例。** 对 $u_t=Au_{xx}$、$A$ 对称，FTCS 的 $G=I-4\mu\sin^2(\theta/2)A$ 对称，故 $\|G\|=\rho(G)$，判据退化为 $\mu\,a_{\max}\le1/2$（此处 $\mu=\Delta t/\Delta x^2$，$a_{\max}$ 为 $A$ 的最大特征值），与标量情形完全平行。

## 3. 算法 / 解题步骤

### 3.1 von Neumann 分析的标准四步（老师说的「三个过程」）

课堂末尾老师留了课后练习，要求「阐述一下……就是三个，就是过程」。讲义把它展开成四步；老师口中的「三个过程」指其中的设解、代入、判条件，整理稿把「写成双层形式」单列为准备步骤。

**第 1 步：写成双层形式。** 把格式整理为 $\sum_s a_s u_{j+s}^{n+1}=\sum_s b_s u_{j+s}^{n}$，读出所有 $a_s,b_s$。为什么先做这一步：只有读出系数，才能写出分子分母的指数和。

**第 2 步：设模态解代入。** 令 $u_j^n=\hat u^n e^{-i\omega j\Delta x}$，代入并约去公因子 $e^{-i\omega j\Delta x}$。为什么可以约：公因子与求和指标 $s$ 无关，且恒不为零。

**第 3 步：求增长因子。** 得 $\hat u^{n+1}=\lambda(\omega)\hat u^n$，写出

$$
\lambda(\omega)=\frac{\sum_s b_s e^{-i\omega s\Delta x}}{\sum_s a_s e^{-i\omega s\Delta x}},
$$

并化为实三角函数形式（配对 $s$ 与 $-s$，用欧拉公式）。

**第 4 步：判条件。** 令 $|\lambda(\omega)|\le1$（或 $\le1+C\Delta t$）对一切 $\omega$ 成立，求出对 $\Delta t,\Delta x$ 的限制（CFL 条件）。关键是「对一切 $\omega$」：要取最坏频率。

### 3.2 把 $\lambda$ 化为实三角函数形式的技巧

**技巧一：配对求和。** 若系数满足 $b_{-s}=b_s$（对称格式），则 $\sum_s b_s e^{-i\theta s}=b_0+2\sum_{s\ge1}b_s\cos(s\theta)$。同理对分母。这一步把复指数变成实余弦，便于判号。

**技巧二：半角公式。** $1-\cos\theta=2\sin^2(\theta/2)$ 是出现频率最高的恒等式；$1+\cos\theta=2\cos^2(\theta/2)$ 次之。FTCS 的 $\lambda=1-2\mu(1-\cos\theta)$ 必须化成 $1-4\mu\sin^2(\theta/2)$，否则不容易看出最小值。

**技巧三：复数的模平方。** 若 $\lambda=A+iB$，则 $|\lambda|^2=A^2+B^2$。对 $A,B$ 都是 $\cos\theta,\sin\theta$ 的一次式，展开后用 $\cos^2+\sin^2=1$ 化简，通常得到 $|\lambda|^2=1-(\text{非负因子})\cdot\sin^2(\theta/2)$ 的形式，条件一眼可见。

**技巧四：$\theta$ 的取值范围。** $\lambda$ 关于 $\theta$ 以 $2\pi$ 为周期，故只需 $\theta\in[-\pi,\pi]$。$\sin^2(\theta/2)$ 在该区间上从 $0$ 增到 $1$ 再减回 $0$，最大值 $1$ 在 $\theta=\pm\pi$ 取到，最小值 $0$ 在 $\theta=0$ 取到。

### 3.3 判断 $|\lambda|\le1$ 的可操作套路

**情形 A：$\lambda$ 为实数。** 条件等价于 $-1\le\lambda\le1$。分别解两个不等式，通常右半边自动成立（因 $\lambda=1-\text{非负项}$），左半边给出真正的限制。

**情形 B：$\lambda$ 为复数。** 计算 $|\lambda|^2$，条件等价于 $|\lambda|^2\le1$。若 $|\lambda|^2=1-\gamma\sin^2(\theta/2)$，则条件为 $\gamma\ge0$（且若 $\gamma$ 含 $\mu$，还要检查 $\mu$ 的符号与范围）。

**情形 C：$\lambda$ 含多个参数。** 先固定 $\theta$ 求 $|\lambda|$ 的表达式，再对 $\theta$ 求最大。最坏频率通常在 $\theta=0$（低频）或 $\theta=\pi$（高频）；若两端都满足，中间通常也满足（单调性需验证）。

**情形 D：一致性检查。** 对相容格式必有 $\lambda(0)=1$（因 $\omega=0$ 时 $e^{-i\omega s\Delta x}=1$，$\lambda=\sum b_s/\sum a_s$，而相容性要求 $\sum a_s=\sum b_s$）。【补充】所以 $\theta=0$ 永远「刚好稳定」，真正危险的是高频端 $\theta\approx\pi$。这也是为什么判据总在 $\sin^2=1$ 处取最坏值。

### 3.4 隐式格式与方程组的操作差异

**隐式格式。** 步骤完全相同，只是左端系数 $a_{\pm1}\ne0$，故分母是 $\sum_s a_se^{-i\theta s}$ 而不是常数。整理时先把所有 $n+1$ 层项移到左边、$n$ 层项移到右边，再读系数。分母恒正（如 BTCS、CN）时，$|\lambda|\le1$ 往往对整个 $\mu>0$ 成立。

**方程组。** 模态解写成向量形式 $U_j^n=\hat U^ne^{-i\omega j\Delta x}$，得到的不是标量 $\lambda$ 而是矩阵 $G(\omega)$。此时：

1. 先求 $G(\omega)$ 的显式表达式；
2. 再求其特征值（若 $G$ 可对角化）或估计 $\|G^n\|$；
3. 对每个特征值套用标量判据，取最坏的那个。

**多层格式。** 先把多层格式化成一阶方程组（引入辅助变量），再用增长矩阵；不能直接套双层公式。

### 3.5 手算检查清单

1. 模态解是否写成 $e^{-i\omega j\Delta x}$（有没有漏 $\Delta x$）？
2. 分子是否用旧层系数 $b$、分母是否用新层系数 $a$？
3. 指数符号是否与本课约定（正变换核 $e^{+i\omega x}$，平移给 $e^{-i\omega s\Delta x}$）一致？
4. 是否把 $e^{i\theta}+e^{-i\theta}$ 正确合并为 $2\cos\theta$？
5. 是否用了半角公式把 $1-\cos\theta$ 化成 $2\sin^2(\theta/2)$？
6. 判 $|\lambda|\le1$ 时是否取了「对一切 $\theta$」的最坏值？
7. 结论是否写成了对 $\Delta t,\Delta x$ 的显式限制（CFL 条件）？
8. 是否检查了 $\lambda(0)=1$（相容性自检）？

## 4. 典型例题

### 4.1 例 1：显式 FTCS 的完整分析（课堂唯一推到底的例题）

【课堂强调】这是老师本讲唯一完整推到底的例题，也是课本 2.3 节的典型例题，务必掌握到能独立重写的程度。

**题目。** 对模型方程 $u_t=au_{xx}$（$a>0$ 为常数），取显式 FTCS 格式

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}=a\,\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}.
$$

求增长因子 $\lambda(\omega)$，并判断其 $L^2$ 模稳定的条件。

**第 1 步：整理成双层形式。** 两边乘 $\Delta t$，并把 $u_j^n$ 移到右边：

$$
u_j^{n+1}=u_j^n+\frac{a\Delta t}{\Delta x^2}\big(u_{j+1}^n-2u_j^n+u_{j-1}^n\big)
=\mu u_{j-1}^n+(1-2\mu)u_j^n+\mu u_{j+1}^n,
\qquad \mu:=\frac{a\Delta t}{\Delta x^2}.
$$

读系数：左层唯一项 $a_0=1$；右层 $b_{-1}=b_1=\mu$，$b_0=1-2\mu$。

**第 2 步：设模态解并代入。** 令 $u_j^n=\hat u^ne^{-i\omega j\Delta x}$，则

$$
u_{j\pm1}^n=\hat u^n e^{-i\omega(j\pm1)\Delta x}=\hat u^n e^{-i\omega j\Delta x}e^{\mp i\omega\Delta x}.
$$

代入上式：

$$
\hat u^{n+1}e^{-i\omega j\Delta x}
=\Big[\mu e^{+i\omega\Delta x}+(1-2\mu)+\mu e^{-i\omega\Delta x}\Big]\hat u^n e^{-i\omega j\Delta x}.
$$

**第 3 步：约去公因子。** 两端同除 $e^{-i\omega j\Delta x}$：

$$
\hat u^{n+1}=\Big[(1-2\mu)+\mu\big(e^{i\omega\Delta x}+e^{-i\omega\Delta x}\big)\Big]\hat u^n .
$$

**第 4 步：用欧拉公式合并。** 记 $\theta:=\omega\Delta x$，则 $e^{i\theta}+e^{-i\theta}=2\cos\theta$：

$$
\lambda(\omega)=(1-2\mu)+2\mu\cos\theta=1-2\mu(1-\cos\theta)
=1-4\mu\sin^2\frac{\theta}{2}
=1-4\mu\sin^2\frac{\omega\Delta x}{2}.
$$

末步用了半角公式 $1-\cos\theta=2\sin^2(\theta/2)$。

**第 5 步：判断稳定性。** 由上式知 $\lambda\in\mathbb R$，故 $|\lambda|\le1$ 等价于

$$
-1\le1-4\mu\sin^2\frac{\omega\Delta x}{2}\le1 .
$$

- 右半边恒成立：因 $\mu>0$ 且 $\sin^2\ge0$，故 $\lambda=1-4\mu\sin^2\le1$。
- 左半边给出真正的限制：

$$
1-4\mu\sin^2\frac{\omega\Delta x}{2}\ge-1
\iff \mu\sin^2\frac{\omega\Delta x}{2}\le\frac12 .
$$

此式须对一切 $\omega\in\mathbb R$ 成立；而 $\omega$ 任意时 $\sin^2(\omega\Delta x/2)$ 可取到最大值 $1$（例如 $\omega\Delta x=\pi$），故最坏情形给出

$$
\mu=\frac{a\Delta t}{\Delta x^2}\le\frac12
\qquad\Longleftrightarrow\qquad
\Delta t\le\frac{\Delta x^2}{2a}
\qquad\Longleftrightarrow\qquad
2a\Delta t\le\Delta x^2 .
$$

**$\sin^2$ 取最大值这一步不能省。** 很多答案写「$4\mu\sin^2\le2$，所以 $\mu\le1/2$」就直接跳过去。严格地说，是由「$\sin^2(\omega\Delta x/2)\le1$ 对一切 $\omega$ 成立」且「存在 $\omega$ 使其等于 $1$」（例如 $\omega\Delta x=\pi$），才逼出 $\mu\le1/2$。因为条件是「对任意 $\omega$ 成立」，所以要取最坏的那个 $\omega$。老师说：「这个东西要对任意的 $\omega$ 成立，所以最大的话这个 $\sin^2$ 是可以到一的。」

**答案。** $\lambda(\omega)=1-4\mu\sin^2\dfrac{\omega\Delta x}{2}$，$L^2$ 模稳定当且仅当 $\mu=\dfrac{a\Delta t}{\Delta x^2}\le\dfrac12$。

**三种问法都要答对。**

1. 问「求增长因子」→ 答 $\lambda=1-4\mu\sin^2\dfrac{\omega\Delta x}{2}$；
2. 问「判断稳定性并求条件」→ 答 $|\lambda|\le1\iff\mu\le\dfrac12$；
3. 问「用 von Neumann 条件写」→ 答 $|\lambda|\le1$（此处 $C=0$），故 $\mu\le\dfrac12$。

**变式 1：问最坏模态。** $\theta=\pi$ 时 $\lambda=1-4\mu$；当 $\mu=1/2$ 时 $\lambda=-1$，该模态不衰减、只做符号交替，称为**中性稳定（neutrally stable）**。这说明临界步长下格式并不耗散最高频误差。

**变式 2：问两种方法的一致性。** 矩阵方法把格式写成 $u^{n+1}=Cu^n$，$C=\mathrm{tridiag}(\mu,1-2\mu,\mu)$；在 Dirichlet 边界下（$N$ 个内点），其特征值为 $1-4\mu\sin^2\dfrac{k\pi}{2(N+1)}$（$k=1,\dots,N$），谱半径 $\le1$ 同样给出 $\mu\le1/2$。两条路结论一致。

### 4.2 例 2：数值代入——$\mu=0.4$ 与 $\mu=0.6$ 的对比

**题目。** 取 $a=1$、$\Delta x=0.1$，问 $\Delta t=0.004$ 与 $\Delta t=0.006$ 时格式是否稳定？若不稳，最高频误差经过 $50$ 步放大多少倍？

**计算网格比。**

$$
\Delta x^2=0.01,\qquad
\mu=\frac{\Delta t}{0.01}=100\Delta t .
$$

- $\Delta t=0.004$：$\mu=0.4\le0.5$，稳定。
- $\Delta t=0.006$：$\mu=0.6>0.5$，不稳定。

临界步长 $\Delta t^\ast=\dfrac{\Delta x^2}{2a}=0.005$。

**最坏模态。** $\theta=\pi$（即 $\omega\Delta x=\pi$，波长 $2\Delta x$ 的锯齿波）使 $\sin^2(\theta/2)=1$，故 $\lambda_{\min}=1-4\mu$。

- $\mu=0.4$：$\lambda_{\min}=1-1.6=-0.6$，$|\lambda|=0.6<1$。$50$ 步后振幅为 $0.6^{50}$。由 $\ln0.6=-0.5108$，$50\ln0.6=-25.54$，$e^{-25.54}\approx8.1\times10^{-12}$，迅速衰减。
- $\mu=0.6$：$\lambda_{\min}=1-2.4=-1.4$，$|\lambda|=1.4>1$。$50$ 步后振幅为 $1.4^{50}$。由 $\ln1.4=0.3365$，$50\ln1.4=16.82$，$e^{16.82}\approx2.0\times10^{7}$。

**结论。** $\mu=0.6$ 时，初始振幅为 $1$ 的最高频误差经过 $50$ 步放大到约 $2\times10^7$ 倍，数值解完全失真。这解释了为什么显格式必须严格满足 $\Delta t\le\Delta x^2/(2a)$：不是「精度差一点」，而是指数爆炸。

**验算。** $1.4^2=1.96$，$1.4^{10}\approx28.93$，$1.4^{50}=(1.4^{10})^5\approx28.93^5$。$28.93^2\approx837$，$28.93^4\approx7.0\times10^5$，再乘 $28.93$ 约 $2.0\times10^7$，与上面一致。

**变式：为什么是 $\theta=\pi$ 最危险？** 因为 $\lambda(0)=1$（低频、波长很长，格式几乎精确），而 $\lambda(\pi)=1-4\mu$ 最小（可能到 $-1$ 以下）。误差中最难看的正是网格尺度的锯齿分量，显格式对它的放大最厉害。

### 4.3 例 3：隐式 BTCS（无条件稳定）【补充】

**题目。** 对 $u_t=au_{xx}$，取隐式 BTCS 格式，求 $\lambda$ 并判断稳定性；取 $\mu=6$、$\theta=\pi$，问 $50$ 步后误差放大多少倍？

**第 1 步：写成双层形式。**

$$
-\mu u_{j-1}^{n+1}+(1+2\mu)u_j^{n+1}-\mu u_{j+1}^{n+1}=u_j^n .
$$

读系数：$a_{-1}=a_1=-\mu$，$a_0=1+2\mu$；$b_0=1$。

**第 2 步：代入模态解。** 左端因子为

$$
(1+2\mu)-\mu\big(e^{i\theta}+e^{-i\theta}\big)=1+2\mu-2\mu\cos\theta=1+4\mu\sin^2\frac{\theta}{2}.
$$

故

$$
\lambda(\omega)=\frac{1}{1+4\mu\sin^2\dfrac{\theta}{2}} .
$$

**第 3 步：判条件。** 分母 $\ge1$，故 $0<\lambda\le1$ 对一切 $\mu>0$、一切 $\theta$ 成立。**BTCS 无条件稳定**，且 $\lambda>0$（无符号交替）。

**数值验证。** $\mu=6$、$\theta=\pi$：$\lambda=\dfrac{1}{1+24}=\dfrac{1}{25}=0.04$。$50$ 步后振幅为 $0.04^{50}=4^{50}\times10^{-100}$，约为 $10^{-70}$ 量级，彻底衰减。

**讨论。** 显格式在 $\mu=6$ 时放大因子 $|1-24|=23$，早已爆炸；隐格式却把同一个模态压到 $0.04$。这就是无条件稳定的威力。代价是每步要解三对角方程组。

### 4.4 例 4：Crank–Nicolson【补充】

**题目。** 对 $u_t=au_{xx}$，取 CN 格式，求 $\lambda$；取 $\mu=6$、$\theta=\pi$，求 $50$ 步后的放大倍数。

**推导。** CN 是显式与隐式各取一半：

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}
=\frac{a}{2}\left(\frac{\delta^2u_j^{n+1}}{\Delta x^2}+\frac{\delta^2u_j^n}{\Delta x^2}\right).
$$

代入模态解，$\delta^2$ 对应的因子为 $e^{i\theta}-2+e^{-i\theta}=-4\sin^2(\theta/2)$，故

$$
\hat u^{n+1}\Big(1+2\mu\sin^2\frac{\theta}{2}\Big)
=\hat u^n\Big(1-2\mu\sin^2\frac{\theta}{2}\Big),
$$

$$
\lambda(\omega)=\frac{1-2\mu\sin^2\dfrac{\theta}{2}}{1+2\mu\sin^2\dfrac{\theta}{2}} .
$$

**判条件。** 设 $x:=2\mu\sin^2(\theta/2)\ge0$，则 $\lambda=\dfrac{1-x}{1+x}$，$|\lambda|\le1$ 等价于 $|1-x|\le1+x$，即 $-(1+x)\le1-x\le1+x$，两端都成立（左端等价于 $-1-x\le1-x\iff-1\le1$；右端等价于 $1-x\le1+x\iff x\ge0$）。故 **CN 无条件稳定**。

**数值验证。** $\mu=6$、$\theta=\pi$：$x=12$，$\lambda=\dfrac{1-12}{1+12}=-\dfrac{11}{13}\approx-0.846$。$50$ 步后振幅为 $0.846^{50}$。$\ln0.846=-0.1672$，$50\ln0.846=-8.36$，$e^{-8.36}\approx2.3\times10^{-4}$。

**与 BTCS 对比。** 同一模态，BTCS 给 $0.04$（强衰减），CN 给 $-0.846$（弱衰减且符号交替）。CN 的二阶精度换来了较弱的耗散，在刚性问题上可能留下高频振荡。这正说明「稳定」与「耗散/精度」不是一回事。

### 4.5 例 5：一阶对流方程的上风格式（upwind）

**题目。** 对 $u_t+au_x=0$（$a>0$），取上风格式

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}+a\,\frac{u_j^n-u_{j-1}^n}{\Delta x}=0,
$$

求 $\lambda$ 与稳定性条件。

**整理。** 令 $\nu=\dfrac{a\Delta t}{\Delta x}$（库朗数），则

$$
u_j^{n+1}=u_j^n-\nu(u_j^n-u_{j-1}^n)=(1-\nu)u_j^n+\nu u_{j-1}^n .
$$

读系数：$a_0=1$；$b_0=1-\nu$，$b_{-1}=\nu$。

**代入模态解。**

$$
\lambda=1-\nu+\nu e^{-i\theta}=(1-\nu)+\nu(\cos\theta-i\sin\theta).
$$

**计算模平方。**

$$
|\lambda|^2=(1-\nu+\nu\cos\theta)^2+\nu^2\sin^2\theta
=(1-\nu)^2+2\nu(1-\nu)\cos\theta+\nu^2
=1-2\nu(1-\nu)(1-\cos\theta)
=1-4\nu(1-\nu)\sin^2\frac{\theta}{2}.
$$

**判条件。** 对一切 $\theta$ 有 $|\lambda|^2\le1$，等价于 $\nu(1-\nu)\ge0$，即

$$
0\le\nu\le1
\qquad\Longleftrightarrow\qquad
a\Delta t\le\Delta x .
$$

这就是对流方程的 **CFL 条件（Courant–Friedrichs–Lewy condition）**。物理意义：一个时间步内信息传播的距离 $a\Delta t$ 不能超过一个空间步长 $\Delta x$。

**数值验证。** $\nu=0.5$、$\theta=\pi/2$：$\lambda=0.5-0.5i$，$|\lambda|=\sqrt{0.5}\approx0.707<1$，稳定。$\nu=1.2$、$\theta=\pi$：$|\lambda|^2=1-4(1.2)(-0.2)=1+0.96=1.96$，$|\lambda|=1.4>1$，不稳定。

**边界情形。** $\nu=1$ 时 $\lambda=e^{-i\theta}$，$|\lambda|=1$，格式退化为「精确平移」——数值解把初值整体右移一格，无衰减也无增长（中性稳定）。这也说明 CFL 条件在 $\nu=1$ 处是临界点。

### 4.6 例 6：中心差分对流格式为什么无条件不稳定（反例）

**题目。** 对 $u_t+au_x=0$，取显式中心差分

$$
\frac{u_j^{n+1}-u_j^n}{\Delta t}+a\,\frac{u_{j+1}^n-u_{j-1}^n}{2\Delta x}=0 .
$$

求 $\lambda$ 并判断稳定性。

**推导。** 整理得

$$
u_j^{n+1}=u_j^n-\frac{\nu}{2}(u_{j+1}^n-u_{j-1}^n).
$$

代入模态解：

$$
\lambda=1-\frac{\nu}{2}\big(e^{i\theta}-e^{-i\theta}\big)=1-i\nu\sin\theta .
$$

**模平方。**

$$
|\lambda|^2=1+\nu^2\sin^2\theta>1
\qquad(\text{只要 }\sin\theta\neq0).
$$

**结论。** 对任何 $\nu>0$，只要存在 $\sin\theta\ne0$ 的模态，$|\lambda|>1$。例如 $\nu=0.5$、$\theta=\pi/2$ 时 $|\lambda|=\sqrt{1.25}\approx1.118$，$100$ 步后放大 $1.118^{100}=e^{100\times0.1116}\approx e^{11.16}\approx7\times10^4$ 倍。故中心差分对流格式**无条件不稳定**。

**为什么会这样。** 中心差分是「对称」的，它的数值耗散为零，而色散（相位误差）不为零；误差能量无处耗散，只能被格式的反对称部分不断「旋转放大」。上风格式靠偏向一侧的差分引入了数值耗散，才换来条件稳定。这个反例说明：**格式看起来更「对称、更精确」，不一定更稳定**。

**【补充】补救办法：Lax–Friedrichs 格式。** 把 $u_j^n$ 换成相邻两点的平均：

$$
u_j^{n+1}=\frac{u_{j+1}^n+u_{j-1}^n}{2}-\frac{\nu}{2}(u_{j+1}^n-u_{j-1}^n),
$$

则 $\lambda=\cos\theta-i\nu\sin\theta$，$|\lambda|^2=\cos^2\theta+\nu^2\sin^2\theta=1-(1-\nu^2)\sin^2\theta$，稳定当且仅当 $|\nu|\le1$。它在中心差分里加入了 $O(\Delta x^2/\Delta t)$ 的数值黏性，用精度换稳定。

### 4.7 例 7：增长矩阵——两个方程耦合【补充】

**题目。** 考虑方程组 $u_t=Au_{xx}$，其中 $A=\mathrm{diag}(1,4)$（两个分量扩散系数不同），取 FTCS 格式。求稳定性条件。

**推导。** 设 $U_j^n=\hat U^ne^{-i\omega j\Delta x}$，$\hat U^n\in\mathbb R^2$。此处取 $\mu=\Delta t/\Delta x^2$，扩散系数已并入 $A$ 的特征值。对每个分量分别有

$$
\hat U^{n+1}=\big(I-4\mu\sin^2(\theta/2)A\big)\hat U^n,
$$

故增长矩阵

$$
G(\omega)=I-4\mu\sin^2\frac{\theta}{2}\,A
=\begin{pmatrix}1-4\mu\sin^2\frac{\theta}{2}&0\\[2pt]0&1-16\mu\sin^2\frac{\theta}{2}\end{pmatrix}.
$$

**特征值。**

$$
\lambda_1=1-4\mu\sin^2\frac{\theta}{2},\qquad
\lambda_2=1-16\mu\sin^2\frac{\theta}{2}.
$$

**判条件。** 两个特征值都要满足 $|\lambda_k|\le1$ 对一切 $\theta$：

- $\lambda_1$：给出 $\mu\le1/2$；
- $\lambda_2$：给出 $16\mu\le2$，即 $\mu\le1/8$。

取最严者，**稳定条件为 $\mu\le1/8$**。

**数值验证。** 取 $\mu=0.2$、$\theta=\pi$：$\lambda_1=1-0.8=0.2$，$|\lambda_1|<1$；$\lambda_2=1-3.2=-2.2$，$|\lambda_2|=2.2>1$，不稳定。虽然第一个分量稳，第二个分量已经爆炸——耦合系统的稳定性由**最坏特征值**决定。

**与标量的关系。** 若把 $A$ 换成标量 $a$，条件退化为 $\mu a\le1/2$，正是 2.7 节的结论。增长矩阵方法只是把「每个特征值各自套用标量判据」这一步形式化了。

## 5. 易错点与反例

### 5.1 十二条易错点

**易错点 1：模态解漏掉 $\Delta x$。** 写成 $e^{i\omega j}$ 或 $e^{-i\omega j}$，正确应为 $e^{-i\omega j\Delta x}$。根因是把 $\omega$ 当成无量纲频率；实际上 $\omega$ 是空间波数，$x_j=j\Delta x$。漏掉 $\Delta x$ 后，相位 $\theta$ 的范围与最坏频率全部错位，条件会算成 $\mu\le$ 一个错误的常数。

**易错点 2：平移性质的符号写反。** 本课约定正变换核为 $e^{+i\omega x}$，故时域平移 $+h$ 给出 $e^{-i\omega h}$。若写成 $e^{+i\omega h}$，增长因子取复共轭，$|\lambda|$ 不变但中间步骤自相矛盾。考试中符号错误即使结论碰巧对，也会被扣过程分。

**易错点 3：增长因子分子分母写反。** 分子用旧层系数 $b$，分母用新层系数 $a$。若写反，得到的是 $1/\lambda$，稳定性判据完全颠倒（原本稳定的格式会被判成不稳定）。

**易错点 4：判 $|\lambda|\le1$ 时忘了「对一切 $\omega$ 成立」。** 典型错误是取 $\theta=0$ 得 $\lambda=1\le1$，就宣布稳定。必须取最坏频率（通常 $\theta=\pi$，$\sin^2=1$）。老师原话：「这个东西要对任意的 $\omega$ 成立，所以最大的话这个 $\sin^2$ 是可以到一的。」

**易错点 5：把 $\mu$ 与 $a\mu$ 混用。** $\mu=\dfrac{a\Delta t}{\Delta x^2}$，$\mu\le\dfrac12$ 等价于 $a\Delta t\le\dfrac{\Delta x^2}{2}$。老师口误处的「$a\mu\le1/2$」与「$4a\mu\le2$」是同一件事，但答题时必须写清楚自己用的是哪个量，不能一会儿 $\mu$ 一会儿 $a\mu$。

**易错点 6：忘了 $K$ 必须与 $\Delta t$ 无关。** 若允许 $K=K(\Delta t)$ 随 $\Delta t\to0$ 爆炸，任何格式都能「稳定」，定义就失去了意义。这是第一定理三个「任意」中最容易被忽略的一条。

**易错点 7：把 von Neumann 条件误用于「有界区域 $+$ 非周期边界条件」。** von Neumann 分析只适用于纯初值问题或周期边值问题。有界非周期边界会引入边界反射，此时增长因子条件只是必要条件，必须改用矩阵特征值方法或能量方法。

**易错点 8：只写「$C=0$ 时 $|\lambda|\le1$」，说不出 $C$ 与 $K$ 的对应。** 正确关系是 $K=e^{CT}$，$C=0\Rightarrow K=1$，对应「模不增」。讲不清这层对应，说明没理解两个定理是同一件事的两种写法。

**易错点 9：把 $|\lambda|\le1$ 当成「误差一定衰减」。** $|\lambda|=1$ 只是不放大，可以是中性振荡（如 FTCS 在 $\mu=1/2$、$\theta=\pi$ 时 $\lambda=-1$）。格式稳定不等于格式耗散；要衰减还需 $|\lambda|<1$（除 $\theta=0$ 外）。

**易错点 10：只检查低频 $\theta=0$。** 相容格式在 $\theta=0$ 处恒有 $\lambda=1$，检查它永远「通过」。真正的限制来自高频端 $\theta\approx\pi$，必须检查 $\sin^2(\theta/2)$ 的最大值。

**易错点 11：以为「无条件稳定」等于「可以取任意大的 $\Delta t$」。** 无条件稳定只保证误差不被放大，不保证截断误差小。$\Delta t$ 取太大时，格式虽然稳定，但数值解与真解相差甚远（精度差），甚至出现非物理振荡（如 CN 的高频 $\lambda\to-1$）。

**易错点 12：对非正规增长矩阵用谱半径代替范数。** 见 5.2 的反例：$\rho(G)\le1$ 不能推出 $\|G^n\|$ 有界。方程组、非对称系数、非均匀网格离散化都可能产生非正规矩阵，此时必须直接估计 $\|G^n\|$。

### 5.2 三个反例

**反例 1：$\lambda=-1$ 的中性振荡。** 取 FTCS、$\mu=1/2$、$\theta=\pi$，则 $\lambda=1-4\cdot\dfrac12\cdot1=-1$。此时 $|\lambda|=1$，格式在 von Neumann 意义下稳定（$K=1$），但误差不衰减，而是每步变号：$(-1)^n$。数值解会出现网格尺度的锯齿振荡，永远不消失。这说明「稳定」与「收敛到光滑解」之间还差一个「耗散性」。若 $\mu$ 稍大于 $1/2$，$\lambda=-1-\varepsilon$，$|\lambda|>1$，立刻指数增长。

**反例 2：中心差分对流格式无条件不稳定。** 4.6 节已算：$\lambda=1-i\nu\sin\theta$，$|\lambda|^2=1+\nu^2\sin^2\theta>1$。这是「对称格式更精确所以更好」这一直觉的反例：中心差分空间精度二阶，高于上风格式的一阶，但它没有数值耗散，对任何 $\Delta t>0$ 都不稳定。

**反例 3：谱半径 $\le1$ 但幂无界。** 取

$$
G=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad \rho(G)=1 .
$$

直接计算 $G^n=\begin{pmatrix}1&n\\0&1\end{pmatrix}$，故 $\|G^n\|_2\ge n\to\infty$。若某个向量格式的增长矩阵在某个 $\omega$ 处恰为这个 $G$，则尽管所有特征值都等于 $1$（满足 $|\lambda|\le1$），格式仍然不稳定。原因：$G$ 不可对角化，特征值 $1$ 对应一个 $2\times2$ 的 Jordan 块。这提醒我们：**增长矩阵的判据必须看 $\|G^n\|$，不能只看特征值**；只有当 $G$ 可对角化且特征向量矩阵条件数一致有界时，谱半径条件才充分。

## 6. 考点清单

### 6.1 课堂强调（老师明说或强烈暗示）

1. **必背：模态解** $u_j^n=\hat u^ne^{-i\omega j\Delta x}$。老师说「这个表达式你需要背的，但是其中波数是任意的」。
2. **必会：增长因子通式的推导流程**。老师说通式「大概率是记不得的，也不需要背它，你就重复刚才说那个流程就行了」。
3. **必考：显格式例题**，$\lambda=1-4\mu\sin^2\dfrac{\omega\Delta x}{2}$，$\mu\le\dfrac12$。这是课上唯一推到底的例题，且与矩阵（特征值）方法的结论互证。
4. **核心定理：$L^2$ 稳定 $\iff|\lambda|^n\le K$**。老师说「这个定理本身比较重要」。
5. **实用判据：von Neumann 条件** $|\lambda|\le1+C\Delta t$。老师说「这个是一个比较实用的」；以及 $C=0$ 的严格版 $|\lambda|\le1$。
6. **理论背景：保模延拓 $+$ Parseval 这条链**。老师花整整一节课铺陈，是「真实的理论背景」；问「为什么可以设单波」时必须用。
7. **会用优先**：老师说「刚才都是推导过程，但实际上最后的结论是你要会用好」——重心在会用判据，不在背证明。

### 6.2 复习推断（整理者根据题型判断）

1. **隐式格式对比题**：给出 BTCS 或 CN，要求求 $\lambda$ 并说明无条件稳定，再与显格式的条件稳定对比。这类题最能拉开差距，因为要正确处理分母。
2. **给定具体格式求 $\lambda$ 并判条件**：最可能的计算题形态，格式可能是 $\mu$、$\nu$ 或含参数的通用形式。
3. **证明题**：可能考「由 $|\lambda|^n\le K$ 推出 $|\lambda|\le1+C\Delta t$」（Bernoulli $+$ 取整），或反向的指数化估计。
4. **概念题**：为什么只能用于纯初值/周期问题；为什么只谈 $L^2$ 模；$C=0$ 的含义。
5. **增长矩阵题**：方程组情形求 $G(\omega)$ 与特征值，取最坏者。可能在期末综合题中出现。
6. **判断题**：「$|\lambda|\le1$ 对所有 $\omega$ 成立就一定稳定」——在标量常系数纯初值设定下对，但要注意 $|\lambda|=1$ 的中性情形与非正规系统的反例。

### 6.3 题型标签与答题模板

**题型标签**：增长因子计算题、稳定性条件推导题、充要条件证明题、格式对比题（显/隐）、概念辨析题、方程组增长矩阵题。

**答题模板（四步）。**

1. 写双层形式，读出 $a_s,b_s$；
2. 设 $u_j^n=\hat u^ne^{-i\omega j\Delta x}$，代入、约公因子；
3. 写出 $\lambda(\omega)$，化为实三角函数；
4. 令 $|\lambda|\le1$ 对一切 $\omega$ 成立，取最坏频率，给出对 $\Delta t,\Delta x$ 的限制。

**每步的得分点**：第 1 步看系数是否读全（尤其隐格式的 $a_{\pm1}$）；第 2 步看指数是否带 $\Delta x$；第 3 步看欧拉公式与半角公式；第 4 步看是否写了「对一切 $\omega$」并取到 $\sin^2=1$。

### 6.4 一页知识地图

| 环节 | 核心内容 | 适用条件 |
|---|---|---|
| 适用对象 | 纯初值问题或周期问题；只谈离散 $L^2$ 模稳定性 | 有界非周期边界不适用 |
| 保模延拓 | $\tilde u^n(x)=u_j^n$ 于 $[x_{j-1/2},x_{j+1/2})$，且 $\|\tilde u^n\|_{L^2}=\|u^n\|_{\ell^2_{\Delta x}}$ | 均匀网格 |
| 频域化 | 傅里叶变换 $+$ 平移性质 $+$ Parseval，得恒等式链 | $\tilde u^n\in L^2(\mathbb R)$ |
| 增长因子 | $\lambda(\omega)=\dfrac{\sum b_se^{-i\omega s\Delta x}}{\sum a_se^{-i\omega s\Delta x}}$，$\hat u^n=[\lambda]^n\hat u^0$ | 线性常系数、双层 |
| 核心定理 | $L^2$ 稳定 $\iff\exists K,\ |\lambda|^n\le K$（$\forall\omega,\forall n$） | $K$ 与 $\Delta t$ 无关 |
| 实用判据 | $|\lambda|\le1+C\Delta t$；$\lambda$ 不显含 $\Delta t$ 时取 $C=0$ 得 $|\lambda|\le1$ | 等价形式 |
| 典型例题 | 显格式 $\lambda=1-4\mu\sin^2\dfrac{\omega\Delta x}{2}$，稳定 $\iff\mu=\dfrac{a\Delta t}{\Delta x^2}\le\dfrac12$ | $a>0$，FTCS |

这张表可以当作考前最后一遍的提纲：从「适用对象」到「典型例题」，每一行都是一个可能独立成题的考点。

## 7. 三分钟自测

**题 1.** 用一句话说明：为什么可以假设数值解是单个简谐波？

**答案要点。** 任意 $L^2$ 函数可分解为简谐波的叠加（傅里叶积分/级数）；格式线性常系数，不同频率不耦合；每个频率的振幅只乘 $\lambda(\omega)$。只要所有 $|\lambda(\omega)|\le1$，整个叠加就不被放大。严格链条是「保模延拓 $+$ 傅里叶变换 $+$ Parseval」。

**题 2.** 写出双层格式的增长因子通式，并说明分子分母分别用哪一层系数。

**答案要点。** $\lambda(\omega)=\dfrac{\sum_{s=-l_1}^{r_1}b_se^{-i\omega s\Delta x}}{\sum_{s=-l_0}^{r_0}a_se^{-i\omega s\Delta x}}$；分子用旧层（$n$ 层）系数 $b$，分母用新层（$n+1$ 层）系数 $a$。

**题 3.** 对 $u_t=2u_{xx}$，$\Delta x=0.05$，显式 FTCS 格式的最大允许时间步长是多少？

**答案要点。** $\mu=\dfrac{2\Delta t}{0.05^2}=800\Delta t\le\dfrac12$，故 $\Delta t\le\dfrac{1}{1600}=6.25\times10^{-4}$。

**题 4.** 写出 BTCS 格式的增长因子，并说明为什么它无条件稳定。

**答案要点。** $\lambda=\dfrac{1}{1+4\mu\sin^2(\theta/2)}$；分母 $\ge1$，故 $0<\lambda\le1$ 对一切 $\mu>0$ 成立。

**题 5.** 对 CN 格式，取 $\mu=10$、$\theta=\pi$，求 $\lambda$。

**答案要点。** $\lambda=\dfrac{1-2\cdot10}{1+2\cdot10}=\dfrac{-19}{21}\approx-0.905$，$|\lambda|<1$，稳定但符号交替。

**题 6.** 在 von Neumann 条件的必要性证明中，$C$ 与 $K,T$ 的关系是什么？用了哪两个关键技巧？

**答案要点。** $C=\dfrac{2K}{T}$。关键技巧：取 $N=\lfloor T/\Delta t\rfloor$ 把 $n$ 次方降为一次方；用 Bernoulli 不等式 $(1+K/N)^N\ge1+K$ 把 $K^{1/N}$ 线性化。

**题 7.** 判断：「只要 $|\lambda(\omega)|\le1$ 对一切 $\omega$ 成立，格式就一定稳定。」这句话在什么条件下对？什么条件下错？

**答案要点。** 在标量、线性常系数、纯初值/周期问题下对（取 $K=1$，属严格 von Neumann 条件）。但对非正规增长矩阵可能错（谱半径 $\le1$ 不保证 $\|G^n\|$ 有界）；对多层格式需先化一阶系统；对有界非周期边界，von Neumann 条件只是必要条件。

**题 8.** 上风格式 $u_t+au_x=0$（$a>0$）取 $\nu=0.8$、$\theta=\pi/2$，求 $|\lambda|$。

**答案要点。** $\lambda=(1-\nu)+\nu e^{-i\theta}=0.2-0.8i$，$|\lambda|=\sqrt{0.04+0.64}=\sqrt{0.68}\approx0.825<1$，稳定（$\nu\le1$）。

<!-- 关键词：von Neumann 分析、傅里叶方法、Fourier method、放大因子、增长因子、amplification factor、增长矩阵、growth matrix、L2 模稳定性、分片常值延拓、Parseval 恒等式、模态解、normal mode、CFL 条件、Courant 数、显格式、隐格式、无条件稳定、FTCS、BTCS、Crank-Nicolson、上风格式、upwind、中心差分、谱半径、一致有界、稳定性判据、波数、周期边值问题、纯初值问题 -->






