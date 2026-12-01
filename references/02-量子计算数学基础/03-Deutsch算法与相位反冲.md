# 第 3 章 Deutsch 算法与相位反冲

> 适用课程：量子计算的数学基础与科学计算 ｜ 对应：量子计算的数学基础与科学计算_第3次课 ｜ 关键词：Deutsch 算法、相位反冲、phase kickback、Hadamard 干涉、Deutsch–Jozsa、常值函数、平衡函数、查询复杂度、Grover 搜索、振幅放大

## 0. 本章地图

这是整门课遇到的第一个真正的量子算法。它要解决的问题小得可怜：给定一个把 1 位映成 1 位的黑箱函数 $f:\{0,1\}\to\{0,1\}$，只允许调用黑箱，判断 $f(0)$ 与 $f(1)$ 是否相等。经典做法必须问两次，量子做法只问一次，而且答案的成功概率是 1。把这件小事拆开，里面正好是量子计算的三个核心零件：用 Hadamard 门制备均匀叠加（一次「同时问」所有输入）、用相位反冲（phase kickback）把读不出来的函数值搬进相位、再用一次 Hadamard 干涉把相位差翻译成可测量的振幅差。

本章后半段补两块内容。第一块是「复杂度到底在数什么」：门复杂度、线路深度、查询复杂度是三个不同的账本，$O,\Theta,\Omega$ 是三种不同的比较方式，报复杂度之前必须说清楚数的是哪一个。第二块是把「判定两个函数值是否相同」升级成「从 $N$ 个候选里挑出唯一目标」，即 Grover 搜索；它的几何本质是两次反射的复合等于一个旋转，$\sqrt N$ 加速、最优迭代次数以及「迭代过头反而变差」这三件事都落在同一张图上。

贯穿全章的技术路线只有一条：**制备叠加 → 把答案编码进相位 → 用干涉把相位变成振幅 → 测量**。Deutsch 算法是这条路线「一个回合」的版本，干涉一次就结束、成功率 1；Grover 是「反复回合」的版本，每个回合把目标振幅抬高一点，但必须精确控制回合数。

本章自包含：读完应当能独立写出相位反冲的完整推导、独立画出 Deutsch 线路并算出末态、独立数出一条线路的门数与深度。

### 0.1 本章覆盖的讲义小节

讲义《Deutsch 与 Grover 导论》的全部小节与本章的对应关系如下（小节标题在正文中都能找到同名或近名的 `###` 标题）：

- 讲义 §1.1 问题的提法：只问「是否相同」，不问「到底是哪一个」 → 本章 §1.1；
- 讲义 §1.2 制备均匀叠加态 → 本章 §1.2；
- 讲义 §1.3 张量积记号与基矢排布 → 本章 §1.3；
- 讲义 §1.4 量子查询 $U_f$ 的定义与酉性（含 §1.4.1 酉性、§1.4.2 三个具体例子）→ 本章 §1.4、§2.1、§2.2；
- 讲义 §1.5 相位反冲：把函数值搬到相位上 → 本章 §1.5、§2.3；
- 讲义 §1.6 Deutsch 线路的完整推导 → 本章 §2.4、§3.1；
- 讲义 §1.7 单比特与叠加态两种视角 → 本章 §1.7、§2.4；
- 讲义 §1.8 推广：Deutsch–Jozsa 算法（含 §1.8.1 关键引理、§1.8.2 线路与四步推导）→ 本章 §1.8、§2.5、§2.6、§3.2；
- 讲义 §2.1–§2.6 量子算法的复杂度（规模、门复杂度、线路深度、查询复杂度、渐进记号、成功率约定）→ 本章 §1.9–§1.14、§2.7、§3.4；
- 讲义 §3.1–§3.6 Grover 搜索（问题提法、oracle、第二次反射、几何图像、成功率与最优次数、$N=4$ 算例）→ 本章 §1.15–§1.17、§2.8–§2.10、§3.3、§4.5、§4.6；
- 讲义 §4 全课串联（含 §4.3 易错点、§4.4 课后练习）→ 本章 §0.2、§5、§6；

### 0.2 全课主线：叠加 → 相位编码 → 干涉 → 测量

把整章压缩成一条链：

$$
f \text{ 是黑箱}
\;\xrightarrow[\text{一次 Hadamard}]{H^{\otimes n}|0\rangle^{\otimes n}}
\;\frac{1}{\sqrt N}\sum_{x}|x\rangle
\;\xrightarrow[\text{一次查询}]{U_f}
\;\sum_{x}(-1)^{f(x)}a_x|x\rangle
\;\xrightarrow[\text{再干涉}]{H^{\otimes n}}
\;\text{可测的振幅差}.
$$

Deutsch 问题取 $n=1$：相位反冲给出相对相位 $(-1)^b$，第二次 Hadamard 把它变成 $|b\rangle$，测量一次即得 $b=f(0)\oplus f(1)$。Grover 问题取一般的 $n$：标记算子把目标分量翻号，扩散算子关于平均值做镜像，一次迭代等价于把状态在二维平面里旋转 $2\alpha$，转约 $\frac{\pi}{4}\sqrt N$ 次后目标振幅接近 1。

一句话概括：量子算法不是「并行地读出所有答案」，而是「让错误答案的振幅相互抵消、正确答案的振幅相互加强」。理解这一点，后面所有公式都只是这句话的具体写法。

### 0.3 符号约定（讲义附录 A 的整理）

本章统一使用下列记号，后文不再逐个解释：

- $|x\rangle$、$\langle x|$：计算基（computational basis）的列向量与其共轭转置；$\langle x'|x\rangle=\delta_{x'x}$。
- $|\pm\rangle=\frac{1}{\sqrt2}(|0\rangle\pm|1\rangle)$：Hadamard 基向量，$|+\rangle$ 与 $|-\rangle$。
- $H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$：Hadamard 门。
- $N=2^n$：问题规模（候选标签总数）；$n=\log_2 N$：量子比特数。
- $U_f$：查询算子（query operator / oracle），$|x\rangle|y\rangle\mapsto|x\rangle|y\oplus f(x)\rangle$。
- $\oplus$：模 2 加法（addition modulo 2），即异或。
- $C_f$：黑箱 $U_f$ 内部所需的基本门个数；$d_f$：黑箱内部的线路深度。
- $|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt N}\sum_x|x\rangle$：均匀叠加态。
- $|r\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\neq\omega}|x\rangle$：除目标外所有分量的归一化叠加（「垃圾态」）。
- $\omega$：Grover 问题中唯一满足 $f(\omega)=1$ 的目标标签。
- $O_\omega=I-2|\omega\rangle\langle\omega|$：标记算子；$D=2|s\rangle\langle s|-I$：扩散算子；$G=DO_\omega$：一次 Grover 迭代。
- $\alpha$：初态 $|s\rangle$ 与 $|r\rangle$ 的夹角，满足 $\sin\alpha=1/\sqrt N$。
- $P_k$：迭代 $k$ 次后测到 $\omega$ 的概率，$P_k=\sin^2\!\big((2k+1)\alpha\big)$。
- $x\cdot y=\sum_{j=1}^{n}x_jy_j \pmod 2$：两个比特串的模 2 内积。

**基矢排布约定**：多比特基矢按「第一个比特在前、最后一个比特在后」书写，例如 $|x\rangle|y\rangle=|xy\rangle$。$n=1$（即两个比特）时基矢顺序固定为 $|00\rangle,|01\rangle,|10\rangle,|11\rangle$。本章所有 $4\times4$ 矩阵都按这个顺序排列。

## 1. 核心概念

### 1.1 问题的提法：只问「是否相同」，不问「到底是哪一个」

**人话解释**：两个盒子里分别装着苹果或梨，你只需要判断两只盒子装的是不是同一种水果，不必报出每只盒子里到底是什么。这个「少问一点」的设计不是偷懒，而是量子优势的来源——答案只有一个比特，量子力学恰好擅长用一次操作把这个比特直接吐出来。

**严格定义**：设 $f:\{0,1\}\to\{0,1\}$ 是布尔函数（Boolean function），$f(0),f(1)\in\{0,1\}$。它一共有 $2^2=4$ 种可能的真值表：
$$(f(0),f(1))\in\{(0,0),(0,1),(1,0),(1,1)\}.$$
要判定的是
$$b:=f(0)\oplus f(1)\in\{0,1\},$$
其中 $b=0$ 表示 $f(0)=f(1)$（两值相同），$b=1$ 表示 $f(0)\neq f(1)$（两值不同）。注意 $b$ 恰好是「$f$ 是否为常值函数」的指示比特：$b=0$ 当且仅当 $f$ 常值。

**定义 1.1（Deutsch 问题的判定目标）**：给定黑箱 $U_f$（其行为由定义 1.3 给出），构造一个量子线路，使测量结果为 $b=f(0)\oplus f(1)$ 且成功概率为 1（确定性判定），并使 $U_f$ 的查询次数尽可能少。

**为什么经典必须问两次**：一次经典调用只能喂进一个输入，返回一对 $(x,f(x))$。要在最坏情形下确定 $b$，两次是必要的。严格的论证是「对手法」：假设只查了一次，比如查 $x=0$ 得到 $f(0)=0$。此时 $f\equiv0$（$b=0$）与「$f(0)=0,f(1)=1$」（$b=1$）都与这次查询的结果完全一致，算法无法区分，故必错。查 $x=1$ 或得到 $f(0)=1$ 的情形同理。所以经典确定性查询次数的下界是 2，而两次也确实够用：问 $f(0)$、再问 $f(1)$，自己异或。

**最小例子**：$f(0)=0,f(1)=1$。查一次 $x=0$ 得 $0$，仍可能是 $f\equiv0$，无法判定；查两次才能算出 $b=0\oplus1=1$。

**常见误解一**：以为量子算法「一次查询读出了 $f(0)$ 和 $f(1)$ 两个值」。不是。量子线路从头到尾没有读出任何一个单独的 $f(x)$；它只输出它们的异或 $b$。测量之后 $f(0)$ 与 $f(1)$ 各自仍然未知。这正是「只问是否相同」的好处：问题只要一个比特，量子线路就只给一个比特。

**常见误解二**：以为「一次查询」指的是 Hadamard 门只作用一次。查询次数只数调用黑箱 $U_f$ 的次数，Hadamard 门不计入查询（它们计入门复杂度，见 §1.10）。

### 1.2 制备均匀叠加态

**人话解释**：Hadamard 门把「确定的 0 或 1」变成「等概率的叠加」。对 $n$ 个比特各打一次 Hadamard，就得到全部 $2^n$ 个输入标签的等权叠加，相当于「同时打开所有盒子」。

**严格定义**：Hadamard 门
$$H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$$
满足
$$H|0\rangle=\frac{|0\rangle+|1\rangle}{\sqrt2}=:|+\rangle,\qquad H|1\rangle=\frac{|0\rangle-|1\rangle}{\sqrt2}=:|-\rangle.$$
它还是自逆的：$H^2=I$，于是立刻有反向关系
$$H|+\rangle=|0\rangle,\qquad H|-\rangle=|1\rangle.$$
这四条式子在本章反复使用：第一次 Hadamard 把「确定」变成「叠加」，第二次 Hadamard 把「叠加」还原成「确定」。注意 $H|+\rangle=|0\rangle$ 与 $H|-\rangle=|1\rangle$ 说明「第二次 Hadamard 的作用是把相位差翻译成 $0/1$ 标签」，这是 Deutsch 算法读出答案的关键。

**命题 1.2（$n$ 个 Hadamard 张量积造出均匀叠加）**：设 $H^{\otimes n}$ 作用在 $|0\rangle^{\otimes n}$ 上，则
$$H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt{2^n}}\sum_{x=0}^{2^n-1}|x\rangle=\frac{1}{\sqrt N}\sum_{x=0}^{N-1}|x\rangle,\qquad N=2^n.$$

**推导（先两比特，再推广）**：
第一步，单比特：$H|0\rangle=\frac{1}{\sqrt2}(|0\rangle+|1\rangle)$。
第二步，两比特：利用张量积的双线性，
$$H|0\rangle\otimes H|0\rangle=\frac{1}{2}\big(|0\rangle+|1\rangle\big)\otimes\big(|0\rangle+|1\rangle\big)=\frac12\big(|00\rangle+|01\rangle+|10\rangle+|11\rangle\big).$$
这里不能把 $|00\rangle+|01\rangle$ 简写成 $|0\rangle$：正确写法是 $|0\rangle\otimes(|0\rangle+|1\rangle)$，张量积两个因子的位置必须同时列出。
第三步，$n$ 个比特：把 $n$ 个因子相乘，
$$\bigotimes_{j=1}^{n}\frac{1}{\sqrt2}\big(|0\rangle+|1\rangle\big)=\frac{1}{2^{n/2}}\sum_{x\in\{0,1\}^n}|x\rangle.$$
而 $\{0,1\}^n$ 与整数 $0,1,\dots,2^n-1$ 通过二进制表示一一对应，故求和可写成 $\sum_{x=0}^{N-1}|x\rangle$，系数为 $1/\sqrt N$。$\square$

**测量时的概率**：对 $H^{\otimes n}|0\rangle^{\otimes n}$ 直接测量，读到每个 $x$ 的概率都是 $\left|1/\sqrt N\right|^2=1/N$，完全均匀。

**规模的含义**：$N=2^n$ 等价于 $n=\log_2 N$。例如 $N=2^{20}\approx10^6$ 时只需 $n=20$ 个量子比特。「量子比特数是问题规模的对数」正是量子算法能做到指数加速的结构性原因：线路的物理资源按 $\log N$ 增长，而经典枚举按 $N$ 增长。

**常见误解**：以为 $H^{\otimes n}|0\rangle^{\otimes n}$ 是纠缠态。它不是——它是 $n$ 个单比特态 $|+\rangle$ 的张量积，是直积态（product state），没有纠缠。叠加（superposition）与纠缠（entanglement）是两件事：前者说的是「一个比特同时处于 0 和 1」，后者说的是「多个比特之间不能写成直积」。本讲的算法只用到叠加与干涉，不依赖纠缠。

### 1.3 张量积记号与基矢排布

**人话解释**：张量积就是「把两个量子系统拼成一个复合系统」。拼的时候每个比特的位置都要保留，不能合并。

**严格定义**：设 $|a\rangle\in\mathbb{C}^2$，$|b\rangle\in\mathbb{C}^2$，则
$$|a\rangle\otimes|b\rangle=|a\rangle|b\rangle=\big(a_0|0\rangle+a_1|1\rangle\big)\otimes\big(b_0|0\rangle+b_1|1\rangle\big)=\sum_{i,j\in\{0,1\}}a_ib_j\,|i\rangle\otimes|j\rangle,$$
其中 $|i\rangle\otimes|j\rangle$ 简记为 $|ij\rangle$。内积满足可分离性
$$\big(\langle a|\otimes\langle b|\big)\big(|c\rangle\otimes|d\rangle\big)=\langle a|c\rangle\,\langle b|d\rangle.$$
这条性质在验证 $U_f$ 的酉性时是唯一用到的代数工具（见 §2.1）。

**两条使用纪律**：
1. 不要把两个因子合并。$|0\rangle\otimes|0\rangle+|0\rangle\otimes|1\rangle=|0\rangle\otimes(|0\rangle+|1\rangle)$，而不是 $|0\rangle$；基矢的每个位置都要显式写出。
2. 线性性可以逐项拆开。因为量子演化是线性的，作用在叠加态上就是逐项作用再相加，这是后面「逐分支讨论」的合法性依据。

**最小例子（$n=1$ 时的 $4\times1$ 基矢排布）**：取顺序 $|00\rangle,|01\rangle,|10\rangle,|11\rangle$，则
$$|00\rangle=\begin{pmatrix}1\\0\\0\\0\end{pmatrix},\quad|01\rangle=\begin{pmatrix}0\\1\\0\\0\end{pmatrix},\quad|10\rangle=\begin{pmatrix}0\\0\\1\\0\end{pmatrix},\quad|11\rangle=\begin{pmatrix}0\\0\\0\\1\end{pmatrix}.$$
它们构成 $\mathbb{C}^4$ 的一组标准正交基，任意两两内积为 $\delta$。要算出 $U_f$ 的 $4\times4$ 矩阵，只需看它把这四个基矢分别送到哪里，再把结果按列排起来。

**常见误解**：把 $|01\rangle$ 读成「第 0 个比特是 1」。按本章约定，$|01\rangle$ 的第一个符号是第一个比特（高位），所以它是「第一个比特 0、第二个比特 1」。矩阵元顺序一旦搞反，$U_f$ 的矩阵会整体错位，但物理结论不变——只是必须全章统一。

### 1.4 量子查询：$U_f$ 的定义

**人话解释**：黑箱 $f$ 不能直接「读」，只能「问」。量子查询算子 $U_f$ 的做法是：把输入 $x$ 原样保留，把输出写进第二个比特（辅助比特，ancilla qubit）的方式不是覆盖，而是模 2 加上去。这样整个操作可逆，才可能是合法的量子操作。

**定义 1.3（查询算子 $U_f$）**：对 $f:\{0,1\}^n\to\{0,1\}$，定义
$$U_f:|x\rangle|y\rangle\longmapsto|x\rangle|y\oplus f(x)\rangle,\qquad x\in\{0,1\}^n,\ y\in\{0,1\}.$$
其中 $\oplus$ 是模 2 加法。它的关键结构是第一寄存器原样保留、第二寄存器做模 2 加法，于是立刻得到两个特例：
$$U_f|x\rangle|0\rangle=|x\rangle|f(x)\rangle,\qquad U_f|x\rangle|1\rangle=|x\rangle|1\oplus f(x)\rangle.$$
第一个式子说明 $U_f$ 能把函数值算到辅助比特上；第二个式子说明当辅助比特是 $|1\rangle$ 时，$f(x)=1$ 会把 $|1\rangle$ 翻成 $|0\rangle$、$f(x)=0$ 则不动——这正是相位反冲的伏笔。

**为什么必须是 $|y\oplus f(x)\rangle$，而不是 $|x\rangle|f(x)\rangle$**：后者在 $f$ 不是单射时不可逆。例如 $f(0)=f(1)=0$，两个不同的输入 $|0\rangle|0\rangle$ 与 $|1\rangle|0\rangle$ 会被送到同一个输出 $|0\rangle|0\rangle$，信息被擦除，映射不是双射，因而不是酉算子。量子力学只允许酉演化，所以必须把答案「异或」进一个已有的比特，让旧值和新值都能从结果中恢复：再作用一次 $U_f$ 就回到原处（见 §2.2 的自逆性）。

**黑箱模型（oracle model）**：$U_f$ 的内部实现被当作免费的假设，线路只负责调用它。这样做的原因很实际——本课程从不要求构造 $U_f$ 的线路，只要求会按定义做代数推导、会读线路图，并只统计调用次数（查询复杂度，见 §1.12）。

**最小例子**：$n=1$、$f(x)=x$。则 $U_f|x\rangle|y\rangle=|x\rangle|y\oplus x\rangle$，这正是受控非门 CNOT：控制位为 $x$，目标位在 $x=1$ 时翻转。

**常见误解**：以为 $U_f$ 会「算出 $f(x)$ 并存起来」。它不存储、不覆盖，只是把 $f(x)$ 异或进辅助比特；辅助比特原来的值会影响结果。也正因如此，只有当辅助比特被准备成特定状态（如 $|-\rangle$）时，$f(x)$ 才会以干净的相位形式出现。

### 1.5 相位反冲：把函数值搬到相位上

**人话解释**：本来 $f(x)$ 是一个 0/1 比特，藏在第二个寄存器的标号里，读出来就要测量、测量就会破坏叠加。相位反冲（phase kickback）的妙处是：把辅助比特准备成 $|-\rangle$，于是 $U_f$ 不改变任何基矢，只在第一个寄存器的分量前面乘一个符号 $(-1)^{f(x)}$。函数值从「标签信息」变成了「相位信息」。

**定理（相位反冲，完整证明见 §2.3）**：对任意 $x\in\{0,1\}^n$，
$$U_f\big(|x\rangle\otimes|-\rangle\big)=(-1)^{f(x)}|x\rangle\otimes|-\rangle.$$
即 $|x\rangle$ 与 $|-\rangle$ 的形式完全不变，但整体多出一个相位因子 $(-1)^{f(x)}$。

**为什么会这样（一句话直觉）**：$|-\rangle$ 是 Pauli $X$ 门的本征向量，本征值为 $-1$：$X|-\rangle=-|-\rangle$。而「在第二寄存器上加 $f(x)$」在 $f(x)=1$ 时正好就是作用一次 $X$。于是 $f(x)=1$ 时态被乘 $-1$，$f(x)=0$ 时不动，合起来就是 $(-1)^{f(x)}$。

**最小例子**：取 $f(0)=1$，则
$$U_f|0\rangle|-\rangle=U_f\frac{|0\rangle|0\rangle-|0\rangle|1\rangle}{\sqrt2}=\frac{|0\rangle|1\rangle-|0\rangle|0\rangle}{\sqrt2}=-\frac{|0\rangle|0\rangle-|0\rangle|1\rangle}{\sqrt2}=-|0\rangle|-\rangle.$$
第一个寄存器仍是 $|0\rangle$，辅助比特仍是 $|-\rangle$，只是整体多了负号。负号的位置在第一个寄存器的 $|0\rangle$ 分量上，这一点在叠加态中会变成可观测的相对相位。

**命名**：相位从「目标寄存器」反向弹回「控制寄存器」，所以叫 kickback（反冲）。它不是近似，也不是只在特殊 $f$ 下成立——对任意布尔函数、任意 $x$ 都精确成立。

**常见误解**：以为相位反冲之后辅助比特「变成了 $|f(x)\rangle$」。没有。辅助比特自始至终是 $|-\rangle$，从未改变；改变的是整个态的相位。也正因为辅助比特没变，它最后可以被丢弃，不携带任何答案。

### 1.6 整体相位与相对相位：本章最容易被扣分的地方

**人话解释**：把一个态整体乘上 $-1$，物理上什么都没变；但若态的两个分支一个乘 $+1$、另一个乘 $-1$，那就变了——这个「分支之间的符号差」就是相对相位，是可以被干涉放大、最终被测到的。

**严格区分**：
- **整体相位（global phase）**：$|\psi\rangle$ 与 $e^{i\gamma}|\psi\rangle$（$\gamma$ 为实数）描述同一个物理态。任何测量得到的结果分布完全相同，因为概率只依赖振幅的模平方，而整体因子模长为 1。特别地，$|\psi\rangle$ 与 $-|\psi\rangle$ 不可区分。
- **相对相位（relative phase）**：$\frac{1}{\sqrt2}(|0\rangle+e^{i\varphi}|1\rangle)$ 中的 $\varphi$ 不是整体因子，它改变两个分支的相对符号，直接影响干涉结果。$\varphi=0$ 时该态是 $|+\rangle$，再过一个 $H$ 得到 $|0\rangle$；$\varphi=\pi$ 时该态是 $|-\rangle$，再过 $H$ 得到 $|1\rangle$。同一个 Hadamard，输出完全不同。

**在 Deutsch 线路里谁是谁**：推导中会出现
$$|\psi_2\rangle=\frac{(-1)^{f(0)}}{\sqrt2}\Big(|0\rangle+(-1)^{b}|1\rangle\Big)\otimes|-\rangle,\qquad b=f(0)\oplus f(1).$$
这里 $(-1)^{f(0)}$ 是整体相位，可以丢掉；$(-1)^b$ 是两个分支之间的相对相位，携带全部答案。丢掉前者不影响任何测量；丢掉后者等于把答案扔了。

**判别口诀**：问自己这个负号是「整个态」的还是「某几个分量相对另几个分量」的。前者可以扔，后者是全部信息所在。

**常见误解**：「相位不可观测，所以相位反冲没用。」恰恰相反——单个相位确实不可观测，但相对相位可以通过干涉转成振幅差，振幅差转成概率差，概率差是可测的。量子算法的全部「读取」动作，做的都是这个转换。

### 1.7 单比特与叠加态两种视角

**人话解释**：前面是对单个 $|x\rangle$ 逐分支算的；因为量子演化是线性的，也可以直接把 $U_f$ 作用在整个叠加态上，一次算完。两种视角结果完全一致，前者适合初学，后者揭示「一次查询编码全部函数值」的真正含义。

**叠加态视角**：设第一寄存器处于任意叠加态 $\sum_x a_x|x\rangle$，则
$$U_f\Big(\sum_x a_x|x\rangle\Big)|y\rangle=\sum_x a_x|x\rangle|y\oplus f(x)\rangle.$$
取 $|y\rangle=|-\rangle$，由相位反冲逐项作用，
$$U_f\Big(\sum_x a_x|x\rangle\Big)|-\rangle=\sum_x (-1)^{f(x)}a_x|x\rangle|-\rangle.$$
也就是说：**一次查询，把所有 $f(x)$ 同时搬到了对应分量的符号上**。

**这句话的准确含义**：不是「并行地读出每个 $f(x)$」——读出仍然需要测量，而测量只能得到一个 $x$，且会破坏叠加。真正发生的是「并行地把每个 $f(x)$ 编码进相位」。这些相位本身不可见，必须靠后续的干涉（第二次 Hadamard）才能变成振幅差。这也解释了为什么 Deutsch 只问一个全局比特：它只需要所有相位在某个输出分量上求和的结果，不需要逐个分辨。

**最小例子**：$n=2$，$a_x=1/2$，$f(0)=f(2)=0$，$f(1)=f(3)=1$。则 $U_f$ 之后第一寄存器变为 $\frac12(|0\rangle-|1\rangle+|2\rangle-|3\rangle)$，四个分量的符号就是 $(-1)^{f(x)}$。此时直接测量，四个结果的概率仍是 $1/4$，什么也读不出；必须再做干涉。

**这是 Grover 的出发点**：Grover 的每一次迭代，都是先做一次这样的「相位编码」，再用扩散算子把相位差转成振幅差。区别只在于 Deutsch 只做一轮，Grover 做多轮。

**常见误解**：把「同时打开所有盒子」理解成「一次看到所有盒子里的东西」。正确的理解是「一次把所有盒子里的东西写进同一个波函数的相位里」，看到仍然要靠最后的干涉和测量。

### 1.8 推广：Deutsch–Jozsa 算法（$n$ 比特判常值／平衡）

**人话解释**：Deutsch 算法只处理 1 个比特的输入。把输入换成 $n$ 个比特，问题就变成：承诺 $f$ 要么是常值函数、要么是平衡函数，判断它到底是哪一类。经典算法最坏要问 $2^{n-1}+1$ 次，量子算法仍然只问 1 次——这是本章唯一一个相对经典有指数级优势的算法。

**定义 1.10（常值函数与平衡函数）**：设 $f:\{0,1\}^n\to\{0,1\}$，$N=2^n$。称 $f$ 是
- **常值（constant）**：$f(x)\equiv c$ 对一切 $x$ 成立（$c\in\{0,1\}$）；
- **平衡（balanced）**：$\#\{x:f(x)=1\}=\dfrac{N}{2}$，即恰有一半输入取 1、一半取 0。

**问题（promise problem）**：承诺 $f$ 必属这两类之一，判断它到底是哪一类。这里的「承诺」是问题的一部分：算法只对满足承诺的实例负责。若 $f$ 既非常值又非平衡（例如 4 个输入里 1 个取 1），问题没有定义，任何答案都不算错。

**为什么经典需要 $2^{n-1}+1$ 次**：经典确定性算法只能逐点查询。最坏情形是：查了 $2^{n-1}$ 个点，结果全是 0。此时若剩下的 $2^{n-1}$ 个点也全是 0，$f$ 是常值 0；若剩下的全是 1，$f$ 是平衡函数。两种可能都与已查结果一致，无法判定。所以必须再查一个点，共 $2^{n-1}+1$ 次。这个数关于 $n$ 是指数级的。

**量子为什么 1 次就够（结论，推导见 §2.6）**：一次 $H^{\otimes n}$ 制备叠加、一次 $U_f$ 相位反冲、再一次 $H^{\otimes n}$ 干涉，最后测第一寄存器。若 $f$ 常值，必定测得 $|0\rangle^{\otimes n}$；若 $f$ 平衡，测得 $|0\rangle^{\otimes n}$ 的概率精确为 0。判定是确定性的，查询次数为 1。

**最小例子**：$n=2$，$f(x_1x_2)=x_1$。真值表为 $f(00)=0,f(01)=0,f(10)=1,f(11)=1$，一半 0 一半 1，是平衡函数。量子线路最后必不测得 $|00\rangle$，完整手算见 §4.4。

**常见误解一**：以为平衡函数必须是「前一半 0、后一半 1」。不是。平衡只要求 0 与 1 各占一半，排列任意；$f(x_1x_2)=x_1\oplus x_2$、$f=$ 任意一个非零线性函数都是平衡的。

**常见误解二**：把「承诺」当成可以省略的客气话。没有承诺，$f$ 既非常值又非平衡时，「$f$ 是常值还是平衡」这个问题本身无意义；Grover 的「唯一解」假设同理（见 §1.15）。

### 1.9 问题规模 $N$ 与量子比特数 $n=\log N$

**人话解释**：比较算法之前先要说清「规模」用哪个字母数。量子算法有两套规模：候选总数 $N$，和量子比特数 $n$。二者的关系是对数关系，这正是「指数加速」这句话的全部内容。

**定义 2.1（规模与比特数）**：记 $N$ 为问题规模，对查询问题它就是候选标签的总数，也就是函数 $f$ 的定义域大小：
$$N=\left|\{0,1\}^n\right|=2^n.$$
量子线路需要的量子比特数是
$$n=\log_2 N.$$
例如 $N=1024=2^{10}$，则 $n=10$ 个量子比特。

**这个关系为什么是加速的源头**：问题规模从 $2$ 涨到 $2^{10}$ 时，量子侧的资源只从 1 个比特涨到 10 个比特。说「某量子算法相对经典有指数加速」，准确的意思是：它的复杂度作为 $n$ 的函数是多项式（$\operatorname{poly}(n)$），而作为 $N$ 的函数是 $\log N$ 或 $\operatorname{poly}\log N$。反过来，任何关于 $N$ 是多项式的算法，关于 $n$ 就是指数级的。

**记号纪律**：本章统一 $N$（大写）表示问题规模、候选总数；$n$（小写）表示量子比特数、$n=\log_2 N$。凡出现 $\operatorname{poly}(n)$，都是「关于 $n$ 是多项式」。把两者混用，是复杂度陈述出错的最常见原因。

**常见误解**：说「Grover 有指数加速」。Grover 对 $N$ 是平方加速（$N\to\sqrt N$），对 $n$ 只是从 $2^n$ 降到 $2^{n/2}$，仍是指数级。只有 Deutsch–Jozsa 这类「1 次查询」的算法，对 $n$ 才是常数、对 $N$ 才是指数级优势。

### 1.10 第一种：门的复杂度

**人话解释**：门复杂度就是「数小方块」——线路图里画了多少个基本门。它反映总工作量，但依赖线路的具体实现。

**定义 2.2（门复杂度）**：门复杂度是线路中所执行的基本门（elementary gate）的个数。基本门指：$X$ 门（翻转门）、$H$ 门、$Z$ 门，以及各种容易在实验上制备的旋转门等。

对一个包含 3 个 Hadamard 门和一个黑箱 $U_f$ 的线路，如果黑箱内部需要 $C_f$ 个基本门，那么整条线路的门复杂度为
$$C_{\text{total}}=C_f+3.$$
这就是「数小方块」的做法：数量子线路图里的基本门个数，就是算这个量。

**更细的划分（单比特门与双比特门）**：实际研究里会把门复杂度拆成 $\#\{\text{单比特门}\}$ 与 $\#\{\text{双比特门}\}$：
- 单比特门：$X,Y,Z$、$H$，以及绕某轴转角的旋转门 $R_x(\theta),R_y(\theta),R_z(\theta)$。
- 双比特门：CNOT（受控非）、受控旋转 $C\text{-}R$、受控 $U_f$。

**黑点与白点**：电路图里实心黑点表示「控制位为 1 时执行下方运算」；空心白点表示「控制位为 0 时执行下方运算、为 1 时什么都不做」，即极性与黑点相反。若方框里写 $U$，则整体是受控 $U$：控制位为 1 时施加 $U$，为 0 时施加 $I$。

**常见误解**：把「门的个数」与「线路的层数」混为一谈。三个并排的 Hadamard 门是 3 个门、但只算 1 层，见 §1.11。

### 1.11 第二种：线路深度

**人话解释**：线路从左到右表示时间推进。能同时并行执行的门算同一层。线路深度就是「这个态需要保持相干多少步」。

**定义 2.3（线路深度）**：把能同时并行执行的门归为一层，层数就是线路深度：
$$\text{depth}=\#\{\text{层}\}.$$
所以三个并排的 Hadamard 门算一层，深度贡献是 1 而不是 3。这是它和门复杂度最关键的区别：门复杂度数「总共做了多少件事」，深度数「最长的一条依赖链有多长」。

**为什么线路深度比门数更要紧**：当前量子计算机无法长时间保持相干。一个量子态能「活着」的时间有限（退相干，decoherence），而线路深度直接对应「这个态需要活多久」。工程上的取舍是：
$$\text{用空间换时间：增加辅助比特，换取更浅的线路。}$$
IBM 一类平台已经宣称拥有上千个量子比特，辅助比特并不算稀缺；真正稀缺的是相干时间。因此线路深度是评价量子算法好坏的核心指标之一。

**最小例子**：Deutsch 线路中，初态后两个 Hadamard 门作用在不同比特上，可以并行，算 1 层；$U_f$ 内部深度为 $d_f$；最后一个 Hadamard 算 1 层。于是整条线路深度为 $1+d_f+1=d_f+2$，而门数是 $2+C_f+1=C_f+3$。两者相差的正是「并行」省下来的部分。

**常见误解**：以为深度一定小于门数。不一定。完全串行的线路，深度等于门数；并行的线路深度才小于门数。深度永远不会大于门数（每层至少一个门），但可以等于。

### 1.12 第三种：查询复杂度（本课程的主指标）

**人话解释**：查询复杂度只数「调用黑箱 $U_f$ 几次」，不关心线路里有多少 Hadamard、也不关心 $U_f$ 内部怎么实现。它是最简单、最不依赖构造的指标，也是本课程使用的主指标。

**定义 2.4（查询复杂度）**：查询复杂度（query complexity）$=$ 线路中调用黑箱（oracle）$U_f$ 的次数，调用一次记一次。

**老师说这门课最关注查询复杂度的三条理由**：
1. 它最简单：只需要数「用了几次 $U_f$」，不需要写出 $U_f$ 的矩阵，也不需要画出 $U_f$ 的内部线路。
2. 它不依赖线路构造：本课程从未要求构造 $U_f$ 的量子线路（那才是难点所在）。
3. 它与总复杂度可以换算：
$$C_{\text{total}}=(\text{查询复杂度})\times C_f+(\text{非 oracle 的门数}).$$
所以在知道黑箱内部有多少门的前提下，查询复杂度乘以单次黑箱代价就是总量。

**命题 2.5（查询复杂度不决定门复杂度）**：知道查询复杂度不等于知道门复杂度。例如某线路只调用 $U_f$ 一次，查询复杂度为 1；但若 $U_f$ 内部本身需要 $C_f$ 个门，则门复杂度是 $C_f+3$，与 1 差得很远。

**查询复杂度为什么「方便但不充分」**：查询复杂度低不等于总复杂度低。如果黑箱内部对问题规模的依赖不是 $\log N$ 而是 $N$ 的多项式次，那么即使查询复杂度只有 1，整个算法也毫无优势。所以合理用法是：先报查询复杂度，再单独交代黑箱的构造代价。

**常见误解**：把「查询复杂度」当成「时间复杂度」。二者只在黑箱代价可忽略时才同阶。

### 1.13 渐进记号：$O$、$\Theta$、$\Omega$

**人话解释**：渐进记号丢掉常数因子和低阶项，只保留「增长的量级」。$O$ 是上界（不超过），$\Theta$ 是同阶（上下都卡住），$\Omega$ 是下界（不少于）。

**定义 2.6（大 $O$：渐进上界）**：设 $T(N)$ 是算法代价。若存在与 $N$ 无关的常数 $C>0$ 与 $N_0$，使得对所有 $N\ge N_0$ 有
$$T(N)\le C\,G(N),$$
则记 $T(N)=O\big(G(N)\big)$，并称 $G$ 是 $T$ 的一个渐进上界（asymptotic upper bound）。

**定义 2.7（大 $\Theta$：同阶）**：若存在与 $N$ 无关的常数 $C_1,C_2>0$（$C_1\neq C_2$）使得
$$C_1G(N)\le T(N)\le C_2G(N),$$
则记 $T(N)=\Theta\big(G(N)\big)$，表示 $T$ 与 $G$ 同阶（既是上界也是下界）。

**定义 2.8（大 $\Omega$：渐进下界）**：若存在常数 $c>0$ 与 $N_0$，使得对所有 $N\ge N_0$ 有 $T(N)\ge c\,G(N)$，则记 $T(N)=\Omega\big(G(N)\big)$。【补充】$\Omega$ 的定义与 $O$ 对称，本讲用它在 Grover 处陈述「任何量子算法都至少需要 $\Omega(\sqrt N)$ 次查询」。

**例 2.9（三个典型换算）**：
$$3N+5=O(N)\ \text{（也等于 }\Theta(N)\text{）},\qquad 5\sqrt N+2=\Theta(\sqrt N),$$
以及：若存在常数 $c$ 使 $T(n)=O(n^c)$，则称 $T(n)=\operatorname{poly}(n)$。第三式正是量子算法追求的目标：对 $n=\log N$ 是多项式，等价于对 $N$ 是 $\operatorname{poly}\log N$。

【课堂强调】老师强调两个当下的新情况：
1. AI 辅助分析让「把常数算清楚」变得廉价，于是常数重新受到重视。
2. 更实质的是：有些算法的前置常数大得已经影响主因子。典型例子是求解 $Ax=b$ 时对条件数 $\kappa$ 的依赖，理论上宣称 $O(\kappa)$（线性、最优），但真去算常数，前面的系数可能是好几千；而实际问题的 $\kappa$ 往往还不到几千，于是「常数项」就已经吃掉了全部收益。
结论：条件允许时应当把常数写清楚，否则 $O$ 记号会掩盖算法的真实优劣。

**常见误解一**：把 $O$ 当成「等于」。$3N+5=O(N)$ 是正确的，但 $O(N)=3N+5$ 没有意义；等号是单向记法。
**常见误解二**：把 $O$ 当成下界。$O$ 只说「不超过」，要说「不少于」必须用 $\Omega$。

### 1.14 成功概率的约定

**人话解释**：量子算法的输出本质上是概率性的（测量结果按振幅平方分布），所以比较算法前必须先约定「什么算成功」。

**定义 2.10（成功率约定）**：
- **确定性算法**：成功概率 $=1$。Deutsch 算法属于这一类。
- **概率性算法**：约定成功概率 $\ge 2/3$（也可以要求 $\ge 1/2+\varepsilon$）。若单次成功概率不足，则重复若干次并取多数，从而把总成功率推到 $1-\delta$。
- 经典侧同样允许随机化；但 Deutsch 问题里经典侧是确定性的 2 次查询，不需要随机化。

**重复提升成功率的代价**：若单次成功概率为 $p>1/2$，重复 $m$ 次取多数，则失败概率随 $m$ 指数下降（Chernoff 界）。代价是查询次数变为 $m$ 倍。这就是为什么「成功率 $2/3$」是一个约定俗成的门槛：它保证了常数次重复即可达到任意高的置信度。Grover 算法正是「概率性、可重复」的典型。

**常见误解**：把「成功概率 $\ge 2/3$」当成「算法有 $1/3$ 的概率给出错误答案且无法补救」。后者不对：重复取多数可以把错误概率压到任意小，代价只是查询次数乘一个常数。

### 1.15 Grover 问题的提法与「良定义」

**人话解释**：Deutsch 问题只有一个比特的输入、只问「两条函数值是否相同」。Grover 把它升级成搜索：箱子里有 $N$ 个候选，其中恰好一个是目标（「苹果」），其余全是「梨」，要把目标找出来。

**定义 3.1（Grover 问题）**：给定 $f:\{0,1\}^n\to\{0,1\}$ 的 oracle 访问，已知存在唯一的 $\omega\in\{0,1\}^n$ 使得
$$f(\omega)=1,\qquad f(x)=0\ \text{对一切 }x\neq\omega.$$
目标：输出这个未知的 $\omega$（它是 $0,1,\dots,N-1$ 中的哪一个）。

**为什么必须「良定义」（well-defined）**：如果盒子里一个苹果都没有（全是梨），或者有好多个苹果，那么「把苹果挑出来」这个问题本身就没有确定答案。所以必须事先承诺：恰好一个解存在。老师把这称为问题的「免责声明」——算法分析只对满足前提的实例负责。这也解释了为什么 Grover 的复杂度结论要写成「在唯一解假设下」。

**定理 3.2（Grover 的查询复杂度，结论）**：在唯一解假设下，Grover 算法以高概率输出 $\omega$，且对 oracle 的查询次数为 $O(\sqrt N)$。而任何经典算法（盒子无序、只能逐个打开）都需要 $\Theta(N)$ 次查询。

$$\underbrace{\Theta(N)}_{\text{经典：逐个开盒}}\ \longrightarrow\ \underbrace{O(\sqrt N)}_{\text{量子：开根号加速}}.$$
这就是「开根号加速」（quadratic speedup）。它的本质不是「一次打开所有盒子」，而是「用一次查询把所有 $f(x)$ 的信息压进相位，再用干涉把目标分量的振幅放大」。

**最小例子**：$N=4$，目标 $\omega=3$。经典最坏查 4 次、平均 2.5 次；量子只需 1 次迭代就精确命中（见 §4.5）。

**常见误解**：以为 Grover 能「读出整个数据库」。它只能找出那个满足 $f(\omega)=1$ 的 $\omega$，且必须知道 $f$ 的 oracle；对于没有结构的经典数据，构造 oracle 本身的代价可能就吃掉了加速。

### 1.16 标记算子与扩散算子：两次反射的几何对象

**人话解释**：Grover 的一次迭代由两个动作组成：先把目标分量翻号（标记），再让所有振幅关于平均值做镜像（扩散）。前者是「关于 $|r\rangle$ 轴的反射」，后者是「关于 $|s\rangle$ 的反射」；两次反射合起来是一个旋转。

**标记算子（oracle）**：Grover 用的 oracle 是把「目标分量」标上负号的算子。它的标准实现仍是前面的 $U_f$ 配 $|-\rangle$：
$$U_f|x\rangle|-\rangle=(-1)^{f(x)}|x\rangle|-\rangle.$$
在第一寄存器上，这个作用等价于
$$O_\omega|x\rangle=(-1)^{f(x)}|x\rangle=\begin{cases}-|x\rangle,&x=\omega,\\+|x\rangle,&x\neq\omega.\end{cases}$$
写成算子形式：
**定义 3.3（标记算子／第一次反射）**
$$O_\omega=I-2|\omega\rangle\langle\omega|.$$
它把 $|\omega\rangle$ 方向翻号，把与 $|\omega\rangle$ 正交的一切方向保持不变。几何上这是关于 $|\omega\rangle$ 的正交补做镜面反射，等价于在二维平面里「关于 $|r\rangle$ 这条轴翻转」。

**重要细节**：写 $O_\omega=I-2|\omega\rangle\langle\omega|$ 是在数学上描述它的效果，并不是说构造它需要知道 $\omega$。真正的实现就是调用黑箱 $U_f$，$U_f$ 内部由「检查 $x$ 是否等于 $\omega$」这一物理过程完成。这正是 oracle 模型的意义：把「识别目标」的能力当作免费假设，只数调用次数。

**扩散算子（第二次反射）**：
**定义 3.4（扩散算子）** 设 $|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt N}\sum_{x=0}^{N-1}|x\rangle$ 是均匀叠加态，定义
$$D=2|s\rangle\langle s|-I.$$
它保持 $|s\rangle$ 方向不动、把与 $|s\rangle$ 正交的方向翻号，即关于 $|s\rangle$ 的镜面反射。

**两条性质（证明见 §2.8）**：$D$ 既自伴（$D^\dagger=D$）又对合（$D^2=I$）。自伴使它本征值为实数、几何上对应「入射角等于反射角」；对合意味着「照两次镜子回到原处」，所以 $D$ 绝不会把态越推越远，Grover 的振幅不会发散。

**实用近似形式（关于均值的翻转）**：对任意态 $|\psi\rangle=\sum_x a_x|x\rangle$，
$$D|\psi\rangle=\sum_x(2\bar a-a_x)|x\rangle,\qquad \bar a=\frac1N\sum_{x'}a_{x'},$$
即每个振幅关于算术平均值做镜像。这是 Grover 常被形象描述为「放大目标振幅」的原因（推导见 §2.8）。

**不要把它和投影混淆**：投影算子 $P$ 满足 $P^2=P$；而这里 $D^2=I$。所以 $D$ 是反射（可逆、对合），不是投影。老师课上专门纠正过这个口误：$D$ 的作用是「关于 $|s\rangle$ 这面镜子照一下」，照两次回到原处。

### 1.17 二维不变子空间：把状态空间切成二维

**人话解释**：整个 $N$ 维空间里，初态 $|s\rangle$ 与目标 $|\omega\rangle$ 张成一个二维平面；而 $O_\omega$ 与 $D$ 都保持这个平面不变。于是 $N$ 维的迭代问题，化成一个二维平面里「转角度」的问题。

**构造**：令
$$|r\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\neq\omega}|x\rangle$$
是「所有非目标分量」的归一化叠加（垃圾态）。直接计算得 $\langle r|\omega\rangle=0$、$\langle r|r\rangle=1$，二者构成一个正交归一的二维基。

**展开**：设
$$|s\rangle=\cos\alpha\,|r\rangle+\sin\alpha\,|\omega\rangle.$$
两边与 $|\omega\rangle$ 做内积：$\langle\omega|s\rangle=\sin\alpha$，而
$$\langle\omega|s\rangle=\frac{1}{\sqrt N}\sum_x\langle\omega|x\rangle=\frac{1}{\sqrt N},$$
故
$$\sin\alpha=\frac{1}{\sqrt N}\quad\Longrightarrow\quad\alpha=\arcsin\frac{1}{\sqrt N}\approx\frac{1}{\sqrt N}\ (N\text{ 很大时}).$$

**$\alpha$ 的几何含义**：$\sin\alpha$ 就是「初态在目标方向上的振幅」，也就是随机猜一次测到正确解的概率振幅。$N$ 很大时 $\alpha\approx1/\sqrt N$ 极小，初态几乎与目标方向垂直——这就是「随机猜几乎必错」的几何版本。Grover 的任务：把 $\alpha$ 一点点抬高到 $\pi/2$。

**常见误解**：以为 $|r\rangle$ 与 $|\omega\rangle$ 张成的平面会随迭代改变。不会。$O_\omega$ 与 $D$ 都把该平面映到自身，所以整个迭代始终留在这个二维平面内，这是几何图像成立的前提。

## 2. 定理、公式与适用条件

### 2.1 $U_f$ 的酉性：为什么它一定是一个合法的量子操作

**定理**：对任意 $f:\{0,1\}^n\to\{0,1\}$，由 $U_f|x\rangle|y\rangle=|x\rangle|y\oplus f(x)\rangle$ 定义的映射是酉算子，即 $U_f^\dagger U_f=I$。

**条件**：$f$ 是任意布尔函数，不要求单射、不要求可逆；$x\in\{0,1\}^n$，$y\in\{0,1\}$。
**结论**：$U_f$ 是酉的，因而可以作为量子线路中的一个门。
**适用边界**：这个结论只说明「映射合法」，不说明「实现便宜」。$U_f$ 的门复杂度可以很大，查询复杂度与门复杂度是两回事（§1.12）。

**证明（五步板书）**：题目只给了 $U_f$ 的映射、没给矩阵，所以按映射逐对基矢验证 $U_f^\dagger U_f=I$。

**第 1 步：写出作用结果及其共轭转置。**
$$U_f|x\rangle|y\rangle=|x\rangle|y\oplus f(x)\rangle,\qquad U_f|x'\rangle|y'\rangle=|x'\rangle|y'\oplus f(x')\rangle.$$
对第二式取共轭转置（基矢是实的，只需把 ket 换成 bra、标号保留）：
$$\langle x'|\langle y'|U_f^\dagger=\langle x'|\langle y'\oplus f(x')|.$$

**第 2 步：相乘并把两个寄存器拆开。**
$$\langle x'|\langle y'|U_f^\dagger U_f|x\rangle|y\rangle=\langle x'|x\rangle\cdot\langle y'\oplus f(x')|y\oplus f(x)\rangle.$$
这里用到张量积内积的可分离性 $\big(\langle a|\otimes\langle b|\big)\big(|c\rangle\otimes|d\rangle\big)=\langle a|c\rangle\langle b|d\rangle$。

**第 3 步：第一因子给出 Kronecker delta。**
$$\langle x'|x\rangle=\delta_{x'x}=\begin{cases}1,&x'=x,\\0,&x'\neq x.\end{cases}$$
这是因为 $\{|x\rangle\}$ 是一组标准正交基。

**第 4 步：分类讨论第二因子。**
- 若 $x'\neq x$，整个矩阵元为 $0=\delta_{x'x}\delta_{y'y}$，等式成立。
- 若 $x'=x$，记 $c:=f(x)=f(x')\in\{0,1\}$，则第二因子为 $\langle y'\oplus c|y\oplus c\rangle$。模 2 加法可逆：
$$y'\oplus c=y\oplus c\iff y'=y,$$
故该内积等于 $\delta_{y'y}$。

**第 5 步：合并结论。**
$$\langle x'|\langle y'|U_f^\dagger U_f|x\rangle|y\rangle=\delta_{x'x}\delta_{y'y}=\langle x'|\langle y'|\big(I_{2^n}\otimes I_2\big)|x\rangle|y\rangle$$
对一切基矢成立，故 $U_f^\dagger U_f=I$，即 $U_f$ 是酉算子。$\square$

**这一步在考什么**：不是让你背矩阵，而是让你习惯「只依赖映射做代数」。老师在黑板上强调「$x'$ 与 $x$ 做内积只有相等时才是 1」，因为基矢彼此正交。整个证明没有用到 $f$ 的任何具体形式，所以对任意布尔函数一致成立。

**常见误解**：以为需要先写出 $4\times4$（或 $2^{n+1}\times2^{n+1}$）矩阵才能验证酉性。不需要，而且对一般的 $n$ 也写不出来——映射层面的验证才是通法。

### 2.2 自逆性与四种 $f$ 的 $U_f$ 矩阵

**推论 1.4（自逆性）**：由 $y\oplus f(x)\oplus f(x)=y$ 立即得到
$$U_f^2=I.$$
这一点在电路图上很好用：把同一个 $U_f$ 连做两次等于什么都没做，「再执行一遍 $U_f$ 就回到原处」。

**条件**：$U_f$ 按定义 1.3 实现。**结论**：$U_f^{-1}=U_f$，且 $U_f$ 的特征值只能是 $\pm1$。**边界**：自逆是「按位异或」结构带来的，不是所有酉算子都自逆（例如 $H$ 自逆，但一般旋转门不自逆）。

**四种 $f$ 的 $U_f$ 矩阵（$n=1$，基序 $|00\rangle,|01\rangle,|10\rangle,|11\rangle$）**：把 $U_f$ 作用在四个基矢上、按列排成矩阵，四种情形如下。它们形状差别极大，说明 $U_f$ 的具体形式完全由 $f$ 决定，而算法设计不能依赖某一个特定形状。

**情形一，$f\equiv0$**：$U_f|x\rangle|y\rangle=|x\rangle|y\rangle$，故
$$U_f=I_4=\begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&1&0\\0&0&0&1\end{pmatrix}.$$

**情形二，$f\equiv1$**：$U_f|x\rangle|y\rangle=|x\rangle|y\oplus1\rangle=|x\rangle|\bar y\rangle$，第一寄存器不动、第二寄存器无条件翻转，故
$$U_f=I\otimes X=\begin{pmatrix}0&1&0&0\\1&0&0&0\\0&0&0&1\\0&0&1&0\end{pmatrix}.$$
注意它与 CNOT 长得完全不同：CNOT 是「有条件翻转」，这里是「无条件翻转」，即「比 CNOT 简单得多」。这个对比说明 $U_f$ 的形状强依赖于 $f$。

**情形三，$f(x)=x$**：$U_f|x\rangle|y\rangle=|x\rangle|y\oplus x\rangle$，这正是受控非门，
$$U_f=\mathrm{CNOT}=|0\rangle\langle0|\otimes I+|1\rangle\langle1|\otimes X=\begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&0&1\\0&0&1&0\end{pmatrix}.$$

**情形四，$f(x)=1-x$**：$U_f|x\rangle|y\rangle=|x\rangle|y\oplus(1-x)\rangle$，即「控制位为 0 时翻转、为 1 时不动」的反控制（白点）CNOT。它由共轭变换得到：
$$U_f=(X\otimes I)\,\mathrm{CNOT}\,(X\otimes I)$$
（先翻转控制位、再执行 CNOT、再翻回来）。逐列计算：
$$|00\rangle\mapsto|01\rangle,\quad|01\rangle\mapsto|00\rangle,\quad|10\rangle\mapsto|10\rangle,\quad|11\rangle\mapsto|11\rangle,$$
故
$$U_f=\begin{pmatrix}0&1&0&0\\1&0&0&0\\0&0&1&0\\0&0&0&1\end{pmatrix}=|0\rangle\langle0|\otimes X+|1\rangle\langle1|\otimes I.$$
【原文不清】讲义该处的 $4\times4$ 矩阵在 PDF 抽取时行列错位，上面是按定义逐列重算的结果，可用「$|01\rangle\mapsto|00\rangle$」直接核对：这一列必须是 $(1,0,0,0)^T$。

**课堂侧记：读图与画图是互逆的两件事**。老师特别提醒了方向性：给你 $U_f$ 的输入输出映射、让你画出它的量子线路，是「反向操作」（合成）；给你线路图、让你写出 $U_f$ 的矩阵或输入输出关系，是「读图」。本课程不要求构造线路，只要求会读图、会按定义做代数推导——这也正是后面「只算查询复杂度」的原因。

### 2.3 相位反冲定理（phase kickback）

**定理 1.8（相位反冲）**：对任意 $x\in\{0,1\}^n$，
$$U_f\big(|x\rangle\otimes|-\rangle\big)=(-1)^{f(x)}|x\rangle\otimes|-\rangle.$$
**条件**：辅助比特必须精确制备为 $|-\rangle=\frac{1}{\sqrt2}(|0\rangle-|1\rangle)$；$U_f$ 按定义 1.3 作用；$f$ 任意。
**结论**：$|x\rangle$ 与 $|-\rangle$ 的形式完全不变，整个态多出相位因子 $(-1)^{f(x)}$。
**边界**：若辅助比特是 $|0\rangle$、$|1\rangle$ 或 $|+\rangle$，则不会出现这种「干净」的相位反冲。$|+\rangle$ 的情况下反冲的是「$f(x)$ 引起的比特翻转」而不是符号，读不出相位。

**证明（三步板书，按 $f(x)$ 分类）**：

**第 1 步：把 $|-\rangle$ 展开并利用线性性。**
$$U_f\big(|x\rangle\otimes|-\rangle\big)=U_f\Big(\frac{1}{\sqrt2}|x\rangle|0\rangle-\frac{1}{\sqrt2}|x\rangle|1\rangle\Big)=\frac{1}{\sqrt2}\Big(U_f|x\rangle|0\rangle-U_f|x\rangle|1\rangle\Big).$$

**第 2 步：分别套用定义。**
$$U_f|x\rangle|0\rangle=|x\rangle|f(x)\rangle,\qquad U_f|x\rangle|1\rangle=|x\rangle|1\oplus f(x)\rangle.$$
于是
$$U_f\big(|x\rangle\otimes|-\rangle\big)=\frac{1}{\sqrt2}\Big(|x\rangle|f(x)\rangle-|x\rangle|1\oplus f(x)\rangle\Big).$$

**第 3 步：按 $f(x)$ 的两个可能值分类。**
- 若 $f(x)=0$：第一项是 $|x\rangle|0\rangle$，第二项是 $|x\rangle|1\rangle$，故
$$\frac{1}{\sqrt2}\Big(|x\rangle|0\rangle-|x\rangle|1\rangle\Big)=|x\rangle\otimes|-\rangle=(+1)^{0}|x\rangle|-\rangle.$$
- 若 $f(x)=1$：第一项是 $|x\rangle|1\rangle$，第二项是 $|x\rangle|1\oplus1\rangle=|x\rangle|0\rangle$，故
$$\frac{1}{\sqrt2}\Big(|x\rangle|1\rangle-|x\rangle|0\rangle\Big)=-\frac{1}{\sqrt2}\Big(|x\rangle|0\rangle-|x\rangle|1\rangle\Big)=(-1)^{1}|x\rangle|-\rangle.$$
两种情况统一写成 $(-1)^{f(x)}|x\rangle|-\rangle$。$\square$

**分类讨论为什么不能省**：$|1\oplus f(x)\rangle$ 在 $f(x)=0$ 时是 $|1\rangle$、在 $f(x)=1$ 时是 $|0\rangle$，减号两边的前后顺序正好反了一次，负号就是从这里来的。跳过这一步，很容易把结论记反成 $(+1)^{f(x)}$。

**读这个结论：函数值变成了「符号」而不是「比特」**。原始信息 $f(x)$ 是一个 0/1 比特，藏在第二寄存器的标号里；相位反冲之后，它变成了第一寄存器分量的相对符号：
$$\underbrace{f(x)\ (\text{标号信息})}_{\text{难读}}\ \longrightarrow\ \underbrace{(-1)^{f(x)}\ (\text{相位信息})}_{\text{可干涉放大}}.$$
这一步本身并不能让你「读到」$f(x)$——整体相位是观测不到的。它的价值在于：当第一寄存器是叠加态时，不同分支拿到的符号不同，符号就变成了相对相位，而相对相位可以通过后面的 Hadamard（干涉）转成振幅差，最终变成可测的概率。

**最小例子**：$f(0)=1$，则 $U_f|0\rangle|-\rangle=-|0\rangle|-\rangle$；$f(1)=0$，则 $U_f|1\rangle|-\rangle=+|1\rangle|-\rangle$。两个分支之间出现了符号差，这正是 Deutsch 线路要利用的东西。

### 2.4 Deutsch 线路的完整推导

**线路读法（按层）**：初态 $|0\rangle|1\rangle$；第一层是两个 Hadamard（分别作用在两个比特上）；第二层是 $U_f$；第三层是第一个比特上的 Hadamard；最后测量第一个比特。

**第 0 步：初态**
$$|\psi_0\rangle=|0\rangle\otimes|1\rangle.$$

**第 1 步：两个 Hadamard，得到「$|+\rangle$ 探针 + $|-\rangle$ 辅助」**
$$|\psi_1\rangle=H|0\rangle\otimes H|1\rangle=|+\rangle\otimes|-\rangle=\frac{1}{\sqrt2}\Big(|0\rangle+|1\rangle\Big)\otimes|-\rangle=\frac{1}{\sqrt2}\Big(|0\rangle|-\rangle+|1\rangle|-\rangle\Big).$$
物理含义：第一寄存器变成同时探询 $x=0$ 与 $x=1$ 的叠加态；第二寄存器准备成 $|-\rangle$，以便下一步「接住」相位。

**第 2 步：施加 $U_f$，逐分支反冲**
对两个分支分别用定理 1.8：
$$U_f|0\rangle|-\rangle=(-1)^{f(0)}|0\rangle|-\rangle,\qquad U_f|1\rangle|-\rangle=(-1)^{f(1)}|1\rangle|-\rangle.$$
线性叠加得
$$|\psi_2\rangle=\frac{1}{\sqrt2}\Big((-1)^{f(0)}|0\rangle+(-1)^{f(1)}|1\rangle\Big)\otimes|-\rangle.$$
提取公因子 $(-1)^{f(0)}$：
$$|\psi_2\rangle=\frac{(-1)^{f(0)}}{\sqrt2}\Big(|0\rangle+(-1)^{f(1)-f(0)}|1\rangle\Big)\otimes|-\rangle.$$
因为 $f$ 只取 $0,1$，所以
$$(-1)^{f(1)-f(0)}=(-1)^{f(1)+f(0)}=(-1)^{f(0)\oplus f(1)}=(-1)^{b},$$
其中 $b=f(0)\oplus f(1)$（逐一验证四种 $(f(0),f(1))$ 组合即可：差与和的奇偶性相同，而与异或的奇偶性也相同）。于是答案 $b$ 已经作为相对相位出现在第一寄存器里：
$$|\psi_2\rangle=\frac{(-1)^{f(0)}}{\sqrt2}\Big(|0\rangle+(-1)^{b}|1\rangle\Big)\otimes|-\rangle.$$

**第 3 步：对第一寄存器再做一次 Hadamard，把相位差翻成振幅差**
$(-1)^{f(0)}$ 是整体相位，可以先丢掉不管。只对第一寄存器作用 $H$（第二寄存器不动，仍是 $|-\rangle$）：
$$H\left(\frac{|0\rangle+(-1)^{b}|1\rangle}{\sqrt2}\right)=\frac{1}{\sqrt2}\Big(H|0\rangle+(-1)^{b}H|1\rangle\Big)=\frac12\Big[\big(|0\rangle+|1\rangle\big)+(-1)^{b}\big(|0\rangle-|1\rangle\big)\Big].$$
按 $|0\rangle,|1\rangle$ 合并同类项：
$$=\frac12\Big[\big(1+(-1)^{b}\big)|0\rangle+\big(1-(-1)^{b}\big)|1\rangle\Big].$$
分类讨论：
- $b=0$：$\frac12\big(2|0\rangle+0\cdot|1\rangle\big)=|0\rangle$；
- $b=1$：$\frac12\big(0\cdot|0\rangle+2|1\rangle\big)=|1\rangle$。
所以第一寄存器的末态精确地是 $|b\rangle$。

**定理 1.9（一次查询、确定性判定）**：Deutsch 线路的末态为
$$|\psi_3\rangle=(-1)^{f(0)}|b\rangle\otimes|-\rangle,\qquad b=f(0)\oplus f(1).$$
测量第一寄存器，以概率 1 读出 $b$；第二寄存器恒为 $|-\rangle$，不携带答案。

**三个结论要一起记住**：
1. **查询次数为 1**：整个线路只调用一次 $U_f$；经典需要 2 次。
2. **成功概率为 1**：不是「以较大概率」，而是确定性输出。这与后面 Grover 的概率性成功形成对照。
3. **答案落在哪个比特**：答案 $b$ 在第一寄存器，通过「测第一比特」读出；$(-1)^{f(0)}$ 这类整体相位完全不携带可测信息。

**为什么 $(-1)^{f(0)}$ 可以扔**：它是「整个态的共同因子」。量子力学里 $|\psi\rangle$ 与 $e^{i\gamma}|\psi\rangle$ 描述同一个物理态，所以它既不影响测量统计，也不影响后续结果。这正是本章反复强调「整体相位不可观测、相对相位才可观测」的具体落点。

### 2.5 关键引理：Hadamard 作用在基矢上

**引理 1.11（$H^{\otimes n}$ 的基矢作用）**：对任意 $x\in\{0,1\}^n$，
$$H^{\otimes n}|x\rangle=\frac{1}{\sqrt N}\sum_{y\in\{0,1\}^n}(-1)^{x\cdot y}|y\rangle,\qquad x\cdot y:=\sum_{j=1}^{n}x_jy_j\pmod 2.$$
**条件**：$N=2^n$，$x\cdot y$ 按模 2 计算。
**结论**：计算基矢 $|x\rangle$ 被展开成全部基矢的等权叠加，符号由「$x$ 与 $y$ 的模 2 内积」的奇偶决定。
**边界**：这是 $H^{\otimes n}$ 的性质，不是任意酉矩阵的性质；符号 $(-1)^{x\cdot y}$ 是后面所有干涉计算的唯一工具。

**证明（三步）**：

**第 1 步：单个比特。** 由 $H|0\rangle=|+\rangle$、$H|1\rangle=|-\rangle$ 统一写成
$$H|x_j\rangle=\frac{1}{\sqrt2}\sum_{y_j\in\{0,1\}}(-1)^{x_jy_j}|y_j\rangle,\qquad x_j\in\{0,1\}.$$
验证：$x_j=0$ 时两个符号都是 $+1$，得 $|+\rangle$；$x_j=1$ 时 $y_j=0$ 取 $+$、$y_j=1$ 取 $-$，得 $|-\rangle$。

**第 2 步：张量积相乘。** 各比特独立，
$$H^{\otimes n}|x\rangle=\bigotimes_{j=1}^{n}\left(\frac{1}{\sqrt2}\sum_{y_j}(-1)^{x_jy_j}|y_j\rangle\right)=\frac{1}{2^{n/2}}\sum_{y_1,\dots,y_n}\left(\prod_{j=1}^{n}(-1)^{x_jy_j}\right)|y_1\cdots y_n\rangle.$$

**第 3 步：合并指数。** 利用 $(-1)^a(-1)^b=(-1)^{a+b}$ 以及「模 2 加法与普通加法同奇偶」，
$$\prod_{j=1}^{n}(-1)^{x_jy_j}=(-1)^{\sum_j x_jy_j}=(-1)^{x\cdot y}.$$
于是得到引理。$\square$

**这个引理在说什么**：$H^{\otimes n}$ 把计算基（$|x\rangle$）与均匀叠加基互相转译，而 $(-1)^{x\cdot y}$ 就是「$x$ 与 $y$ 的内积符号」。不同 $x$ 的分量在 $|y\rangle$ 上叠加时，符号 $(-1)^{x\cdot y}$ 决定它们是相长还是相消。这是干涉的代数来源。

**最小例子（$n=2$）**：$H^{\otimes2}|00\rangle=\frac12(|00\rangle+|01\rangle+|10\rangle+|11\rangle)$，所有符号为 $+1$；$H^{\otimes2}|01\rangle=\frac12(|00\rangle-|01\rangle+|10\rangle-|11\rangle)$，因为 $x\cdot y=y_2$，第二个比特为 1 的项取负。

**常见误解**：把 $x\cdot y$ 当成普通整数点积后取符号，而不是先模 2。正确做法是先逐位相乘、求和，再取模 2；等价地，数「$x$ 与 $y$ 同时为 1 的位数」的奇偶。

### 2.6 Deutsch–Jozsa 线路与四步推导

**线路结构**：与 Deutsch 完全同型，只是第一寄存器换成 $n$ 个比特：
$$|0\rangle^{\otimes n}|1\rangle\ \xrightarrow{H^{\otimes n}\otimes H}\ |s\rangle|-\rangle\ \xrightarrow{U_f}\ |\psi_2\rangle\ \xrightarrow{H^{\otimes n}\otimes I}\ |\psi_3\rangle\ \xrightarrow{\text{测第一寄存器}}.$$

**第 1 步：制备叠加**
$$|\psi_0\rangle=|0\rangle^{\otimes n}|1\rangle,\qquad |\psi_1\rangle=H^{\otimes n}|0\rangle^{\otimes n}\otimes H|1\rangle=|s\rangle\otimes|-\rangle=\frac{1}{\sqrt N}\sum_x|x\rangle|-\rangle.$$

**第 2 步：$U_f$ 逐分支相位反冲**
由定理 1.8，对每个分支 $|x\rangle|-\rangle$ 都反冲出 $(-1)^{f(x)}$，线性叠加得
$$|\psi_2\rangle=\frac{1}{\sqrt N}\sum_x(-1)^{f(x)}|x\rangle\otimes|-\rangle.$$
这一步「一次查询、全部编码」：所有 $N$ 个 $f(x)$ 已经同时写进了 $N$ 个分量的符号里。

**第 3 步：再作用 $H^{\otimes n}$，把符号转成振幅**
只对第一寄存器作用，第二寄存器保持 $|-\rangle$ 不动。代入引理 1.11：
$$|\psi_3\rangle=\frac{1}{\sqrt N}\sum_x(-1)^{f(x)}\left(\frac{1}{\sqrt N}\sum_y(-1)^{x\cdot y}|y\rangle\right)\otimes|-\rangle=\sum_y\underbrace{\left[\frac1N\sum_x(-1)^{f(x)+x\cdot y}\right]}_{=:c_y}|y\rangle\otimes|-\rangle.$$
所以 $|y\rangle$ 的振幅是
$$c_y=\frac1N\sum_{x=0}^{N-1}(-1)^{f(x)+x\cdot y}.$$

**第 4 步：只看 $|0\rangle^{\otimes n}$ 这一个分量**
取 $y=0$（即 $|0\rangle^{\otimes n}$），此时 $x\cdot y=0$，于是
$$c_0=\frac1N\sum_x(-1)^{f(x)}=\frac1N\Big(\#\{f=0\}-\#\{f=1\}\Big).$$
分两类讨论：
- **常值**：$c_0=\frac1N(\pm N)=\pm1$，故 $P(|0\rangle^{\otimes n})=|c_0|^2=1$；
- **平衡**：$c_0=\frac1N\left(\frac N2-\frac N2\right)=0$，故 $P(|0\rangle^{\otimes n})=0$。

也就是说：**测到全零 $\iff$ 常值；测不到全零 $\iff$ 平衡**。判定是确定性的，只需一次查询。

**定理 1.12（Deutsch–Jozsa）**：在「常值或平衡」的承诺下，上述线路对 $U_f$ 的查询次数为 1，以概率 1 正确判定 $f$ 属于哪一类：
$$f\ \text{常值}\iff\text{测量第一寄存器得 }|0\rangle^{\otimes n}.$$
**条件**：承诺必须成立（$f$ 只能是常值或平衡）；辅助比特精确为 $|-\rangle$；$N=2^n$。
**结论**：1 次查询、确定性判定；对 $n$ 是常数查询，对 $N$ 相对经典下界 $2^{n-1}+1$ 是指数优势。
**边界**：若承诺被破坏（既非常值又非平衡），「测到非全零」不能推出「平衡」，结论失效。

**干涉图景：为什么全零分量会「集体相长」**：把 $c_0$ 看成 $N$ 个符号 $(-1)^{f(x)}$ 的平均：
- 常值函数时，$N$ 个符号全部相同（全 $+1$ 或全 $-1$），求和取绝对值后等于 $N$，完全相长，振幅模长仍为 1；
- 平衡函数时，$+1$ 与 $-1$ 各占一半，完全相消，振幅精确为 0。

这就是「干涉」二字的物理含义：不是读出每个 $f(x)$，而是让所有分支在同一个输出分量上求和，用求和的结果（能否抵消）来回答问题。

**常见误解**：以为平衡函数时「所有 $|y\rangle$ 的振幅都是 0」。不是。平衡只保证 $c_0=0$；其它 $c_y$ 可能非零（例如 $n=2$、$f=x_1$ 时末态是 $|10\rangle$）。判定只用 $|0\rangle^{\otimes n}$ 这一个分量，是因为常值与平衡在该分量上差异最大（$1$ 对 $0$），并不是因为其它分量都消失。

### 2.7 复杂度三指标的定义、换算与边界

三个指标的定义已在 §1.10–§1.12 给出，这里把它们之间的关系写成可用的公式与命题。

**公式 2.11（门复杂度的换算）**：若线路调用 oracle $Q$ 次、每次黑箱内部有 $C_f$ 个基本门，oracle 之外还有 $G_{\text{non}}$ 个基本门，则
$$C_{\text{total}}=Q\cdot C_f+G_{\text{non}}.$$
Deutsch 线路 $Q=1$、$G_{\text{non}}=3$（两个制备 Hadamard 加一个读出 Hadamard），故 $C_{\text{total}}=C_f+3$。Deutsch–Jozsa 线路 $G_{\text{non}}=2n+1$（第一次 $H^{\otimes n}$ 有 $n$ 个门、辅助比特一个 $H$、最后一次 $H^{\otimes n}$ 有 $n$ 个门）。

**公式 2.12（线路深度）**：若黑箱内部深度为 $d_f$，且 oracle 前后的门各自可以并行成一层，则
$$\text{depth}=1+d_f+1=d_f+2.$$
一般地，深度是「关键路径」上的层数，不能简单地把门数相加。

**命题 2.13（查询复杂度与门复杂度互不决定）**：
- 查询复杂度低不蕴含门复杂度低：$Q=1$ 但 $C_f$ 可以任意大。
- 门复杂度低不蕴含查询复杂度低：可以有很多门但只查一次 oracle，也可以门很少但反复查询。
二者唯一的联系是公式 2.11 这个乘法关系，而它需要额外知道 $C_f$。

**命题 2.14（查询复杂度的适用边界）**：查询复杂度只是总复杂度的一个加项。若 $C_f$ 关于问题规模的增长快于目标复杂度，则查询次数再少也没有意义。规范写法是「对 oracle $U_f$ 的查询复杂度为 $k$，且 $U_f$ 的构造代价为 $C_f$」，两句必须同时出现。

**常见误解**：把「$O(\sqrt N)$ 次查询」直接说成「$O(\sqrt N)$ 时间」。只有在黑箱单次调用为 $O(1)$ 时二者才同阶；一般情形必须写清 oracle 的代价。

### 2.8 Grover：标记算子与扩散算子的本征行为

**命题 2.16（$O_\omega$ 的作用）**：$O_\omega=I-2|\omega\rangle\langle\omega|$ 满足
$$O_\omega|\omega\rangle=-|\omega\rangle,\qquad O_\omega|x\rangle=|x\rangle\ (x\neq\omega).$$
**证明**：对基矢 $|x\rangle$，
$$O_\omega|x\rangle=|x\rangle-2|\omega\rangle\langle\omega|x\rangle=|x\rangle-2\langle\omega|x\rangle|\omega\rangle.$$
因为 $\{|x\rangle\}$ 标准正交，$\langle\omega|x\rangle=\delta_{\omega x}$，所以
$$O_\omega|x\rangle=|x\rangle-2\delta_{\omega x}|\omega\rangle=\begin{cases}|x\rangle-2|x\rangle=-|x\rangle,&x=\omega,\\|x\rangle,&x\neq\omega.\end{cases}$$
与 $(-1)^{f(x)}|x\rangle$ 完全一致。$\square$

**为什么这叫「反射」而不只是「翻号」**：$-|\omega\rangle$ 与 $|\omega\rangle$ 是同一条直线上的相反方向，所以 $O_\omega$ 保持 $|\omega\rangle$ 这条直线不动，只把垂直方向取负。在线性代数里，这正是「关于 $|\omega\rangle$ 的正交补做镜面反射」，等价于「关于 $|\omega\rangle$ 这一条轴做反射」。老师特别强调：它就是大一线性代数里的反射矩阵，形状是 $I-2|n\rangle\langle n|$ 的同型写法。

**命题 3.5（$D$ 的两条本征行为）**：若 $|v\rangle\perp|s\rangle$（即 $\langle s|v\rangle=0$），则
$$D|s\rangle=|s\rangle,\qquad D|v\rangle=-|v\rangle.$$
即 $D$ 保持 $|s\rangle$ 方向不动、把与 $|s\rangle$ 正交的方向翻号——这是关于 $|s\rangle$ 的镜面反射。
**证明（两条都只代定义）**：
1. 作用在 $|s\rangle$ 上：由 $\langle s|s\rangle=1$，
$$D|s\rangle=2|s\rangle\langle s|s\rangle-|s\rangle=2|s\rangle-|s\rangle=|s\rangle.$$
2. 作用在 $|v\rangle$ 上：由 $\langle s|v\rangle=0$，
$$D|v\rangle=2|s\rangle\langle s|v\rangle-|v\rangle=0-|v\rangle=-|v\rangle.$$
$\square$

**命题 3.6（$D$ 自伴且对合）**：
$$D^\dagger=D,\qquad D^2=I.$$
**证明**：
- 自伴：$|s\rangle\langle s|^\dagger=|s\rangle\langle s|$，故 $D^\dagger=(2|s\rangle\langle s|-I)^\dagger=2|s\rangle\langle s|-I=D$。
- 对合：利用 $|s\rangle\langle s|\,|s\rangle\langle s|=|s\rangle\langle s|s\rangle\langle s|=|s\rangle\langle s|$，
$$D^2=(2|s\rangle\langle s|-I)^2=4|s\rangle\langle s|-2|s\rangle\langle s|-2|s\rangle\langle s|+I=I.$$
$\square$
两条性质都不是装饰：自伴使 $D$ 的本征值为实数、几何上对应「入射角等于反射角」这种可逆对称的角关系；对合意味着「照两次镜子回到原处」，所以 $D$ 绝不会把态越推越远，Grover 的振幅不会发散。

**命题 2.17（$D$ 是「关于均值的翻转」）**：对任意 $|\psi\rangle=\sum_x a_x|x\rangle$，
$$D|\psi\rangle=\sum_x(2\bar a-a_x)|x\rangle,\qquad \bar a=\frac1N\sum_{x'}a_{x'}.$$
**证明**：由 $|s\rangle=\frac{1}{\sqrt N}\sum_x|x\rangle$，
$$\langle s|\psi\rangle=\frac{1}{\sqrt N}\sum_x a_x=\sqrt N\,\bar a,$$
于是
$$2|s\rangle\langle s|\psi\rangle=2\cdot\frac{1}{\sqrt N}\Big(\sum_x|x\rangle\Big)\cdot\sqrt N\bar a=\sum_x2\bar a\,|x\rangle.$$
减去 $|\psi\rangle=\sum_x a_x|x\rangle$ 即得结论。$\square$

**怎么理解这个式子**：标记把目标振幅翻成负的，于是它掉到平均值以下；扩散让每个振幅关于平均值做镜像，目标振幅 $2\bar a-a_\omega$ 就跳到平均值以上，其余分量因 $a_x=\bar a$ 恰好不变或略降。总概率守恒，振幅向目标集中。这就是「振幅放大（amplitude amplification）」的具体机制。

**不要把 $D$ 和投影算子混淆**：投影 $P$ 满足 $P^2=P$；这里 $D^2=I$。$D$ 是反射（可逆、对合），不是投影。老师课上专门纠正过这个口误：$D$ 的作用是「关于 $|s\rangle$ 这面镜子照一下」，照两次回到原处。

**常见误解**：以为 $D$ 的本征值是 $0$ 和 $1$（投影的特征）。$D$ 的本征值只有 $\pm1$：$|s\rangle$ 对应 $+1$，与 $|s\rangle$ 正交的子空间对应 $-1$。

### 2.9 两次反射合成一个旋转

**定理 3.7（迭代 $G=DO_\omega$ 是旋转 $2\alpha$）**：记一次 Grover 迭代为 $G=DO_\omega$。在二维平面 $\operatorname{span}\{|r\rangle,|\omega\rangle\}$ 内，$G$ 是把「偏离 $|r\rangle$ 的角度」增加 $2\alpha$ 的旋转：若某态为 $\cos\theta|r\rangle+\sin\theta|\omega\rangle$，则
$$G\big(\cos\theta|r\rangle+\sin\theta|\omega\rangle\big)=\cos(\theta+2\alpha)|r\rangle+\sin(\theta+2\alpha)|\omega\rangle.$$

**证明（两条反射的等角原理，三步）**：

**第 1 步：$O_\omega$ 关于 $|r\rangle$ 所在的轴做反射。** 在平面内，$O_\omega$ 保持 $|r\rangle$ 不动、把 $|\omega\rangle$ 翻号（因为 $\langle r|\omega\rangle=0$，$|r\rangle$ 与 $|\omega\rangle$ 正交）。用角度说：若输入方向与 $|r\rangle$ 的夹角为 $\theta$，则 $O_\omega$ 后方向与 $|r\rangle$ 的夹角变为 $-\theta$。
对输入 $|s\rangle=\cos\alpha|r\rangle+\sin\alpha|\omega\rangle$（即 $\theta=\alpha$）：
$$O_\omega|s\rangle=\cos\alpha|r\rangle-\sin\alpha|\omega\rangle,$$
即角度变成 $-\alpha$。

**第 2 步：$D$ 关于 $|s\rangle$ 这面镜子反射。** 设镜面方向角为 $\alpha$。反射的等角性：若输入方向角为 $\varphi$，则输出方向角为
$$\varphi\longmapsto2\alpha-\varphi,$$
因为镜面角 $\alpha$ 是输入与输出的角平分线：$(\varphi+\varphi')/2=\alpha$。
代入 $\varphi=-\alpha$：
$$2\alpha-(-\alpha)=3\alpha.$$
所以
$$G|s\rangle=DO_\omega|s\rangle=\cos(3\alpha)|r\rangle+\sin(3\alpha)|\omega\rangle=\cos(\alpha+2\alpha)|r\rangle+\sin(\alpha+2\alpha)|\omega\rangle,$$
即从 $\alpha$ 变成 $\alpha+2\alpha$，净增 $2\alpha$。

**第 3 步：一般 $\theta$ 同理。** 把上面的「$\alpha$」保留为镜面角、把「$-\alpha$」换成一般的 $-\theta$：
$$-\theta\ \xrightarrow[\text{关于 }\alpha\text{ 反射}]{}\ 2\alpha-(-\theta)=\theta+2\alpha.$$
故命题成立。$\square$

于是迭代 $k$ 次后的角度是
$$\alpha\ \xrightarrow{G}\ 3\alpha\ \xrightarrow{G}\ 5\alpha\ \xrightarrow{G}\ \cdots\ \xrightarrow{G^k}\ (2k+1)\alpha.$$

**常见误解一**：把转动的方向记反。这里角度从 $\alpha$ 增到 $3\alpha$，是「朝 $|\omega\rangle$ 方向转」，因为 $\alpha>0$。若把 $O_\omega$ 与 $D$ 的顺序写反成 $O_\omega D$，则旋转方向相反，迭代公式变成 $(2k+1)\alpha$ 之外的另一种形式——顺序不能换。
**常见误解二**：以为「两次反射合成旋转」需要三维空间。不需要，整个论证只在一个二维平面内完成，反射轴与镜面都在该平面内。

### 2.10 成功概率、最优迭代次数与「迭代过头」

**定理 3.8（$k$ 次迭代后的成功概率）**：从 $|s\rangle$ 出发迭代 $k$ 次，末态为
$$|\psi_k\rangle=G^k|s\rangle=\cos\big((2k+1)\alpha\big)|r\rangle+\sin\big((2k+1)\alpha\big)|\omega\rangle,$$
故测量第一寄存器、得到 $\omega$ 的概率为
$$P_k=\left|\sin\big((2k+1)\alpha\big)\right|^2=\sin^2\big((2k+1)\alpha\big).$$
**条件**：唯一解假设；初态为 $|s\rangle$；迭代次数 $k$ 为非负整数。
**结论**：成功概率只依赖一个角度 $(2k+1)\alpha$，随 $k$ 周期振荡。

**最优迭代次数**：我们希望 $P_k\to1$，即
$$\sin\big((2k+1)\alpha\big)\to\pm1\iff(2k+1)\alpha\to\frac{\pi}{2}+m\pi.$$
取主支 $(2k+1)\alpha\approx\pi/2$，得
$$k_{\text{opt}}\approx\frac{\pi}{4\alpha}-\frac12.$$
而 $\alpha\approx1/\sqrt N$，故
$$k_{\text{opt}}\approx\frac{\pi}{4}\sqrt N.$$
于是总查询次数 $=k_{\text{opt}}+1=O(\sqrt N)$，与定理 3.2 相符。

**命题 2.18（旋转过头会变差）**：$P_k=\sin^2\big((2k+1)\alpha\big)$ 关于 $k$ 是周期振荡的，不是单调递增。一旦 $(2k+1)\alpha$ 超过 $\pi/2$，$\sin^2$ 就开始下降；继续加大 $k$ 甚至可使 $P_k\to0$。因此 $k$ 不能随便取大，必须取在 $\pi/(4\alpha)$ 附近。

**这就是 Grover 的「弊端」**：Grover 不像 Deutsch 那样「做一次就必对」，它是一个旋转，转多了会转过头，成功率反而下降。所以算法必须事先按 $\alpha$（即按 $N$）算出该转几圈。

**最优性**：严格证明「$\Theta(\sqrt N)$ 是最优」需要下界论证（Bennett–Bernstein–Brassard–Vazirani 型结果），结论是：任何量子算法都至少要 $\Omega(\sqrt N)$ 次查询，故 Grover 在常数因子内最优。【补充】这条下界只对「无结构搜索」成立；若问题有额外结构（例如数据库有序），经典二分可以做到 $O(\log N)$，那时 Grover 不再是首选。

**常见误解**：以为「迭代次数越多，成功概率越大」。$P_k$ 是 $\sin^2$ 的拱形，不是单调函数；$k$ 超过 $k_{\text{opt}}$ 后成功率下降，这是 Grover 与大多数经典迭代算法最不一样的地方。

## 3. 算法 / 解题步骤

### 3.1 Deutsch 算法：一次查询判等的四步流程

**输入**：黑箱 $U_f$，$f:\{0,1\}\to\{0,1\}$。
**输出**：$b=f(0)\oplus f(1)$，成功率 1。

**步骤 1：制备初态。** 取两个比特，初态 $|0\rangle|1\rangle$。第一个比特是「探针」，第二个比特是「相位接收器」。

**步骤 2：制备叠加。** 对两个比特各作用一次 $H$：
$$|0\rangle|1\rangle\ \longmapsto\ |+\rangle|-\rangle.$$
第一个比特同时探询 $x=0,1$；第二个比特准备成 $|-\rangle$，使下一步的 $U_f$ 只产生相位、不改变基矢。

**步骤 3：调用一次 $U_f$。** 由相位反冲，
$$|+\rangle|-\rangle=\frac{1}{\sqrt2}\big(|0\rangle|-\rangle+|1\rangle|-\rangle\big)\ \longmapsto\ \frac{1}{\sqrt2}\big((-1)^{f(0)}|0\rangle+(-1)^{f(1)}|1\rangle\big)|-\rangle.$$
此时答案 $b$ 已编码为第一寄存器的相对相位 $(-1)^b$。

**步骤 4：对第一寄存器再作用一次 $H$，然后测量。** 第二次 Hadamard 把相对相位翻成振幅差：
$$\frac{1}{\sqrt2}\big(|0\rangle+(-1)^b|1\rangle\big)\ \longmapsto\ |b\rangle.$$
测量第一寄存器，结果必为 $b$。

**为什么每一步都不可省**：没有步骤 2 就没有叠加，$U_f$ 只会给一个基矢加一个整体相位，读不出；没有步骤 3 的 $|-\rangle$ 就没有相位反冲；没有步骤 4 的相对相位就仍然是不可观测的。四步对应「叠加—相位编码—干涉—测量」四个环节。

**手算小例子**：$f(0)=0,f(1)=1$。步骤 2 得 $\frac{1}{\sqrt2}(|0\rangle+|1\rangle)|-\rangle$；步骤 3 得 $\frac{1}{\sqrt2}(|0\rangle-|1\rangle)|-\rangle=|-\rangle|-\rangle$；步骤 4 对第一比特作用 $H$ 得 $|1\rangle|-\rangle$；测量得 $1=b$。验算：$b=0\oplus1=1$。$\checkmark$

**常见误解**：在步骤 4 之后去测第二个比特，期望读出 $f$ 的信息。第二个比特恒为 $|-\rangle$，测它只能得到 0 或 1 各半，与 $f$ 无关。

### 3.2 Deutsch–Jozsa 算法：$n$ 比特判常值／平衡

**输入**：黑箱 $U_f$，$f:\{0,1\}^n\to\{0,1\}$，承诺 $f$ 常值或平衡。
**输出**：「常值」或「平衡」，成功率 1。

**步骤 1：制备初态。** $|0\rangle^{\otimes n}|1\rangle$，前 $n$ 个比特是探针，最后一个是辅助比特。

**步骤 2：制备叠加。** 前 $n$ 个比特作用 $H^{\otimes n}$，辅助比特作用 $H$：
$$|0\rangle^{\otimes n}|1\rangle\ \longmapsto\ |s\rangle|-\rangle=\frac{1}{\sqrt N}\sum_x|x\rangle|-\rangle.$$

**步骤 3：调用一次 $U_f$。**
$$|\psi_2\rangle=\frac{1}{\sqrt N}\sum_x(-1)^{f(x)}|x\rangle|-\rangle.$$
所有 $f(x)$ 同时被编码进相位。

**步骤 4：对前 $n$ 个比特再作用 $H^{\otimes n}$，测量。**
$$|\psi_3\rangle=\sum_y c_y|y\rangle|-\rangle,\qquad c_y=\frac1N\sum_x(-1)^{f(x)+x\cdot y}.$$
只看 $y=0$：$c_0=\frac1N\sum_x(-1)^{f(x)}$。若 $f$ 常值，$|c_0|=1$，必得 $|0\rangle^{\otimes n}$；若 $f$ 平衡，$c_0=0$，必不得 $|0\rangle^{\otimes n}$。

**判定规则**：测得全零 $\Rightarrow$ 常值；测得任何非零串 $\Rightarrow$ 平衡。

**为什么是确定性判定**：两种情形下 $P(|0\rangle^{\otimes n})$ 分别是 1 和 0，没有中间值、没有概率误差，所以一次测量即可，不需要重复。

**手算小例子**：$n=2$、$f(x_1x_2)=x_1$（平衡）。步骤 3 得 $\frac12(|00\rangle+|01\rangle-|10\rangle-|11\rangle)|-\rangle$；步骤 4 后前两比特为 $|10\rangle$，不是全零，判定为平衡。验算：真值表 $0,0,1,1$，一半为 1。$\checkmark$

**常见误解**：以为「非零输出」的具体值有含义。对于给定的 $f$，输出分布是确定的，但那个非零串本身不携带「$f$ 长什么样」的完整信息；判定只用它是否为零。

### 3.3 Grover 算法：迭代放大目标振幅

**输入**：黑箱 $U_f$，唯一解假设；$N=2^n$。
**输出**：$\omega$，成功率接近 1。

**步骤 1：制备均匀叠加。**
$$|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt N}\sum_x|x\rangle.$$

**步骤 2：算角度。** 由 $\sin\alpha=1/\sqrt N$ 得 $\alpha=\arcsin(1/\sqrt N)$，再取
$$k_{\text{opt}}=\operatorname{round}\left(\frac{\pi}{4\alpha}-\frac12\right).$$

**步骤 3：重复 $k_{\text{opt}}$ 次 Grover 迭代 $G=DO_\omega$。** 每次迭代分两小步：
- 标记：调用一次 $U_f$（配 $|-\rangle$），把目标分量翻号，$O_\omega=I-2|\omega\rangle\langle\omega|$；
- 扩散：作用 $D=2|s\rangle\langle s|-I$，即把每个振幅关于平均值做镜像。

**步骤 4：测量第一寄存器**，读出的比特串以高概率等于 $\omega$。

**手算小例子（$N=4$，$\omega=3$）**：
- 初态振幅 $(1/2,1/2,1/2,1/2)$；
- 标记后 $(1/2,1/2,1/2,-1/2)$，平均值 $\bar a=1/4$，$2\bar a=1/2$；
- 扩散后 $(0,0,0,1)$，即 $|3\rangle$，成功率 1。
与公式核对：$\alpha=\arcsin(1/2)=\pi/6$，$k=1$ 时 $(2k+1)\alpha=\pi/2$，$P_1=\sin^2(\pi/2)=1$。$\checkmark$

**常见误解**：把「标记」当成「测量」。标记只改相位、不改概率；如果标记完立刻测量，四个结果仍然各 $1/4$，什么也得不到。必须再做扩散（干涉）才能把相位差变成振幅差。

### 3.4 线路复杂度计数：门数与深度的分别数法

**步骤 1：画清层次。** 把线路按时间从左到右分层，标出哪些门可以并行。

**步骤 2：数门。** 逐个基本门计数（包括黑箱内部的 $C_f$ 个门），得到门复杂度。

**步骤 3：数层。** 能并行的门合并为一层，得到线路深度。

**步骤 4：数 oracle 调用。** 只数 $U_f$ 被调用的次数，得到查询复杂度。

**例：Deutsch 线路**（两个制备 $H$、一个 $U_f$、一个读出 $H$）：
- 门复杂度：$C_f+3$（$C_f$ 为黑箱内部门数）；
- 线路深度：$d_f+2$（两个制备 $H$ 并行算 1 层，读出 $H$ 算 1 层）；
- 查询复杂度：$1$。

**例：Deutsch–Jozsa 线路**：
- 门复杂度：$C_f+2n+1$；
- 线路深度：$d_f+2$（$n$ 个 $H$ 可并行，辅助比特的 $H$ 与它们并行；最后一次 $H^{\otimes n}$ 也算一层）；
- 查询复杂度：$1$。

**常见误解**：把「$n$ 个并行的 Hadamard」数成 $n$ 层。它们作用在不同比特上，互不依赖，是 1 层。

## 4. 典型例题

### 4.1 例 1：$f(x)=x$ 的 Deutsch 全流程（$b=1$）

**题目**：设 $f(0)=0$、$f(1)=1$（即 $f(x)=x$）。按 Deutsch 线路逐步写出四个阶段的态，验证末态为 $|1\rangle|-\rangle$。

**思路**：直接按「初态 → 两个 $H$ → $U_f$ → 第一个比特的 $H$」四步算，分支处用相位反冲。已知 $U_f=\mathrm{CNOT}$。

**板书过程**：

**第 0 步**：$|\psi_0\rangle=|0\rangle|1\rangle$。

**第 1 步**：两个 Hadamard，
$$|\psi_1\rangle=|+\rangle|-\rangle=\frac{1}{\sqrt2}\big(|0\rangle|-\rangle+|1\rangle|-\rangle\big).$$

**第 2 步**：作用 $U_f$。逐分支：
$$U_f|0\rangle|-\rangle=(-1)^{f(0)}|0\rangle|-\rangle=+|0\rangle|-\rangle,$$
$$U_f|1\rangle|-\rangle=(-1)^{f(1)}|1\rangle|-\rangle=-|1\rangle|-\rangle.$$
故
$$|\psi_2\rangle=\frac{1}{\sqrt2}\big(|0\rangle-|1\rangle\big)|-\rangle=|-\rangle|-\rangle.$$

**第 3 步**：对第一寄存器作用 $H$：$H|-\rangle=|1\rangle$，故
$$|\psi_3\rangle=|1\rangle|-\rangle.$$

**答案**：测量第一寄存器必得 $1$。验算 $b=f(0)\oplus f(1)=0\oplus1=1$。$\checkmark$

**另一种核对方式**：用公式 $|\psi_2\rangle=\frac{(-1)^{f(0)}}{\sqrt2}(|0\rangle+(-1)^b|1\rangle)|-\rangle$。此处 $f(0)=0$、$b=1$，得 $\frac{1}{\sqrt2}(|0\rangle-|1\rangle)|-\rangle$，与上面一致。

### 4.2 例 2：$f\equiv1$ 的 Deutsch 全流程（$b=0$）

**题目**：$f(0)=f(1)=1$。求末态并验证 $b=0$。

**板书过程**：
$$|\psi_0\rangle=|0\rangle|1\rangle,\qquad |\psi_1\rangle=|+\rangle|-\rangle.$$
相位反冲：
$$U_f|0\rangle|-\rangle=(-1)^{1}|0\rangle|-\rangle=-|0\rangle|-\rangle,\qquad U_f|1\rangle|-\rangle=(-1)^{1}|1\rangle|-\rangle=-|1\rangle|-\rangle.$$
故
$$|\psi_2\rangle=-\frac{1}{\sqrt2}\big(|0\rangle+|1\rangle\big)|-\rangle=-|+\rangle|-\rangle.$$
对第一寄存器作用 $H$：$H|+\rangle=|0\rangle$，得
$$|\psi_3\rangle=-|0\rangle|-\rangle.$$

**答案**：测量必得 $0$；$b=1\oplus1=0$。$\checkmark$ 整体相位 $-1$ 可丢弃，末态等价于 $|0\rangle|-\rangle$。

### 4.3 例 3：$f\equiv0$ 与 $f(x)=1-x$ 的对照

**题目**：分别写出两种 $f$ 的 $U_f$ 矩阵，并求 Deutsch 末态。

**（a）$f\equiv0$**：$U_f|x\rangle|y\rangle=|x\rangle|y\rangle$，故
$$U_f=I_4=\begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&1&0\\0&0&0&1\end{pmatrix}.$$
初态 $|+\rangle|-\rangle$ 经过 $U_f$ 不变，仍是 $|+\rangle|-\rangle$；对第一寄存器作用 $H$ 得 $|0\rangle|-\rangle$。测量得 $0$，$b=0\oplus0=0$。$\checkmark$

**（b）$f(x)=1-x$**：$f(0)=1$、$f(1)=0$。$U_f|x\rangle|y\rangle=|x\rangle|y\oplus(1-x)\rangle$，逐列计算：
$$|00\rangle\mapsto|01\rangle,\quad|01\rangle\mapsto|00\rangle,\quad|10\rangle\mapsto|10\rangle,\quad|11\rangle\mapsto|11\rangle,$$
故
$$U_f=\begin{pmatrix}0&1&0&0\\1&0&0&0\\0&0&1&0\\0&0&0&1\end{pmatrix}=|0\rangle\langle0|\otimes X+|1\rangle\langle1|\otimes I.$$
这是「白点受控」的反控制 CNOT。相位反冲：
$$U_f|0\rangle|-\rangle=(-1)^{1}|0\rangle|-\rangle=-|0\rangle|-\rangle,\qquad U_f|1\rangle|-\rangle=(-1)^{0}|1\rangle|-\rangle=+|1\rangle|-\rangle.$$
故
$$|\psi_2\rangle=\frac{1}{\sqrt2}\big(-|0\rangle+|1\rangle\big)|-\rangle=-\frac{1}{\sqrt2}\big(|0\rangle-|1\rangle\big)|-\rangle=-|-\rangle|-\rangle.$$
对第一寄存器作用 $H$：$H|-\rangle=|1\rangle$，得 $-|1\rangle|-\rangle$。测量得 $1$，$b=1\oplus0=1$。$\checkmark$

**四种 $f$ 的统一结果**：

- $f\equiv0$：$b=0$，末态 $|0\rangle|-\rangle$；
- $f\equiv1$：$b=0$，末态 $-|0\rangle|-\rangle$；
- $f(x)=x$：$b=1$，末态 $|1\rangle|-\rangle$；
- $f(x)=1-x$：$b=1$，末态 $-|1\rangle|-\rangle$。

四种情形都满足「$b=0$ 得 $|0\rangle$、$b=1$ 得 $|1\rangle$」，符号差异全部是整体相位。这是对「算法只输出 $b$」最直接的验证。

### 4.4 例 4：$n=2$、$f(x_1x_2)=x_1$ 的 Deutsch–Jozsa 验证

**题目**：$n=2$，$f(x_1x_2)=x_1$（真值表 $f(00)=0,f(01)=0,f(10)=1,f(11)=1$）。写出线路各阶段的态，验证测得 $|00\rangle$ 的概率为 0。

**思路**：先算 $H^{\otimes2}|00\rangle$，再逐分支相位反冲，最后用引理 1.11 做 $H^{\otimes2}$。

**板书过程**：

**第 1 步**：
$$|\psi_1\rangle=H^{\otimes2}|00\rangle|-\rangle=\frac12\big(|00\rangle+|01\rangle+|10\rangle+|11\rangle\big)|-\rangle.$$

**第 2 步**：$f=1$ 的分支是 $|10\rangle,|11\rangle$，相位反冲把它们翻号：
$$|\psi_2\rangle=\frac12\big(|00\rangle+|01\rangle-|10\rangle-|11\rangle\big)|-\rangle.$$
注意这里不能直接测：四个结果的概率仍是 $1/4$，相位不可见。

**第 3 步**：把第一寄存器因式分解，
$$\frac12\big(|00\rangle+|01\rangle-|10\rangle-|11\rangle\big)=\frac{1}{\sqrt2}\big(|0\rangle-|1\rangle\big)\otimes\frac{1}{\sqrt2}\big(|0\rangle+|1\rangle\big)=|-\rangle\otimes|+\rangle.$$
对两个比特作用 $H^{\otimes2}$：$H|-\rangle=|1\rangle$、$H|+\rangle=|0\rangle$，故
$$|\psi_3\rangle=|10\rangle|-\rangle.$$

**答案**：测量第一寄存器必得 $10$，不是 $00$，故判定为平衡。测得 $|00\rangle$ 的概率为 $|c_0|^2=0$。$\checkmark$

**用公式核对**：
$$c_0=\frac14\sum_x(-1)^{f(x)}=\frac14\big(1+1-1-1\big)=0.$$
又 $c_{10}=\frac14\sum_x(-1)^{f(x)+x\cdot y}$，取 $y=10$ 即 $y_1=1,y_2=0$，$x\cdot y=x_1$，于是 $f(x)+x\cdot y=x_1+x_1=0\pmod2$，四项全为 $+1$，$c_{10}=\frac14\cdot4=1$。与末态 $|10\rangle$ 一致。$\checkmark$

**变式**：若 $f\equiv0$，第 2 步没有任何翻号，第 3 步 $H^{\otimes2}$ 把 $|+\rangle|+\rangle$ 送回 $|00\rangle$，必测得 $00$，判定为常值。

### 4.5 例 5：Grover，$N=4$、$\omega=3$

**题目**：$n=2$、$N=4$，目标 $\omega=3$（二进制 $11$）。从 $|s\rangle$ 出发做一次 Grover 迭代，求末态与成功概率。

**板书过程**：

**第 1 步：初态。**
$$|s\rangle=H^{\otimes2}|00\rangle=\frac12\big(|0\rangle+|1\rangle+|2\rangle+|3\rangle\big),$$
振幅向量 $\big(\tfrac12,\tfrac12,\tfrac12,\tfrac12\big)$。

**第 2 步：标记 $O_\omega$。** 把 $|3\rangle$ 的振幅翻号：
$$\Big(\tfrac12,\ \tfrac12,\ \tfrac12,\ -\tfrac12\Big).$$
四个结果的概率仍是 $\big(\tfrac14,\tfrac14,\tfrac14,\tfrac14\big)$——标记本身不改变测量分布。如果此刻就测，什么信息也拿不到。

**第 3 步：扩散 $D$。** 先算振幅平均
$$\bar a=\frac14\left(\frac12+\frac12+\frac12-\frac12\right)=\frac14\cdot1=\frac14,$$
故 $2\bar a=\frac12$。逐项镜像 $a_x\mapsto2\bar a-a_x$：
$$a'_0=\frac12-\frac12=0,\quad a'_1=\frac12-\frac12=0,\quad a'_2=\frac12-\frac12=0,\quad a'_3=\frac12-\left(-\frac12\right)=1.$$
于是
$$|\psi_1\rangle=|3\rangle,$$
一次迭代就精确命中目标，成功概率为 1。

**用公式核对**：$\alpha=\arcsin\frac{1}{\sqrt4}=\arcsin\frac12=\frac{\pi}{6}$；$k=1$ 时 $(2k+1)\alpha=3\cdot\frac{\pi}{6}=\frac{\pi}{2}$，故 $P_1=\sin^2\frac{\pi}{2}=1$。$\checkmark$

**若迭代两次会怎样**：$(2\cdot2+1)\alpha=5\cdot\frac{\pi}{6}=\frac{5\pi}{6}$，$P_2=\sin^2\frac{5\pi}{6}=\frac14$。成功率从 1 掉到 $1/4$——这就是「迭代过头」。$\checkmark$

### 4.6 例 6：Grover，$N=10^6$ 的迭代次数

**题目**：$N=10^6$（约 $2^{20}$），求最优迭代次数，并与经典穷举比较。

**板书过程**：
$$\alpha=\arcsin\frac{1}{\sqrt N}=\arcsin\frac{1}{1000}\approx10^{-3}\ \text{rad}.$$
$$k_{\text{opt}}\approx\frac{\pi}{4\alpha}-\frac12\approx\frac{3.1416}{4\times10^{-3}}-0.5\approx785.4-0.5\approx785.$$
取整得 $k_{\text{opt}}=785$，总查询次数约 $786$。

**与经典比较**：经典穷举的最坏情形是 $N=10^6$ 次，期望是 $N/2=5\times10^5$ 次。比值
$$\frac{10^6}{786}\approx1272\approx\frac{\sqrt N}{\pi/4},$$
正是 $\sqrt N$ 加速的具体数字；按期望比则是 $5\times10^5/786\approx636$。

**几何感受**：$\alpha\approx10^{-3}$ rad $\approx0.057^\circ$，初态几乎与 $|\omega\rangle$ 垂直；每次迭代只把「指针」拨动 $2\alpha\approx0.115^\circ$，拨 785 次才转过约 $90^\circ$。

### 4.7 例 7：含黑箱的复杂度计数（讲义练习 2）

**题目**：Deutsch 线路为「$H\otimes H$（两个比特）→ $U_f$（内部含 $C_f$ 个门、深度 $d_f$）→ 第一比特上 $H$ → 测量」。分别给出（a）门复杂度；（b）线路深度；（c）查询复杂度。

**板书过程**：
（a）门数：两个制备 Hadamard $+$ 黑箱内部 $C_f$ $+$ 一个读出 Hadamard，共
$$2+C_f+1=C_f+3.$$
（b）深度：两个制备 Hadamard 作用在不同比特上，可并行，算 1 层；黑箱 $d_f$ 层；读出 Hadamard 算 1 层，共
$$1+d_f+1=d_f+2.$$
（c）查询复杂度：只调用一次 $U_f$，为 $1$。

**答案**：$C_f+3$、$d_f+2$、$1$。

## 5. 易错点与反例

### 5.1 把整体相位当信息（三个「负号」不分）

**错法**：看到 $|\psi_2\rangle=\frac{(-1)^{f(0)}}{\sqrt2}(|0\rangle+(-1)^b|1\rangle)|-\rangle$，把 $(-1)^{f(0)}$ 当成答案的一部分，或者反过来把 $(-1)^b$ 当成整体相位丢掉。

**错在哪**：$(-1)^{f(0)}$ 是整个态的共同因子，$|\psi\rangle$ 与 $-|\psi\rangle$ 描述同一物理态，测量分布完全相同；$(-1)^b$ 是两个分支之间的相对符号，经过 Hadamard 后决定末态是 $|0\rangle$ 还是 $|1\rangle$。

**正确做法**：判别口诀——这个负号是「整个态」的还是「某几个分量相对另几个分量」的？前者可丢，后者是全部信息。本章三个负号的归属见 §1.6：$(-1)^{f(0)}$ 整体、$(-1)^b$ 相对、$O_\omega$ 的负号相对。

**反例**：若把 $(-1)^b$ 当整体相位丢掉，则无论 $b=0$ 还是 $b=1$，末态都被算成 $|+\rangle$，再过 $H$ 都得 $|0\rangle$，算法永远输出 0——对 $f(x)=x$ 这样的函数直接判错。

### 5.2 把扩散算子 $D$ 当投影

**错法**：写 $D=2|s\rangle\langle s|-I$ 后，套用投影的性质 $D^2=D$，或者认为 $D$ 的本征值是 $0,1$。

**错在哪**：投影满足 $P^2=P$、本征值 $0/1$；而 $D^2=I$、本征值 $\pm1$。$D$ 是反射（可逆、对合），不是投影。两者只差一个符号，但性质完全不同。

**正确做法**：记住 $D|s\rangle=|s\rangle$、$D|v\rangle=-|v\rangle$（$v\perp s$），以及 $D^\dagger=D$、$D^2=I$。老师课上专门纠正过这个口误：「关于 $|s\rangle$ 这面镜子照一下，照两次回到原处」。

**反例**：若误以为 $D^2=D$，则会推出「迭代两次等于迭代一次」，Grover 的旋转图像整个崩塌，$P_k$ 的公式也不可能推对。

### 5.3 把层数当门数

**错法**：看到三个并排的 Hadamard，就在深度里记 3。

**错在哪**：深度数的是「并行分层后的层数」，不是门的个数。三个作用在不同比特上的 Hadamard 互不依赖，可以同时执行，只算 1 层。

**正确做法**：先画时间线，把能并行的门归为一层；门复杂度逐个计数，深度按层计数。Deutsch 线路：门数 $C_f+3$，深度 $d_f+2$，二者一般不等。

**反例**：$n$ 个比特的 $H^{\otimes n}$，门数是 $n$，深度是 1。若把深度记成 $n$，会高估相干时间需求 $n$ 倍。

### 5.4 只报查询复杂度不报黑箱代价

**错法**：写「本算法查询复杂度为 1，因此优于经典」。

**错在哪**：查询复杂度只是一个加项，总复杂度是 $Q\cdot C_f+G_{\text{non}}$。若 $C_f$ 关于问题规模很大（例如 $N$ 的多项式），查询次数再少也可能毫无优势。

**正确做法**：规范写法是「对 oracle $U_f$ 的查询复杂度为 $k$，$U_f$ 的构造代价为 $C_f$」，两句同时出现；比较算法时说明按哪个参数（$n$ 还是 $N$）比较。

**反例**：某算法查询一次，但黑箱内部需要 $O(N)$ 个门；经典算法查询 $O(\log N)$ 次、每次 $O(1)$ 门。前者查询复杂度 1 远小于后者，总复杂度却更差。

### 5.5 Grover 迭代次数取大

**错法**：认为「多迭代几次总不会更差」，把 $k$ 取得远大于 $k_{\text{opt}}$。

**错在哪**：$P_k=\sin^2((2k+1)\alpha)$ 是周期振荡的拱形函数，不是单调递增。$(2k+1)\alpha$ 越过 $\pi/2$ 后成功率下降；取到 $(2k+1)\alpha=\pi$ 时成功率精确为 0。

**正确做法**：先由 $N$ 算 $\alpha=\arcsin(1/\sqrt N)$，再取 $k_{\text{opt}}=\operatorname{round}\left(\frac{\pi}{4\alpha}-\frac12\right)$。$N=4$ 时取 1（两次迭代会掉到 $1/4$，见 §4.5）。

### 5.6 忘记「唯一解」这一良定义假设

**错法**：对「有 0 个解」或「有多个解」的实例套用 $O(\sqrt N)$ 的结论。

**错在哪**：Grover 的分析以「恰好一个 $\omega$ 使 $f(\omega)=1$」为前提。无解时算法输出任意结果都可能，多解时振幅放大的对象不是一个分量而是多个，$\sin\alpha=1/\sqrt N$ 的推导不再成立。

**正确做法**：陈述结论时写清「在唯一解假设下」；做题时先检查题目是否给了这个承诺。多解情形有推广版本（$\sin\alpha=\sqrt{k/N}$，$k$ 为解的个数），但那是另一个公式。

### 5.7 把 $(-1)^{f(1)-f(0)}$ 推成错误的符号

**错法**：写成 $(-1)^{f(1)-f(0)}=(-1)^{f(1)}(-1)^{-f(0)}$ 后，把 $(-1)^{-f(0)}$ 当成 $(-1)^{f(0)}$ 的反号，得到错误结论；或者把指数直接当成普通整数差，忘了模 2。

**错在哪**：$f$ 只取 $0,1$，$f(1)-f(0)\in\{-1,0,1\}$；$(-1)^{-1}=-1=(-1)^{1}$，所以「差」与「和」同奇偶、与「异或」也同奇偶。逐项验证四种组合即可确认
$$(-1)^{f(1)-f(0)}=(-1)^{f(1)+f(0)}=(-1)^{f(0)\oplus f(1)}.$$

**正确做法**：不要做「减法」，直接在指数上换成 $f(0)\oplus f(1)$（模 2 加法），并记住 $(-1)^{-1}=-1$ 而不是 $+1$。

### 5.8 在 Deutsch–Jozsa 中把「概率为 0」读成「不可能发生」

**错法**：认为「$P(|0\rangle^{\otimes n})=0$ 只是理论上概率小，实际可能测到」。

**错在哪**：$c_0=0$ 是精确的代数结论（$\frac N2-\frac N2=0$），不是近似。在理想线路、承诺成立的条件下，测得全零的事件概率严格为 0，不是「很小」。

**正确做法**：区分「概率为 0」与「概率很小」。前者是确定性的排除，后者才需要重复实验。Deutsch–Jozsa 是确定性算法，一次测量即可。

### 5.9 测量对象弄错：测辅助比特，或误以为 $U_f$ 的形状固定

**错法**：在 Deutsch 线路末端测第二个比特想读出答案，或认为算法依赖 $U_f$ 的某个矩阵形状。

**错在哪**：辅助比特始终是 $|-\rangle$，测它只能得到 0/1 各半；而 $U_f$ 的形状完全由 $f$ 决定（四种 $f$ 给出四个不同矩阵），算法只依赖映射、不依赖形状。

**正确做法**：测前 $n$ 个比特；按 $|x\rangle|y\rangle\mapsto|x\rangle|y\oplus f(x)\rangle$ 做代数推导，把 $U_f$ 当黑箱。

## 6. 考点清单

### 6.1 【课堂强调】老师明确点名

- **相位反冲的完整推导**（含 $f(x)=0$ 与 $f(x)=1$ 两种分类）。老师强调分类那一步不能省：$|1\oplus f(x)\rangle$ 在两种情形下顺序相反，跳过就容易把结论记反。题型：大题推导、填空。
- **整体相位与相对相位的区分**。老师反复强调「$(-1)^{f(0)}$ 是整体相位，不影响测量统计」「$(-1)^b$ 才是答案」。题型：判断、简答、纠错。
- **复杂度三指标与「查询复杂度方便但不充分」**。老师说比较算法前必须先说清「你在数什么」，并主动指出查询复杂度的软肋。题型：概念辨析、给线路数三个量、论述查询复杂度的局限。
- **$D$ 不是投影**。老师专门纠正过这个口误。题型：判断、性质证明（$D^\dagger=D$、$D^2=I$）。
- **Grover 的几何图像**。老师称其为「全课最漂亮的一段」，并要求能口述「两次反射等于旋转 $2\alpha$」。题型：画图说明、推导旋转角。
- **迭代过头**。老师直接说这是 Grover 的弊端，算法必须按 $N$ 算迭代次数。题型：计算 $P_k$、说明为何不能多迭代。
- **读图与画图是互逆的两件事**。老师特别提醒方向性，但本课程只要求读图。题型：给映射写矩阵、给线路写输入输出关系。

### 6.2 【复习推断】可能出现的题型

以下是基于讲义结构与例题的推断，不是老师原话：

- **Deutsch 线路逐步推导**：给定四种 $f$ 之一，写出 $|\psi_0\rangle$ 到 $|\psi_3\rangle$，并验证 $b$。几乎必考，因为讲义把四种情形都列了矩阵。
- **相位反冲的变形**：把辅助比特换成 $|0\rangle$ 或 $|+\rangle$，问能否反冲、为什么。考的是「$|-\rangle$ 是 $X$ 的本征态」这一机制。
- **Deutsch–Jozsa 的 $c_0$ 计算**：给 $n=2$ 或 $n=3$ 的具体 $f$，算 $c_0$ 并判断常值/平衡。计算量小，适合大题第一问。
- **复杂度计数**：给一张线路图，分别报门数、深度、查询次数，并用 $O,\Theta$ 写量级。讲义练习 2 是原型。
- **Grover 的手算迭代**：$N=4$ 的振幅向量演化（标记—平均—镜像），并用 $P_k$ 公式核对。讲义把它留作课堂练习 C。
- **$k_{\text{opt}}$ 的估算**：给 $N=10^6$ 或 $N=1024$，算 $\alpha$、$k_{\text{opt}}$、总查询次数，并与经典比较。
- **三种负号的辨析**：给一个中间态，问哪个负号可丢、为什么。

### 6.3 三个算法的一页对照

| 项目 | Deutsch | Deutsch–Jozsa | Grover |
|---|---|---|---|
| 解决的问题 | 判断 $f(0)=f(1)$ 是否成立 | 判断 $f$ 常值还是平衡 | 在 $N$ 个标签中定位唯一 $\omega$ |
| 量子查询次数 | $1$ | $1$ | $k_{\text{opt}}+1\approx\frac{\pi}{4}\sqrt N$ |
| 经典查询次数 | $2$ | $2^{n-1}+1$ | $\Theta(N)$ |
| 核心机制 | 相位反冲 $+$ 末位 Hadamard | 相位反冲 $+$ $n$ 位 Hadamard | 两次反射 $=$ 旋转 $2\alpha$ |
| 成功概率 | $1$（确定性） | $1$（确定性） | $\sin^2((2k+1)\alpha)$（概率性） |
| 潜在风险 | 无 | 承诺必须成立 | 迭代过头成功率下降 |

**三者的共同骨架**：
1. 都先把 $|0\rangle^{\otimes n}$ 用 Hadamard 打成均匀叠加，一次性「同时问」所有标签；
2. 都用相位反冲把 $f$ 的取值搬成相对相位，而不是去读辅助比特；
3. 都靠最后的干涉把相对相位转成可测的振幅差——Deutsch 只用一次 Hadamard，Grover 要用约 $\frac{\pi}{4}\sqrt N$ 次迭代把这个差放大到 $O(1)$。

所以「量子加速」从来不是「并行算出全部答案」，而是「让错误答案的振幅相互抵消」。

**用数字感受量级（讲义附录 E 的整理）**：

| $n$ | $N=2^n$ | DJ 经典下界 | DJ 量子 | Grover 经典 | Grover 量子 |
|---|---|---|---|---|---|
| 4 | 16 | 9 | 1 | 16 | 3 |
| 10 | 1024 | 513 | 1 | 1024 | 25 |
| 20 | 1048576 | 524289 | 1 | 1048576 | 804 |

Deutsch–Jozsa 的查询次数与 $n$ 无关，这是指数加速；Grover 只把查询次数从 $N$ 压到约 $\frac{\pi}{4}\sqrt N$，从 $N$ 看是平方级加速，从比特数 $n$ 看则只是 $2^n$ 到 $2^{n/2}$。所以「量子加速」必须说清楚按哪个参数比，否则「指数加速」这句话会被滥用。

### 6.4 从本章通向后续内容（讲义 §4.5 的整理）

本章的三件工具在后续算法中反复出现：HHL 解 $Ax=b$ 时对条件数 $\kappa$ 的 $O(\kappa)$ 依赖提醒我们「常数要吃清楚」；量子相位估计把相位反冲推广到整段相位 $e^{2\pi i\varphi}$，再用逆 Fourier 变换读出 $\varphi$ 的二进制位；复杂度账本则进一步细分到单/双比特门数、深度与 $T$ 门数。

## 7. 三分钟自测

**1.** 用对手法证明：经典确定性算法判定 $f(0)\oplus f(1)$ 至少需要 2 次查询。

> 答案要点：假设只查一次。若查 $x=0$ 得 $f(0)=0$，则 $f\equiv0$（$b=0$）与 $f(0)=0,f(1)=1$（$b=1$）都与该结果一致，无法判定；其余情形对称。故一次不够，而两次（问 $f(0)$、$f(1)$）够用。

**2.** 写出相位反冲的完整推导，并说明为什么必须对 $f(x)=0$ 与 $f(x)=1$ 分类讨论。

> 答案要点：展开 $|-\rangle=\frac{1}{\sqrt2}(|0\rangle-|1\rangle)$，用线性性得 $\frac{1}{\sqrt2}(|x\rangle|f(x)\rangle-|x\rangle|1\oplus f(x)\rangle)$；$f=0$ 时为 $|x\rangle(|0\rangle-|1\rangle)/\sqrt2$，$f=1$ 时为 $|x\rangle(|1\rangle-|0\rangle)/\sqrt2=-|x\rangle|-\rangle$。分类必要，因为 $|1\oplus f(x)\rangle$ 在两种情形下分别是 $|1\rangle$ 与 $|0\rangle$，减号两边顺序相反，负号由此产生。

**3.** Deutsch 线路中 $(-1)^{f(0)}$ 与 $(-1)^b$ 分别是什么相位？哪个可以丢弃？

> 答案要点：$(-1)^{f(0)}$ 是整个态的共同因子（整体相位），不可观测，可以丢弃；$(-1)^b$ 是 $|0\rangle$ 与 $|1\rangle$ 两个分支之间的相对符号，经过第二次 Hadamard 决定输出 $|0\rangle$ 还是 $|1\rangle$，不能丢。

**4.** 证明 Deutsch–Jozsa 中 $c_0=\frac1N\sum_x(-1)^{f(x)}$，并由此说明常值/平衡的判定。

> 答案要点：第二次 $H^{\otimes n}$ 后 $|y\rangle$ 的振幅为 $c_y=\frac1N\sum_x(-1)^{f(x)+x\cdot y}$；取 $y=0$ 得 $c_0=\frac1N\sum_x(-1)^{f(x)}=\frac1N(\#\{f=0\}-\#\{f=1\})$。常值时 $|c_0|=1$，必测全零；平衡时 $c_0=0$，必不测全零。

**5.** 一条线路：$H\otimes H\to U_f$（内部 $C_f$ 个门、深度 $d_f$）$\to$ 第一比特 $H\to$ 测量。分别写出其门复杂度、深度、查询复杂度。

> 答案要点：门数 $C_f+2+1=C_f+3$；深度 $1+d_f+1=d_f+2$（两个制备 $H$ 并行）；查询复杂度 $1$。

**6.** $N=4$、$\omega=2$ 时做一次 Grover 迭代，写出振幅演化并求成功率。

> 答案要点：初态 $(1/2,1/2,1/2,1/2)$；标记后 $(1/2,1/2,-1/2,1/2)$；平均 $\bar a=1/4$，$2\bar a=1/2$；扩散后 $(0,0,1,0)=|2\rangle$，成功率 1。公式核对：$\alpha=\pi/6$，$(2\cdot1+1)\alpha=\pi/2$，$P_1=1$。

**7.** 为什么 Grover 的迭代次数不能「越多越好」？给出 $N=4$ 时迭代 1 次与 2 次的成功率。

> 答案要点：$P_k=\sin^2((2k+1)\alpha)$ 是周期振荡函数，越过 $\pi/2$ 后下降。$N=4$ 时 $\alpha=\pi/6$：$k=1$ 时 $3\alpha=\pi/2$，$P=1$；$k=2$ 时 $5\alpha=5\pi/6$，$P=1/4$。

<!-- 关键词：Deutsch 算法 Deutsch algorithm、相位反冲 phase kickback、Hadamard 干涉 Hadamard interference、Deutsch-Jozsa 算法、常值函数 constant function、平衡函数 balanced function、量子查询 query operator、oracle 黑箱、酉性 unitarity、整体相位 global phase、相对相位 relative phase、均匀叠加 uniform superposition、张量积 tensor product、计算基 computational basis、门复杂度 gate complexity、线路深度 circuit depth、查询复杂度 query complexity、渐进记号 asymptotic notation、Grover 搜索 Grover search、标记算子 marking operator、扩散算子 diffusion operator、关于均值翻转 inversion about the mean、振幅放大 amplitude amplification、两次反射 two reflections、旋转 two-alpha rotation、最优迭代次数 optimal iteration、迭代过头 overshoot、唯一解假设 unique solution、量子加速 quantum speedup、CNOT 受控非 -->
