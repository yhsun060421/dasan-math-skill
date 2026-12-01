# 第4章 Grover 搜索与振幅放大

> 适用课程：量子计算的数学基础与科学计算 ｜ 对应：第4次课（Grover、振幅放大与 QFT） ｜ 关键词：Grover 搜索、相位标记、扩散算符、振幅放大 AA、最优迭代次数、二次加速、Hadamard 检验、SWAP 检验、量子傅里叶变换

## 0. 本章地图

本章只回答一个问题：在没有结构的 $N$ 个候选里找出唯一目标，量子计算机凭什么只要 $O(\sqrt N)$ 次查询？答案是一条三步流水线：先把答案“写进相位”（标记），再把相位差“转成振幅差”（放大），最后干涉后测量（读出）。标记与放大各自是一次反射，两次反射合成一次旋转，旋转角 $2\alpha$ 由 $\sin\alpha=1/\sqrt N$ 决定；转够 $k^\star\approx\frac{\pi}{4}\sqrt N$ 次，目标振幅接近 1。把“初态必须是均匀叠加”这个前提拆掉，就得到振幅放大（amplitude amplification, AA）：任意制备线路 $A$、任意成功概率 $p$，同样两次反射把代价从 $1/p$ 降到 $1/\sqrt p$，而 Grover 只是 $p=1/N$ 的特例。本讲最后补两个“读出”工具：Hadamard 检验把复数 $\langle\psi|U|\psi\rangle$ 编码成辅助比特的测量频率，量子傅里叶变换（quantum Fourier transform, QFT）把相位编码进振幅，并把门数从 $O(N^2)$ 降到 $O(\log^2 N)$。

### 一条主线：标记、放大、读出

这条主线可以压缩成一句话：**不去读 $f(x)$，而是让 $f(x)$ 改相位；再把相位差变成振幅差；最后用测量读出振幅。**

1. **标记（phase marking）**：黑箱算符 $U_\omega$ 把目标态 $|\omega\rangle$ 的相位翻成负号，其余基态不动。这是第一次反射。
2. **放大（amplification）**：再做一次关于均匀叠加态 $|s\rangle$ 的反射 $D$。这一步把“只有一个负号”的相位差，转化成“目标振幅变大、其余振幅变小”的振幅差。这是第二次反射。
3. **读出**：两次反射合成一次固定角度的旋转，转够次数后测量，以接近 1 的概率得到 $\omega$。

教师开场给出的动机是：经典做法只能一个一个查，复杂度是大 $N$；Grover 算法把复杂度降到 $\sqrt N$。这里要立刻记住一个用词：这是**平方根加速（quadratic speedup）**，不是指数加速。

为什么必须两次反射：一次反射只改符号、不改概率，只有两次反射合成旋转，才能把相位差转成振幅差。所以“标记”与“扩散”缺一不可，顺序也不能反。

### 两次课的知识地图

把本讲所有结论按依赖关系排成一条链，复习时顺着链条回忆即可：

- 问题：$f:\{0,\dots,N-1\}\to\{0,1\}$，恰有一个 $\omega$ 使 $f(\omega)=1$。
- 标记：$U_\omega=I-2|\omega\rangle\langle\omega|$，等价于 $|x\rangle\mapsto(-1)^{f(x)}|x\rangle$。
- 放大：$D=2|s\rangle\langle s|-I$，迭代算符 $G=DU_\omega$。
- 几何：两次反射 $=$ 旋转 $2\alpha$，其中 $\sin\alpha=1/\sqrt N$。
- 闭式：$G^k|s\rangle=\cos((2k+1)\alpha)|r\rangle+\sin((2k+1)\alpha)|\omega\rangle$。
- 成功概率：$p_k=\sin^2((2k+1)\alpha)$。
- 最优步数：$k^\star=\operatorname{round}\left(\frac{\pi}{4\alpha}-\frac12\right)\approx\frac{\pi}{4}\sqrt N$。
- 成功率下界：$p_{k^\star}\ge 1-\frac1N$，故只需 $O(1)$ 次重复。
- 抽象化：把 $H^{\otimes n}$ 换成任意 $A$、把 $1/N$ 换成任意 $p$，得到振幅放大，代价 $O(1/\sqrt p)$ 次调用 $A$。
- 读出：Hadamard 检验读出 $\langle\psi|U|\psi\rangle$ 的实部与虚部；SWAP 检验读出 $|\langle\phi|\psi\rangle|^2$。
- 下一步：QFT 把 $N^2$ 的门数降为 $\log^2 N$，并把相位信息编码进振幅。

把这条链再抽象一层，就是老师收尾时的那张图：标记把答案写进相位，放大把相位差转成振幅差，读出用干涉把振幅差变成频率；抽象化以后，任意 $A|0\rangle$ 与任意 $p$ 都适用 AA，代价从 $1/p$ 降到 $1/\sqrt p$；QFT 则把 $O(N^2)$ 降到 $O(\log^2N)$，为相位估计与解线性方程组提供工具。

### 符号约定

全章统一使用下列记号，读到后面若忘记含义，回到这里查：

- $N=2^n$，$n$ 为量子比特数；$\{|0\rangle,|1\rangle,\dots,|N-1\rangle\}$ 为计算基（computational basis）。
- $|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt N}\sum_{x=0}^{N-1}|x\rangle$ 为均匀叠加态（uniform superposition）。
- $\omega$ 为唯一的目标下标，$|\omega\rangle$ 为目标态；**注意** $\omega_N=e^{2\pi i/N}$ 是 $N$ 次单位根，两者字形相同、含义完全不同，后文一律用下标 $N$ 区分。
- $|r\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\ne\omega}|x\rangle$ 为非目标子空间上的均匀叠加态。
- $\alpha\in(0,\pi/2)$ 为 $|s\rangle$ 与 $|r\rangle$ 的夹角，满足 $\sin\alpha=1/\sqrt N$。
- $G=DU_\omega$ 为 Grover 迭代算符（Grover iterate）。
- $\bar a=\frac1N\sum_x a_x$ 为振幅的平均值（带符号），$a_x=\langle x|\psi\rangle$ 为第 $x$ 个振幅。
- 振幅放大中：$|\psi\rangle=A|0\rangle$，$p$ 为成功概率，$\Pi_1$ 为成功子空间投影，$\sin\theta=\sqrt p$。
- $F_N$ 为 QFT 矩阵，$(F_N)_{kj}=\frac{1}{\sqrt N}\omega_N^{jk}$；$z=\langle\psi|U|\psi\rangle$ 为 Hadamard 检验要估计的复数。
- 复杂度一律先说清楚口径：**查询复杂度（query complexity）**数的是黑箱调用次数，**门复杂度（gate complexity）**数的是基本门个数。

## 1. 核心概念

### 1.1 Grover 搜索问题：从 N 个箱子中找出唯一的目标

**人话**：桌上 $N$ 个一模一样的盒子，只有一个里面有奖品。你可以打开盒子问“这个是不是奖品”，但每次只能问一个；经典办法最坏要开 $N$ 个，Grover 只要开大约 $\sqrt N$ 次“量子问法”。

**严格定义（Grover 搜索问题）**：给定函数

$$f:\{0,1,\dots,N-1\}\to\{0,1\},$$

已知它满足“恰有一个”下标使函数值为 1，即存在唯一的 $\omega\in\{0,\dots,N-1\}$ 使 $f(\omega)=1$，而对所有 $x\ne\omega$ 有 $f(x)=0$。要求找出这个 $\omega$。

用示性函数写就是

$$f(x)=\delta_{x,\omega}=\begin{cases}1,&x=\omega,\\ 0,&x\ne\omega.\end{cases}$$

**复杂度的对比（本讲第一个必考结论）**：经典计算机只能逐个查询 $f(0),f(1),\dots$，最坏情形查 $N$ 次；若目标等可能地出现在第 1 到第 $N$ 个位置，查询次数为 $1,2,\dots,N$，平均 $\frac{1+2+\cdots+N}{N}=\frac{N+1}{2}$ 次，故复杂度为 $\Theta(N)$。Grover 算法只需要 $O(\sqrt N)$ 次对黑箱 $U_\omega$ 的查询，这叫二次加速。

这里的“查询”是唯一的成本模型：每次调用黑箱算一次，比较、异或等经典操作不计。正因为只允许查询，经典算法才没有捷径——$f$ 可以是任意的示性函数，没有可用的代数结构；在经典判定树模型下，$N$ 次查询的下界是紧的。Grover 的意义就在于：即使 $f$ 完全无结构，量子查询也能把 $N$ 开一个根号。

**最小例子**：$N=4$，$f(0)=f(1)=f(2)=0$、$f(3)=1$。经典最坏问 4 次、平均 2.5 次；Grover 只需 1 次迭代即可精确得到 $x=3$（见 4.1 节）。

**为什么是 $\sqrt N$ 而不是 $\log N$**：量子搜索只能靠“振幅放大”把目标概率从 $1/N$ 抬到 1，每次旋转固定角度 $2\alpha\approx2/\sqrt N$，所以要约 $\sqrt N$ 步。这里没有 Shor 算法那种可利用的代数结构（周期、因子分解），因此不可能做到 $\log N$。

**常见误解**：

- 把 $\sqrt N$ 说成“指数加速”。指数加速是 $N^2\to\log^2 N$ 这种量级（QFT），Grover 只是把 $N$ 开了一个根号。
- 以为 Grover 能“读出” $f$ 的结构。Grover 只调用黑箱，不假设 $f$ 有任何可代数化的结构；正因如此它才适用于无序搜索。
- 以为“唯一解”只是方便叙述。唯一解是推导中 $\sin\alpha=1/\sqrt N$ 的前提；多解时公式要改（见 5.13 的【补充】）。

### 1.2 相位标记算符 Uω：把答案写进相位

**人话**：我们不去改变“哪个盒子有奖品”的概率，而是给目标盒子盖一个“负号印章”。概率分布一点没变，但相位里已经藏了答案。

**严格定义（相位标记，phase oracle）**：定义算符 $U_\omega$ 在计算基上的作用为

$$U_\omega|x\rangle=(-1)^{f(x)}|x\rangle,\qquad x=0,1,\dots,N-1. \tag{1}$$

即目标态获得一个负号，非目标态符号不变。它在计算基下的矩阵形式是

$$U_\omega=I-2|\omega\rangle\langle\omega|. \tag{2}$$

**为什么 (2) 与 (1) 等价**：取基向量 $|x\rangle$ 分两种情形。

- $x=\omega$：利用 $\langle\omega|\omega\rangle=1$，
$$(I-2|\omega\rangle\langle\omega|)|\omega\rangle=|\omega\rangle-2|\omega\rangle\cdot 1=-|\omega\rangle=(-1)^{f(\omega)}|\omega\rangle.$$
- $x\ne\omega$：利用正交性 $\langle\omega|x\rangle=0$，
$$(I-2|\omega\rangle\langle\omega|)|x\rangle=|x\rangle-0=|x\rangle=(-1)^{f(x)}|x\rangle.$$

两种情形都吻合，故 (2) 成立。这个验证要能默写，它是所有后续矩阵计算的起点。为什么只验证基向量就够：算符对任意叠加态的作用由线性性唯一确定；在计算基上逐点相等，就在整个空间上相等。

**为什么相位信息“藏得住”**：既然测量分布没变，负号是不是白做了？不是。量子态的信息不只在测量概率里，还在相对相位里；$U_\omega$ 把“哪个是目标”编码进了 $|s\rangle$ 各分量的相对符号，随后的 $D$ 是一次相干操作，能把这个相对符号转成振幅大小。若在标记与扩散之间插入测量，相位信息就丢了，所以两步之间绝不能测量。

**几何意义（第一次反射）**：记非目标子空间上的均匀叠加态

$$|r\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\ne\omega}|x\rangle. \tag{3}$$

则 $\{|r\rangle,|\omega\rangle\}$ 张成一个二维子空间，且

$$U_\omega|r\rangle=|r\rangle,\qquad U_\omega|\omega\rangle=-|\omega\rangle.$$

也就是说，$U_\omega$ 是以 $|r\rangle$ 为镜面的反射：沿 $|r\rangle$ 方向的分量不变，垂直于它的 $|\omega\rangle$ 分量翻号。验证只需注意 $x\ne\omega$ 时 $(-1)^{f(x)}=1$，逐项相加即得 $U_\omega|r\rangle=|r\rangle$。

**最小例子**：$N=4$、$\omega=3$，初态四个振幅都是 $\frac12$。作用 $U_\omega$ 后振幅变成

$$\left(\tfrac12,\ \tfrac12,\ \tfrac12,\ -\tfrac12\right).$$

每个振幅的绝对值仍是 $\frac12$，所以测量分布完全没变——**标记本身不改变成功概率**，这正是需要第二次反射的原因。

**常见误解（老师专门澄清）**：既然写出了 $U_\omega=I-2|\omega\rangle\langle\omega|$，是不是说明 $\omega$ 已知？不是。这个矩阵只是 $U_\omega$ 的数学等价表达式，用来做纸面推导；物理上拿到的只是一个能实现 $|x\rangle\mapsto(-1)^{f(x)}|x\rangle$ 的黑箱线路，内部如何构造我们不知道，也无法从中“读出” $\omega$。因此每一次调用都算一次查询。

【补充】若手上只有“比特翻转”型黑箱 $|x\rangle|-\rangle\mapsto(-1)^{f(x)}|x\rangle|-\rangle$（辅助比特置于 $|-\rangle=(|0\rangle-|1\rangle)/\sqrt2$），把辅助比特接上去再丢弃，就得到相位标记。这是相位 oracle 与比特 oracle 的标准互换，考试若要求“用 $|-\rangle$ 实现 $U_\omega$”可按此作答。

### 1.3 初态制备与扩散算符 D：关于均值的反射

**人话**：第一步把目标振幅翻成负的；第二步把所有振幅对“平均值”做一次镜像，负的那一位就会被抬得最高。

**初态：均匀叠加态**。从 $|0\rangle^{\otimes n}$ 出发，对每一位作用 Hadamard 门 $H$：

$$|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt{2^n}}\sum_{x=0}^{2^n-1}|x\rangle=\frac{1}{\sqrt N}\sum_{x=0}^{N-1}|x\rangle. \tag{4}$$

这个态只需要 $n$ 个 $H$ 门就能制备，与“黑箱” $U_\omega$ 的地位完全不同，务必分清：$|s\rangle$ 是便宜的、已知的；$U_\omega$ 是昂贵的、只能调用的。

**扩散算符（diffusion operator）**：

$$D=2|s\rangle\langle s|-I. \tag{5}$$

它是以 $|s\rangle$ 为镜面的反射。

**D 的两副面孔**：

（a）几何上，设 $|v\rangle=\mu|s\rangle+|s_\perp\rangle$，其中 $\langle s|s_\perp\rangle=0$。则

$$D|v\rangle=2|s\rangle\langle s|v\rangle-|v\rangle=2\mu|s\rangle-\mu|s\rangle-|s_\perp\rangle=\mu|s\rangle-|s_\perp\rangle,$$

沿 $|s\rangle$ 方向不变、垂直方向取负，正是关于 $|s\rangle$ 的镜面反射。

（b）代数上，写出矩阵元

$$\langle x|D|y\rangle=2\langle x|s\rangle\langle s|y\rangle-\langle x|y\rangle=\frac{2}{N}-\delta_{xy}.$$

于是对任意态 $|v\rangle=\sum_y a_y|y\rangle$，

$$\langle x|D|v\rangle=\sum_y\left(\frac2N-\delta_{xy}\right)a_y=\frac2N\sum_y a_y-a_x=2\bar a-a_x. \tag{6}$$

即“每个振幅都变成 $2\bar a-a_x$”——把振幅对均值做镜像翻转。老师板书里那句“两倍的 A 平均减去 A”就是这个式子。

以 $N=4$ 为例，$D$ 在计算基下的矩阵是

$$D=\frac12\begin{pmatrix}-1&1&1&1\\1&-1&1&1\\1&1&-1&1\\1&1&1&-1\end{pmatrix},$$

对角元 $2/N-1=-\frac12$，非对角元 $2/N=\frac12$，可以直接用来核对振幅表。

**线路实现（为什么 D 很便宜）**：利用 $|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}$ 与 $H^\dagger=H$，

$$D=2|s\rangle\langle s|-I=H^{\otimes n}\left(2|0^{\otimes n}\rangle\langle0^{\otimes n}|-I\right)H^{\otimes n}=H^{\otimes n}D_0H^{\otimes n}, \tag{7}$$

其中 $D_0=2|0\cdots0\rangle\langle0\cdots0|-I$。它只对 $|0\cdots0\rangle$ 保持不变、对其余基态翻号；等价地，$D_0$ 与“只给 $|0\cdots0\rangle$ 加负号”的算符 $I-2|0\cdots0\rangle\langle0\cdots0|$ 相差一个全局相位 $-1$，物理上不可区分。后者可用 $X^{\otimes n}$ 加一个多控 $Z$ 门再加 $X^{\otimes n}$ 实现。所以 $D$ 的代价是 $2n$ 个 $H$ 加一个多控门，**不含任何对 $f$ 的查询**。

**最小例子**：$N=4$，$U_\omega$ 之后振幅为 $(\frac12,\frac12,\frac12,-\frac12)$。平均值

$$\bar a=\frac{1+1+1-1}{4}\cdot\frac12=\frac14,\qquad 2\bar a=\frac12.$$

逐位做 $a_x\mapsto 2\bar a-a_x$：

$$a'_0=\tfrac12-\tfrac12=0,\quad a'_1=0,\quad a'_2=0,\quad a'_3=\tfrac12-(-\tfrac12)=1.$$

结果恰好是 $|3\rangle$。这就是“标记 + 扩散”一次就精确命中的原因。

**为什么叫“扩散”**：原本集中在一个基态上的振幅，经 $D$ 后被摊到所有基态上（平均化），再镜像。对均匀初态，$D$ 把负号那一位抬到 $2\bar a+$（负振幅的绝对值），其余压到 $2\bar a-$（正振幅），看起来像“目标从中心向外扩散、其余向目标收缩”。名字是几何直观，不是概率扩散。注意 $D$ 的镜面是 $|s\rangle$，不是 $|0\cdots0\rangle$；线路里的 $D_0$ 只是中间步骤，经过两侧的 $H$ 后才变回关于 $|s\rangle$ 的反射。

**常见误解**：

- 把 $\bar a$ 当成“振幅绝对值的平均”。必须是**带符号**的平均，负号要算进去，否则 $2\bar a$ 会算错。
- 以为 $2\bar a$ 逐位不同。它是所有位置共用的同一个数，只算一次。
- 以为 $D$ 也要调用黑箱。$D$ 只由 $H$ 门与多控门组成，查询次数为零。

### 1.4 二维不变子空间与旋转角 α

**人话**：整个算法看起来在 $N$ 维空间里动，其实从头到尾只在一个二维平面里转圈；转的角度固定，问题只剩“转几圈”。

**二维不变子空间**：定义夹角 $\alpha\in(0,\pi/2)$ 使

$$\sin\alpha=\frac{1}{\sqrt N},\qquad \cos\alpha=\sqrt{\frac{N-1}{N}}=\sqrt{1-\frac1N}. \tag{8}$$

因为 $N\ge2$，$\sin\alpha\in(0,\frac{1}{\sqrt2}]$，故 $\alpha\in(0,\frac{\pi}{4}]$：$N$ 越大，$\alpha$ 越小，单次旋转越小，所需步数越多。

则初态可以精确分解为

$$|s\rangle=\cos\alpha\,|r\rangle+\sin\alpha\,|\omega\rangle. \tag{9}$$

验证：$|r\rangle$ 与 $|\omega\rangle$ 正交且都已归一化，构成二维平面的正交基。把 $|s\rangle$ 投影上去：

$$\langle r|s\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\ne\omega}\frac{1}{\sqrt N}=\frac{N-1}{\sqrt{N-1}\sqrt N}=\sqrt{\frac{N-1}{N}}=\cos\alpha,$$

$$\langle\omega|s\rangle=\frac{1}{\sqrt N}=\sin\alpha.$$

系数平方和 $\cos^2\alpha+\sin^2\alpha=1$，自洽。

**不变性**：$U_\omega$ 在 $|r\rangle,|\omega\rangle$ 上的作用封闭（前者不变、后者翻号）；$D$ 是关于 $|s\rangle$ 的反射，而 $|s\rangle$ 本身就在该平面内，平面内任一向量经 $D$ 仍在平面内。因此 $\operatorname{span}\{|r\rangle,|\omega\rangle\}$ 在 $U_\omega$ 与 $D$ 下都不变，整个算法永远只在这个二维平面内运动。

严格验证：设 $|v\rangle=a|r\rangle+b|\omega\rangle$，则 $U_\omega|v\rangle=a|r\rangle-b|\omega\rangle$ 仍在平面内；$D|v\rangle=2|s\rangle\langle s|v\rangle-|v\rangle$，而 $|s\rangle$ 在平面内，故 $D|v\rangle$ 是平面内向量的线性组合。因此该平面在 $G$ 的任意次幂下都不变，$N$ 维问题严格降为二维，没有任何近似。

**一次迭代 = 旋转 2α**：记

$$G=DU_\omega. \tag{10}$$

在平面内依次做两次反射：$U_\omega$ 关于 $|r\rangle$ 反射，$D$ 关于 $|s\rangle$ 反射。两条反射轴夹角为 $\alpha$，两次反射合成一次旋转，旋转角为 $2\alpha$（严格证明见 2.3）。

直观地看：设 $|s\rangle$ 与 $|r\rangle$ 夹角为 $\alpha$。先关于 $|r\rangle$ 反射，$|s\rangle$ 被送到 $|r\rangle$ 另一侧的 $\alpha$ 处；再关于 $|s\rangle$ 的原方向反射，又被送 $\alpha$；相对原来的 $|s\rangle$，总共偏转 $\alpha+\alpha=2\alpha$。这正是老师画板上“黑线→蓝线→红线”的三段折线。

**最小例子**：$N=4$ 时 $\sin\alpha=\frac12$，$\alpha=30^\circ$，每次迭代转 $2\alpha=60^\circ$。初态坐标为 $(\cos30^\circ,\sin30^\circ)\approx(0.866,0.5)$，转一次 $60^\circ$ 后变成 $(\cos90^\circ,\sin90^\circ)=(0,1)$，即 $|\omega\rangle$，成功概率 1。

**常见误解**：

- 把旋转角说成 $\alpha$。是 $2\alpha$：两次反射的夹角才是 $\alpha$。
- 以为“多转几圈更保险”。$p_k$ 是振荡的，转头了会掉下来（见 1.5 与 2.5）。
- 以为二维约化是近似。它是精确的：$|s\rangle$ 的分解没有截断，$U_\omega$ 与 $D$ 都不把态漏出平面。

### 1.5 振幅放大 AA：任意电路 A 与它的成功分支

**人话**：Grover 的秘密不在于“均匀叠加”，而在于“两次反射能把一小段振幅放大”。只要任何电路 $A$ 产生的态里有一小块是“成功”的，就能用同一套反射把它放大到接近 1。

**严格定义（振幅放大的一般设定）**：给定酉算符 $A$（看作制备线路，作用在 $|0\rangle$ 上），记

$$|\psi\rangle=A|0\rangle. \tag{11}$$

把希尔伯特空间分成成功子空间与失败子空间，用投影算符 $\Pi_1$（成功）与 $\Pi_0=I-\Pi_1$（失败）表示。定义

$$p=\|\Pi_1|\psi\rangle\|^2 \tag{12}$$

为成功概率。为什么用范数平方：量子态的系数是振幅，概率才是振幅的模平方；$p=\|\Pi_1|\psi\rangle\|^2$ 正好是“测量落在成功子空间”的概率。

当 $\Pi_1|\psi\rangle\ne0$ 时，$|\psi\rangle$ 可写成

$$|\psi\rangle=\sqrt p\,|G\rangle+\sqrt{1-p}\,|B\rangle, \tag{13}$$

其中

$$|G\rangle=\frac{\Pi_1|\psi\rangle}{\|\Pi_1|\psi\rangle\|},\qquad |B\rangle=\frac{(I-\Pi_1)|\psi\rangle}{\|(I-\Pi_1)|\psi\rangle\|}$$

分别是归一化的成功分支与失败分支。

**为什么系数是 $\sqrt p$ 与 $\sqrt{1-p}$**：由 $\Pi_1^\dagger=\Pi_1$、$\Pi_1^2=\Pi_1$，

$$\|\Pi_1|\psi\rangle\|^2=\langle\psi|\Pi_1^\dagger\Pi_1|\psi\rangle=\langle\psi|\Pi_1|\psi\rangle=p,$$

故 $\Pi_1|\psi\rangle=\sqrt p\,|G\rangle$；同理 $\Pi_0|\psi\rangle=\sqrt{1-p}\,|B\rangle$。两式相加（用 $\Pi_1+\Pi_0=I$）即 (13)。再用 $\Pi_1\Pi_0=0$ 得 $\langle G|B\rangle=0$，两个分支正交。

**与 Grover 的逐项对应（必须背下来）**：

| 项目 | Grover 搜索 | 一般振幅放大 |
|---|---|---|
| 制备线路 | $A=H^{\otimes n}$ | 任意酉 $A$ |
| 初态 | $|s\rangle=H^{\otimes n}|0\rangle$ | $|\psi\rangle=A|0\rangle$ |
| 成功分支 | $|\omega\rangle$ | $|G\rangle$ |
| 失败分支 | $|r\rangle$ | $|B\rangle$ |
| 成功概率 | $p=1/N$ | 任意 $p\in(0,1)$ |
| 角度 | $\sin\alpha=\sqrt p=1/\sqrt N$ | $\sin\theta=\sqrt p$ |

结论：Grover 就是 $p=1/N$ 的振幅放大；AA 的一切公式，把 $\alpha\to\theta$、$|\omega\rangle\to|G\rangle$、$|r\rangle\to|B\rangle$ 替换即可，结构完全一致。

成功子空间不一定是“辅助比特为 0”：任何能通过测量判定的投影都可以，例如“某寄存器等于某个值”“某能量低于阈值”。辅助比特只是最常用的工程实现；这一点让 AA 能套到搜索、计数、解线性方程组等不同场景。

几何上，AA 与 Grover 是同一张图：横轴取 $|B\rangle$、纵轴取 $|G\rangle$，初态 $|\psi\rangle$ 与横轴夹角为 $\theta$。$R_G$ 关于横轴反射，$R_\psi$ 关于 $|\psi\rangle$ 反射，两次反射把态转过 $2\theta$。“成功分支的振幅”就是纵坐标，迭代就是把纵坐标从 $\sin\theta$ 推到接近 1。

**最小例子**：设某个 $A$ 的成功概率 $p=\frac14$，则 $\sin\theta=\frac12$、$\theta=30^\circ$。与 $N=4$ 的 Grover 完全同构，迭代一次后 $(2\cdot1+1)\theta=90^\circ$，成功概率 $p_1=\sin^2 90^\circ=1$。

**常见误解**：

- 以为 AA 只适用于均匀叠加。AA 的全部意义就是拆掉这个前提。
- 以为 AA 是“多测几次”。AA 是相干地放大振幅，不是重复采样；重复采样只能把 $1/p$ 变成期望 $1/p$ 次。
- 忽略 AA 的线路成本：每次迭代要用 $A$ 与 $A^\dagger$ 各一次，还要能实现受控反射。所以复杂度按“调用 $A$ 的次数”计。

### 1.6 Hadamard 检验：把复数读出来

**人话**：量子态里有一个复数 $\langle\psi|U|\psi\rangle$，测量读不出来；办法是把它“搬”到一个辅助比特的偏置上，测大量次数后从频率反推。

**要估计的量**：给定已知且可制备的态 $|\psi\rangle$ 与酉算符 $U$（要求能实现受控版本 $CU$），估计

$$z=\langle\psi|U|\psi\rangle\in\mathbb C \tag{14}$$

的实部与虚部。

**为什么不能直接测**：测量只能给出计算基下的概率分布，而且会破坏态。$z$ 是一个复数振幅，一般不出现在任何可观测量的期望值里（除非 $U$ 是厄米的，那时 $\langle\psi|U|\psi\rangle$ 恰是期望值）。Hadamard 检验把这个复数编码到辅助比特“测得 0”的频率上。

换个角度看，这是相位回踢（phase kickback）：受控 $U$ 把 $U|\psi\rangle$ 的相对相位“踢”到辅助比特上，最后一次 $H$ 再把相对相位转成 $|0\rangle$ 与 $|1\rangle$ 的振幅差；$P(0)$ 的偏置恰好是 $\operatorname{Re}z$。虚部电路插入 $S^\dagger$，相当于把相位轴旋转 $90^\circ$，于是读出的是虚部。

另一个自然的问题是：为什么一定要受控 $U$，直接作用 $U$ 不行吗？直接作用时辅助比特没有分支，$|\psi\rangle$ 与 $U|\psi\rangle$ 不能在同一辅助比特上干涉；受控让两条路径分别携带 $|\psi\rangle$ 与 $U|\psi\rangle$，最后一次 $H$ 才能让它们干涉，把相位差变成 $|0\rangle$ 的概率偏置。

**实部电路 $H-CU-H$**：辅助比特从 $|0\rangle_a$ 出发，数据寄存器为 $|\psi\rangle$。

第一步，$H$ 作用在辅助比特：

$$|\Psi_1\rangle=\frac{1}{\sqrt2}\left(|0\rangle_a+|1\rangle_a\right)|\psi\rangle.$$

第二步，受控 $U$（控制位为 $|1\rangle$ 时作用 $U$），即 $CU=|0\rangle\langle0|\otimes I+|1\rangle\langle1|\otimes U$：

$$|\Psi_2\rangle=\frac{1}{\sqrt2}\left(|0\rangle_a|\psi\rangle+|1\rangle_aU|\psi\rangle\right).$$

第三步，再作用 $H$，利用 $H|0\rangle=\frac{|0\rangle+|1\rangle}{\sqrt2}$、$H|1\rangle=\frac{|0\rangle-|1\rangle}{\sqrt2}$：

$$|\Psi_3\rangle=\frac12|0\rangle_a\left(|\psi\rangle+U|\psi\rangle\right)+\frac12|1\rangle_a\left(|\psi\rangle-U|\psi\rangle\right). \tag{15}$$

测量辅助比特，得 0 的概率为

$$P(0)=\frac14\|\,|\psi\rangle+U|\psi\rangle\,\|^2=\frac12+\frac12\operatorname{Re}\langle\psi|U|\psi\rangle. \tag{16}$$

关键一步是“共轭转置乘它自己”：

$$\||\psi\rangle+U|\psi\rangle\|^2=\left(\langle\psi|+\langle\psi|U^\dagger\right)\left(|\psi\rangle+U|\psi\rangle\right)=1+z+\bar z+1=2+2\operatorname{Re}z.$$

**虚部电路**：在第二次 $H$ 之前对辅助比特插入 $S^\dagger=\operatorname{diag}(1,-i)$（即 $S=\operatorname{diag}(1,i)$ 的共轭转置）。因为 $S^\dagger|1\rangle=-i|1\rangle$，态变为

$$|\Psi_3^{\mathrm{Im}}\rangle=\frac12|0\rangle\left(|\psi\rangle-iU|\psi\rangle\right)+\frac12|1\rangle\left(|\psi\rangle+iU|\psi\rangle\right), \tag{17}$$

于是

$$P(0)=\frac14\|\,|\psi\rangle-iU|\psi\rangle\,\|^2=\frac12+\frac12\operatorname{Im}\langle\psi|U|\psi\rangle. \tag{18}$$

单次测量只给出 0 或 1，无法估计概率；必须重复 $M$ 次，用频率近似概率。$M$ 越大，频率越接近 $P(0)$，这是“用统计换精度”。

为什么实部与虚部要分开测：一次测量只给出一个实数概率，而复数的两个实自由度必须由两组实验分别读出；插不插 $S^\dagger$ 就是这两组实验的唯一区别。

**从频率反推**：重复电路 $M$ 次，统计辅助比特测得 0 的次数 $M_0$，则

$$\operatorname{Re}\langle\psi|U|\psi\rangle=2\frac{M_0}{M}-1,\qquad \operatorname{Im}\langle\psi|U|\psi\rangle=2\frac{M_0'}{M'}-1. \tag{19}$$

$P(0)$ 的统计误差是 $O(1/\sqrt M)$，故要达到 $\epsilon$ 精度需要 $M=O(1/\epsilon^2)$ 次测量，这是 Hadamard 检验的代价。

**SWAP 检验（特例）**：给定两个态 $|\phi\rangle,|\psi\rangle$，估计 $|\langle\phi|\psi\rangle|^2$。把 $U$ 取为交换算符 $\mathrm{SWAP}$、数据态取 $|\phi\rangle|\psi\rangle$，用实部电路即可（交换算符厄米且平方为恒等，$z$ 为实数）：

$$P(0)=\frac12+\frac12|\langle\phi|\psi\rangle|^2. \tag{20}$$

当 $|\phi\rangle=|\psi\rangle$ 时 $P(0)=1$；两者正交时 $P(0)=\frac12$。所以 $P(0)$ 的取值必在 $[\frac12,1]$。

**最小例子**：设 $z=0.6+0.8i$，重复 $M=1000$ 次。实部电路理论 $P(0)=0.5+0.3=0.8$，若测得 $M_0=800$，则 $\operatorname{Re}z=2\times0.8-1=0.6$；虚部电路理论 $P(0)=0.5+0.4=0.9$，若 $M_0'=900$，则 $\operatorname{Im}z=0.8$。

**常见误解**：

- 把 $P(0)$ 直接当成 $\operatorname{Re}z$。正确关系是仿射的：$\operatorname{Re}z=2P(0)-1$。
- 把 $\||\psi\rangle+U|\psi\rangle\|^2$ 算成 $2+2z$。$z$ 带虚部时这是错的，正确是 $2+z+\bar z=2+2\operatorname{Re}z$。
- 以为 SWAP 检验要另起一套推导。它就是 Hadamard 检验取 $U=\mathrm{SWAP}$。

### 1.7 量子傅里叶变换 QFT

**人话**：DFT 是一个 $N\times N$ 的稠密矩阵，硬乘要 $N^2$ 次；QFT 不显式造矩阵，而是用 $O(\log^2 N)$ 个门实现同样的作用。

**DFT 的酉化形式（$N\times N$ 矩阵，即 QFT 矩阵）**：对长度为 $N$ 的序列 $x=(x_0,\dots,x_{N-1})\in\mathbb C^N$，定义 $y=F_Nx$：

$$y_k=\frac{1}{\sqrt N}\sum_{j=0}^{N-1}x_j\,e^{+2\pi ijk/N},\qquad k=0,1,\dots,N-1. \tag{21}$$

写成矩阵即 $(F_N)_{kj}=\frac{1}{\sqrt N}e^{+2\pi ijk/N}$。**注意本课程的两套约定不同**：经典 DFT 取负指数、系数 $1/N$（见 05 §1.6、06 §0.1）；这里取正指数、系数 $1/\sqrt N$，得到的 $F_N$ 是酉矩阵，正是 QFT 的正变换矩阵，逆变换为 $F_N^\dagger$（负指数、$1/\sqrt N$）。不要把这里的 $F_N$ 当成经典 DFT 矩阵直接使用。

与连续傅里叶变换的关系：连续版本写作 $\hat f(\xi)=\int_{-\infty}^{\infty}f(x)e^{-2\pi ix\xi}\,dx$，离散版本可以看作把积分做矩形近似，$e^{2\pi ijk/N}$ 就是采样点上的相位因子。正指数与负指数只是“正变换”与“逆变换”的命名互换：若把 $F_N$ 叫正变换，$F_N^\dagger$ 就是逆变换；概率结论完全不受影响。

**QFT 的定义**：在计算基上定义

$$F_N|j\rangle=\frac{1}{\sqrt N}\sum_{k=0}^{N-1}e^{2\pi ijk/N}|k\rangle,\qquad j=0,\dots,N-1. \tag{22}$$

则 $F_N$ 是酉矩阵，$F_N^\dagger F_N=I$（证明见 2.10）。

**列向量的含义**：$F_N$ 的第 $j$ 列是 $\frac{1}{\sqrt N}\left(1,\omega_N^j,\omega_N^{2j},\dots,\omega_N^{(N-1)j}\right)^\top$，一个纯相位向量；两列的内积是单位根求和，非零时为 0。所以 $F_N$ 是“计算基到相位基”的基变换，酉性就是“基变换保内积”。

**为什么它“稠密”**：$F_N$ 的 $N^2$ 个元素全部非零，所以经典地乘一次就要 $O(N^2)$。这正是设计 QFT 线路的动机：不构造矩阵，而用 $O(\log^2 N)$ 个单/双比特门实现其作用。

**复杂度链条**：

- 直接乘稠密矩阵：$O(N^2)$。
- 快速傅里叶变换（fast Fourier transform, FFT）：$O(N\log N)$，经典最优。
- 量子 QFT（精确）：$O(\log^2 N)$ 个门。
- 量子 QFT（近似）：$O(\log N\log\log N)$ 个门，允许小误差。

这里的复杂度是**门复杂度**，不是查询复杂度——QFT 没有黑箱，数的是门数。

**线路的构成（直觉）**：$F_N$ 可以分解为三类门：$n=\log_2N$ 个 $H$ 门（每个量子比特一个）；$O(n^2)$ 个受控相位门 $R_k=\operatorname{diag}(1,e^{2\pi i/2^k})$；以及一个比特反转（SWAP 网络）。合计 $O(n^2)=O(\log^2N)$ 个门。$R_k$ 只改相位、不改概率，这正是“QFT 把信息写进相位”的线路体现。

**两个具体例子**：$N=2$ 时 $F_2=H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$；$N=4$ 时

$$F_4=\frac12\begin{pmatrix}1&1&1&1\\1&i&-1&-i\\1&-1&1&-1\\1&-i&-1&i\end{pmatrix}.$$

例如 $F_2|0\rangle=|+\rangle=\frac{1}{\sqrt2}(|0\rangle+|1\rangle)$，测量得 0 或 1 各 $\frac12$，同样读不出输入是 0 还是 1——这就是下面“测量均匀”的最小实例。

**测量的关键事实**：若输入为计算基态 $|j\rangle$，经 $F_N$ 后直接在计算基测量输出寄存器，则

$$P(x\mid j)=|\langle x|F_N|j\rangle|^2=\left|\frac{1}{\sqrt N}e^{2\pi ixj/N}\right|^2=\frac1N,\qquad \forall x. \tag{23}$$

输出完全均匀，与 $j$ 无关。相位信息藏在相对相位里，直接测量读不出来；必须配合逆变换（干涉）才能把相位变成可测的概率差异。这就是相位估计算法里要用 $F_N^\dagger$ 的原因。

**最小例子**：$N=4$、$j=1$，$F_4|1\rangle=\frac12(|0\rangle+i|1\rangle-|2\rangle-i|3\rangle)$，四个概率各 $\frac14$，直接测量完全看不出 $j=1$。

**那 QFT 有什么用**：既然直接测量均匀，QFT 的作用就不是“读出”，而是“换基”：把计算基下的相位信息换到相位基，使后续的受控操作或逆变换能产生干涉。它的价值在于线路深度只有 $O(\log^2N)$，而不是单次测量能给出什么。

**常见误解**：

- 以为“测 QFT 输出就能读出相位”。单次直接测量得到的是均匀分布。
- 把 QFT 的 $O(\log^2 N)$ 当成查询复杂度。它是门复杂度。
- 以为 $F_N$ 稀疏。它全稠密，只是线路实现稀疏。

## 2. 定理、公式与适用条件

### 2.1 定理：相位标记与 $I-2|\omega\rangle\langle\omega|$ 等价

**条件**：$N=2^n$；$f:\{0,\dots,N-1\}\to\{0,1\}$ 且恰有一个 $\omega$ 使 $f(\omega)=1$；$U_\omega$ 定义在计算基上并线性延拓到整个空间。

**结论**：对一切基向量 $|x\rangle$，$U_\omega|x\rangle=(-1)^{f(x)}|x\rangle$ 与 $U_\omega=I-2|\omega\rangle\langle\omega|$ 的作用相同；由于计算基是基，两算符在整个空间上相等。在计算基下，$U_\omega$ 的矩阵就是单位矩阵把第 $\omega$ 个对角元改成 $-1$，其余不变：它是一个对角矩阵，且只有一个 $-1$。

**证明（分步板书）**：

1. 取 $x=\omega$。由 $\langle\omega|\omega\rangle=1$，得 $(I-2|\omega\rangle\langle\omega|)|\omega\rangle=|\omega\rangle-2|\omega\rangle=-|\omega\rangle=(-1)^1|\omega\rangle$。
2. 取 $x\ne\omega$。由 $\langle\omega|x\rangle=0$，得 $(I-2|\omega\rangle\langle\omega|)|x\rangle=|x\rangle-0=|x\rangle=(-1)^0|x\rangle$。
3. 两种情形覆盖全部基向量，故算符相等。$\square$

**适用边界**：$f$ 必须是布尔函数，$(-1)^{f(x)}$ 才有定义；若 $f$ 取值于 $\{0,1,\dots,m-1\}$，需要先编码成相位 $e^{2\pi if(x)/m}$。该矩阵只能用于纸面推导，物理实现是黑箱，不能从矩阵形式反推 $\omega$。

【补充】与“比特翻转 oracle”（$|x\rangle|y\rangle\mapsto|x\rangle|y\oplus f(x)\rangle$）相比，相位 oracle 不需要保留辅助比特，直接把 $f$ 写进计算基的相位，线路更省；代价是它只能以黑箱形式使用，答案不会留在某个可读的比特上。

**反例（为什么不能“读出” $\omega$）**：若允许测量 $U_\omega$ 的内部，当然能知道 $\omega$；但查询模型只允许调用黑箱，调用前后态的变化只体现在相位上，测量概率分布不变。所以“有矩阵表达式”不等于“知道 $\omega$”。

### 2.2 定理：扩散算符 D 是反射，且等价于振幅关于均值翻转

**条件**：$|s\rangle$ 为单位向量，$D=2|s\rangle\langle s|-I$，$N\ge2$。

**结论**：（i）$D$ 是关于直线 $\operatorname{span}\{|s\rangle\}$ 的镜面反射，即沿 $|s\rangle$ 分量不变、垂直分量取负；（ii）对任意 $|v\rangle=\sum_x a_x|x\rangle$，$D|v\rangle=\sum_x(2\bar a-a_x)|x\rangle$，其中 $\bar a=\frac1N\sum_y a_y$；（iii）$D=D^\dagger$、$D^2=I$，故 $D$ 酉。

**证明**：

1. 分解 $|v\rangle=\mu|s\rangle+|s_\perp\rangle$，$\langle s|s_\perp\rangle=0$，$\mu=\langle s|v\rangle$。则 $D|v\rangle=2\mu|s\rangle-\mu|s\rangle-|s_\perp\rangle=\mu|s\rangle-|s_\perp\rangle$，即反射。
2. 矩阵元：$\langle x|D|y\rangle=2\cdot\frac1N-\delta_{xy}$。于是
$$\langle x|D|v\rangle=\sum_y\left(\frac2N-\delta_{xy}\right)a_y=\frac2N\sum_y a_y-a_x=2\bar a-a_x.$$
3. 由 $D^\dagger=2|s\rangle\langle s|-I=D$ 与 $D^2=4|s\rangle\langle s|s\rangle\langle s|-4|s\rangle\langle s|+I=I$ 得酉性。$\square$

【补充】形如 $I-2|u\rangle\langle u|$（$\|u\|=1$）的算符叫 Householder 反射（Householder reflection），$U_\omega$ 与 $D$ 都是它的特例：$U_\omega$ 取 $u=|\omega\rangle$；$D$ 取 $u=|s\rangle$ 后再整体乘 $-1$，即 $2|s\rangle\langle s|-I$。用投影写：$P_u=|u\rangle\langle u|$ 是到 $|u\rangle$ 的投影，反射就是 $I-2P_u$。Householder 反射总是厄米且平方为恒等，这一点在验证 $D^2=I$、$U_\omega^2=I$ 时直接用到。

**线路与适用边界**：$D=H^{\otimes n}D_0H^{\otimes n}$，其中 $D_0=2|0^{\otimes n}\rangle\langle0^{\otimes n}|-I$。注意 $D_0$ 保持 $|0\cdots0\rangle$ 不变、翻转其余基态；它与“只给 $|0\cdots0\rangle$ 加负号”的算符差一个全局相位 $-1$，两者物理等价。用 $X^{\otimes n}$、多控 $Z$、$X^{\otimes n}$ 即可实现后者。该推导要求 $|s\rangle$ 是单位向量且各分量相同（均匀叠加）；若初态不均匀，$D$ 仍是关于该态的反射，但“$2\bar a-a_x$”要换成对应态的加权形式。

### 2.3 定理：两次反射合成一次旋转 $2\alpha$（含矩阵验证）

**条件**：二维实内积空间中两条过原点的反射轴，夹角为 $\alpha$；$U_\omega$ 关于 $|r\rangle$ 反射，$D$ 关于 $|s\rangle$ 反射，$|s\rangle$ 与 $|r\rangle$ 夹角为 $\alpha$。

**结论**：$G=DU_\omega$ 是旋转 $2\alpha$，即 $G=R(2\alpha)$。

**证明（旋转矩阵版）**：以 $|r\rangle$ 为 $x$ 轴、$|\omega\rangle$ 为 $y$ 轴。

1. $U_\omega$ 关于 $x$ 轴反射：$R_0=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$。
2. 关于与 $x$ 轴夹角 $\alpha$ 的 $|s\rangle$ 反射，等于把 $R_0$ 旋转 $\alpha$ 去共轭：$R_\alpha=R(\alpha)R_0R(-\alpha)$，其中 $R(\alpha)=\begin{pmatrix}\cos\alpha&-\sin\alpha\\ \sin\alpha&\cos\alpha\end{pmatrix}$。
3. 于是 $G=R_\alpha R_0=R(\alpha)R_0R(-\alpha)R_0$。用 $R(-\alpha)=R_0R(\alpha)R_0$（反射把旋转角反号），得
$$G=R(\alpha)R_0R_0R(\alpha)R_0R_0=R(2\alpha).$$
因此 $G$ 是角度 $2\alpha$ 的旋转。$\square$

**矩阵验证（必考推导）**：取基 $B=(|r\rangle,|\omega\rangle)$。

- $U_\omega$：$U_\omega|r\rangle=|r\rangle$、$U_\omega|\omega\rangle=-|\omega\rangle$，按列排
$$[U_\omega]_B=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.$$
- $D$：利用 $|s\rangle=\cos\alpha|r\rangle+\sin\alpha|\omega\rangle$，
$$D|r\rangle=2\cos\alpha(\cos\alpha|r\rangle+\sin\alpha|\omega\rangle)-|r\rangle=(2\cos^2\alpha-1)|r\rangle+2\sin\alpha\cos\alpha|\omega\rangle,$$
$$D|\omega\rangle=2\sin\alpha(\cos\alpha|r\rangle+\sin\alpha|\omega\rangle)-|\omega\rangle=2\sin\alpha\cos\alpha|r\rangle+(2\sin^2\alpha-1)|\omega\rangle.$$
用二倍角公式 $2\cos^2\alpha-1=\cos2\alpha$、$2\sin\alpha\cos\alpha=\sin2\alpha$、$2\sin^2\alpha-1=-\cos2\alpha$，得
$$[D]_B=\begin{pmatrix}\cos2\alpha&\sin2\alpha\\ \sin2\alpha&-\cos2\alpha\end{pmatrix}.$$
- 相乘：
$$[G]_B=[D]_B[U_\omega]_B=\begin{pmatrix}\cos2\alpha&\sin2\alpha\\ \sin2\alpha&-\cos2\alpha\end{pmatrix}\begin{pmatrix}1&0\\0&-1\end{pmatrix}=\begin{pmatrix}\cos2\alpha&-\sin2\alpha\\ \sin2\alpha&\cos2\alpha\end{pmatrix}=R(2\alpha).$$

这正是旋转矩阵。“以 $B$ 为基”的下标只说明同一个算符在不同基下矩阵不同，而“旋转 $2\alpha$”这个几何事实与基无关。

**直观证明**：设 $|s\rangle$ 与 $|r\rangle$ 夹角为 $\alpha$。关于 $|r\rangle$ 反射把 $|s\rangle$ 送到另一侧、与 $|r\rangle$ 夹角仍为 $\alpha$ 的位置；再关于 $|s\rangle$ 的原方向反射，又把它送 $\alpha$。两次合计偏转 $2\alpha$，方向与 $R(2\alpha)$ 一致。

**行列式自检**：反射矩阵的行列式为 $-1$，旋转矩阵为 $+1$；$[G]_B$ 的行列式 $\cos^2 2\alpha+\sin^2 2\alpha=1$，与旋转一致。若算出 $-1$，说明乘法顺序或符号错了。

**为什么 $D$ 的轴是 $|s\rangle$ 而不是 $|\omega\rangle$**：若 $D$ 也关于 $|\omega\rangle$ 反射，两条反射轴重合，$G=I$，迭代什么也不做。正是两条轴夹角为 $\alpha$，才产生旋转 $2\alpha$；夹角越大（$\alpha$ 越大，$N$ 越小），单次旋转越大，所需步数越少。

**适用边界与反例**：两条反射轴必须**过原点**（线性反射）；若关于不过原点的直线反射，合成的是平移加旋转，不是纯旋转。若两轴重合（$\alpha=0$），两次反射相互抵消，$G=I$，与 $R(0)$ 一致。

### 2.4 定理：k 次迭代的闭式与成功概率

**条件**：$G=R(2\alpha)$，初态在基 $B$ 下坐标为 $(\cos\alpha,\sin\alpha)^\top$，$k$ 为非负整数。

**结论**：

$$G^k|s\rangle=\cos((2k+1)\alpha)|r\rangle+\sin((2k+1)\alpha)|\omega\rangle, \tag{24}$$

$$p_k=\sin^2((2k+1)\alpha),\qquad 1-p_k=\cos^2((2k+1)\alpha). \tag{25}$$

**证明（坐标法）**：旋转 $2\alpha$ 作用 $k$ 次即旋转 $2k\alpha$：

$$\begin{pmatrix}\cos2k\alpha&-\sin2k\alpha\\ \sin2k\alpha&\cos2k\alpha\end{pmatrix}\begin{pmatrix}\cos\alpha\\ \sin\alpha\end{pmatrix}=\begin{pmatrix}\cos2k\alpha\cos\alpha-\sin2k\alpha\sin\alpha\\ \sin2k\alpha\cos\alpha+\cos2k\alpha\sin\alpha\end{pmatrix}=\begin{pmatrix}\cos(2k+1)\alpha\\ \sin(2k+1)\alpha\end{pmatrix},$$

最后一步用了和角公式。$\square$

**理解**：$k=0$ 时 $|\omega\rangle$ 的振幅是 $\sin\alpha\approx1/\sqrt N$，很小；每迭代一次，系数按正弦规律往 1 爬。所以算法的本质就是“把目标方向的振幅做大”。但 $p_k$ 关于 $k$ 不单调，会先增后减。特别地，$p_0=\sin^2\alpha=1/N$，正是“随机猜”的成功率；第一步并不提高概率，而是先把信息藏进相位，后面的旋转才把它变成振幅。

【补充】递推验证：设第 $k$ 步的态为 $\cos\theta_k|r\rangle+\sin\theta_k|\omega\rangle$，$\theta_0=\alpha$。作用 $U_\omega$ 后为 $\cos\theta_k|r\rangle-\sin\theta_k|\omega\rangle$；再用 $D$ 的矩阵相乘，得 $\theta_{k+1}=\theta_k+2\alpha$。故 $\theta_k=(2k+1)\alpha$，与坐标法一致。忘记旋转矩阵时，可用这个递推快速核对。

**曲线形状**：$p_k$ 在 $(2k+1)\alpha=\frac{\pi}{2}$ 处取 1，在 $(2k+1)\alpha=\pi$ 处取 0；相邻极值之间相隔约 $\frac{\pi}{2\alpha}\approx\frac{\pi}{2}\sqrt N$ 次迭代。所以“命中窗口”很窄：偏离 $k^\star$ 约 $\frac{\pi}{4\alpha}$ 次，成功率就掉到 0 附近。这就是为什么必须精确算 $k^\star$，而不能“多转两圈保险”。

**适用边界**：公式对所有整数 $k\ge0$ 成立；$k$ 不是整数时无物理意义。$N=2$ 时 $\alpha=\pi/4$，无论 $k$ 取何值 $p_k=\sin^2((2k+1)\pi/4)=\frac12$，这是 Grover 在最小规模上的固有局限，也与下界 $1-1/N=\frac12$ 吻合。

### 2.5 定理：最优迭代次数 $k^\star$ 与取整误差 $\delta\le\alpha$

**条件**：$p_k=\sin^2((2k+1)\alpha)$，$k$ 取非负整数，$\alpha\in(0,\pi/2)$。

**结论**：使 $p_k=1$ 的理想步数为

$$k_{\mathrm{ideal}}=\frac12\left(\frac{\pi}{2\alpha}-1\right)=\frac{\pi}{4\alpha}-\frac12, \tag{26}$$

实际取

$$k^\star=\operatorname{round}\left(\frac{\pi}{4\alpha}-\frac12\right). \tag{27}$$

记角度偏差 $\delta=\frac{\pi}{2}-(2k^\star+1)\alpha$，则

$$|\delta|\le\alpha. \tag{28}$$

**证明（取整误差只有 α）**：由四舍五入，$\left|k^\star-\left(\frac{\pi}{4\alpha}-\frac12\right)\right|\le\frac12$。又 $2\alpha k_{\mathrm{ideal}}+\alpha=\frac{\pi}{2}$，故

$$|\delta|=\left|(2k^\star+1)\alpha-\frac{\pi}{2}\right|=2\alpha\left|k^\star-k_{\mathrm{ideal}}\right|\le2\alpha\cdot\frac12=\alpha. \qquad\square$$

**为什么必须四舍五入而不是下取整**：若用 $\lfloor\cdot\rfloor$，误差可达 $2\alpha$，$|\delta|\le\alpha$ 失效，成功率下界也要改。老师板书“$\delta\le\alpha$”就是这一步的结论，考试写证明时必须点明“四舍五入给出 $|k^\star-k_{\mathrm{ideal}}|\le\frac12$”。

**自检**：由 $(2k+1)\alpha=\frac{\pi}{2}$ 直接解出 $k=\frac{\pi}{4\alpha}-\frac12$，不要记成 $\frac{\pi}{2\alpha}$。代 $N=4$、$\alpha=30^\circ$ 应得 $k=1$；代 $N=8$ 应得 $k\approx1.67$。

边界：$N=2$ 时 $k_{\mathrm{ideal}}=0.5$，取 0 或 1 都满足误差界；$N=4$ 时 $k_{\mathrm{ideal}}=1$ 恰为整数，$\delta=0$、$p=1$。

**反例（转过头）**：$N=4$，$\alpha=30^\circ$，$k_{\mathrm{ideal}}=1$，$k^\star=1$，$p=1$。若强行取 $k=2$，则 $(2k+1)\alpha=150^\circ$，$p_2=\sin^2 150^\circ=\frac14$，成功率反而掉回初值。可见 $k$ 不是越大越好。

### 2.6 定理：成功率下界 $p_{k^\star}\ge 1-\frac1N$ 与 $O(1)$ 次重复

**条件**：$k^\star$ 由 (27) 取得，$|\delta|\le\alpha<\frac{\pi}{2}$，$\cos$ 在 $[0,\frac{\pi}{2}]$ 上单调递减。

**结论**：

$$p_{k^\star}=\sin^2((2k^\star+1)\alpha)=\sin^2\left(\frac{\pi}{2}-\delta\right)=\cos^2\delta\ge\cos^2\alpha=1-\frac1N. \tag{29}$$

**证明**：由诱导公式 $\sin(\frac{\pi}{2}-\delta)=\cos\delta$，故 $p_{k^\star}=\cos^2\delta$。因为 $|\delta|\le\alpha<\frac{\pi}{2}$ 且 $\cos$ 在 $[0,\frac{\pi}{2}]$ 上单调递减，所以 $\cos|\delta|\ge\cos\alpha$，平方得 $p_{k^\star}\ge\cos^2\alpha$。再用 $\cos^2\alpha=1-\sin^2\alpha=1-\frac1N$。$\square$

几何理解：$p_{k^\star}=\cos^2\delta$ 只取决于“转过的角度与 $\frac{\pi}{2}$ 差多少”。取整最多让角度差 $\alpha$，而 $\alpha$ 正是初态与 $|r\rangle$ 轴的夹角；最坏情况“正好差一个 $\alpha$”，此时成功率仍有 $\cos^2\alpha=1-\frac1N$。所以这个下界不是粗略估计，而是几何上最坏那一次的真实值。

**推论（重复次数是 $O(1)$）**：一次测量失败的概率至多 $\frac1N$。失败后重新制备、整套重跑；跑 $t$ 轮全失败的概率至多 $N^{-t}$。取 $t=2$，总失败概率不超过 $N^{-2}\ll1$。所以“最多两轮，失败了就报告失败”，重复次数与 $N$ 无关。具体地，$N=10^6$ 时一轮失败至多 $10^{-6}$，两轮全失败至多 $10^{-12}$，远比经典重复 $10^6$ 次可靠。为什么取两轮而不是更多：一轮失败率已 $\frac1N$，再加一轮把失败率平方，成本只翻倍；继续加轮收益极小，故 $O(1)$ 即可。

**适用边界**：这是**最坏情形**下界，实际成功率常常更高；当 $k_{\mathrm{ideal}}$ 恰为整数时 $\delta=0$、$p=1$（如 $N=4$）。当 $N=2$ 时下界为 $\frac12$，且确实取到 $\frac12$，说明该下界是紧的。

### 2.7 定理：渐近步数 $k^\star\approx\frac{\pi}{4}\sqrt N$ 与查询复杂度 $\Theta(\sqrt N)$

**条件**：$N\gg1$，$\alpha=\arcsin(1/\sqrt N)\ll1$。

**结论**：

$$\alpha=\arcsin\frac{1}{\sqrt N}=\frac{1}{\sqrt N}+O\left(N^{-3/2}\right)\approx\frac{1}{\sqrt N}, \tag{30}$$

$$k^\star\approx\frac{\pi}{4}\cdot\frac{1}{\alpha}\approx\frac{\pi}{4}\sqrt N. \tag{31}$$

查询次数 $=k^\star=\Theta(\sqrt N)$；门复杂度为 $O(\sqrt N\log N)$。

这里要再强调一次：$k^\star$ 次迭代中每次只调用 $U_\omega$ 一次，$D$ 里的 $2n$ 个 $H$ 与多控门虽然多，但不算查询，所以查询复杂度没有 $\log N$ 因子；只有门复杂度才有。

**证明**：由 $(\arcsin x)'=(1-x^2)^{-1/2}=1+\frac12x^2+\cdots$ 得 $\arcsin x=x+\frac{x^3}{6}+\cdots$，取 $x=N^{-1/2}$ 即 (30)。代入 (27) 得 $k^\star\approx\frac{\pi}{4}\sqrt N-\frac12=\Theta(\sqrt N)$。每次 $G$ 迭代调用 $U_\omega$ 一次，$D$ 与 $H^{\otimes n}$ 不含查询，故查询次数等于迭代次数。$D$ 的代价是 $O(n)=O(\log N)$ 个门，乘上迭代次数得门复杂度 $O(\sqrt N\log N)$。$\square$

**适用边界（很重要）**：查询复杂度只数黑箱调用，**不把 $U_\omega$ 的内部实现算进去**。如果一个问题里 oracle 本身很贵，$\Theta(\sqrt N)$ 的结论只说明“相对经典查询次数的加速”，不说明总时间。考试若问“Grover 的复杂度”，默认答 $\Theta(\sqrt N)$ 查询；若明确问“总门数”，要补 $\log N$ 因子。

渐近式里的 $-\frac12$ 只影响常数项：$\frac{\pi}{4}\sqrt N-\frac12$ 与 $\frac{\pi}{4}\sqrt N$ 同阶，写 $\Theta(\sqrt N)$ 时可省略。

**速查**：$N=4\Rightarrow k^\star=1$；$N=8\Rightarrow2$；$N=16\Rightarrow3$；$N=64\Rightarrow6$；$N=10^6\Rightarrow785$。可用来自检公式。

【补充】Grover 在查询模型下是最优的：任何量子算法做无序搜索都需要 $\Omega(\sqrt N)$ 次查询（Bennett–Bernstein–Brassard–Vazirani 下界）。所以 $\frac{\pi}{4}\sqrt N$ 与 $\sqrt N$ 只差常数，已经无法在阶上再改进。

### 2.8 定理：振幅放大的旋转结构与 $O(1/\sqrt p)$ 复杂度

**条件**：$|\psi\rangle=A|0\rangle$，成功概率 $p\in(0,1)$，$\Pi_1|\psi\rangle\ne0$；能实现 $A$、$A^\dagger$ 与受控反射 $R_G$。

**结论**：定义

$$R_G=I-2|G\rangle\langle G|,\qquad R_\psi=2|\psi\rangle\langle\psi|-I, \tag{32}$$

则 $R_\psi=A R_0A^\dagger$（$R_0=2|0\rangle\langle0|-I$）。在基 $B'=(|B\rangle,|G\rangle)$ 下，

$$[R_G]_{B'}=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad [R_\psi]_{B'}=\begin{pmatrix}\cos2\theta&\sin2\theta\\ \sin2\theta&-\cos2\theta\end{pmatrix}, \tag{33}$$

$$Q=R_\psi R_G=R(2\theta),\qquad \sin\theta=\sqrt p. \tag{34}$$

$k$ 次迭代后

$$Q^k|\psi\rangle=\cos((2k+1)\theta)|B\rangle+\sin((2k+1)\theta)|G\rangle, \tag{35}$$

$$p_k=\sin^2((2k+1)\theta),\qquad k^\star=\operatorname{round}\left(\frac{\pi}{4\theta}-\frac12\right)\approx\frac{\pi}{4\sqrt p}, \tag{36}$$

$$p_{k^\star}\ge1-p. \tag{37}$$

总代价为 $O(1)$ 次重复乘 $O(1/\sqrt p)$ 次迭代，即 $O(1/\sqrt p)$ 次对 $A$ 的调用。

**证明要点**：与 Grover 逐项同构。$R_G$ 在基下是 $\operatorname{diag}(1,-1)$；用 $\langle\psi|B\rangle=\cos\theta$、$\langle\psi|G\rangle=\sin\theta$ 算

$$R_\psi|B\rangle=2\cos\theta(\cos\theta|B\rangle+\sin\theta|G\rangle)-|B\rangle=\cos2\theta|B\rangle+\sin2\theta|G\rangle,$$

$$R_\psi|G\rangle=2\sin\theta(\cos\theta|B\rangle+\sin\theta|G\rangle)-|G\rangle=\sin2\theta|B\rangle-\cos2\theta|G\rangle,$$

按列排得 (33)。相乘得 $Q=R(2\theta)$。其余与 2.4–2.6 的证明完全相同，只把 $\alpha$ 换成 $\theta$。$\square$

**$R_G$ 的线路**：$R_G$ 只翻转 $|G\rangle$ 的相位。若成功分支由辅助寄存器 $|0^{\otimes m}\rangle$ 标记，$R_G$ 就是一个“当辅助寄存器全零时加负号”的多控相位门，代价很低；真正贵的是 $R_\psi$ 里的 $A$ 与 $A^\dagger$。这就是 AA 的复杂度只按 $A$ 的调用次数计的原因。

**为什么成功率接近 1 还要 $1/\sqrt p$（老师专门回答的疑问）**：重复测量次数确实只是 $O(1)$，因为 $p_{k^\star}\ge1-p$ 已接近 1；但迭代本身要跑 $k^\star\approx\frac{\pi}{4\sqrt p}$ 次，而每次迭代都要调用 $A$（含 $A^\dagger$）。所以“复杂度”必须按对 $A$ 的调用次数数，不能按“重复测量次数”数。

**适用边界**：$p$ 必须在构造 $k^\star$ 时已知；若 $p$ 未知，需要先用量子计数（quantum counting）或指数搜索估计，复杂度会多一个对数因子【补充】。另外 $p=0$ 时成功分支不存在，AA 无从谈起；$p=1$ 时 $k^\star=0$，不需要迭代。

### 2.9 定理：Hadamard 检验与 SWAP 检验的概率公式

**条件**：$|\psi\rangle$ 可制备，$U$ 酉且可实现受控版本 $CU$；测量在计算基下进行，重复 $M$ 次。

**结论**：

$$P(0)=\frac12+\frac12\operatorname{Re}\langle\psi|U|\psi\rangle\quad\text{（实部电路）}, \tag{38}$$

$$P(0)=\frac12+\frac12\operatorname{Im}\langle\psi|U|\psi\rangle\quad\text{（插 }S^\dagger\text{）}, \tag{39}$$

$$\operatorname{Re}z=2\frac{M_0}{M}-1,\qquad \operatorname{Im}z=2\frac{M_0'}{M'}-1. \tag{40}$$

SWAP 检验取 $U=\mathrm{SWAP}$、$|\Psi\rangle=|\phi\rangle|\psi\rangle$，得

$$P(0)=\frac12+\frac12|\langle\phi|\psi\rangle|^2. \tag{41}$$

**证明**：实部电路三步后的态为 (15)，故 $P(0)=\frac14\||\psi\rangle+U|\psi\rangle\|^2$。展开时注意第一项与第四项各为 1，交叉项为 $z$ 与 $\bar z$：

$$\||\psi\rangle+U|\psi\rangle\|^2=1+z+\bar z+1=2+2\operatorname{Re}z.$$

虚部电路把 $|1\rangle$ 换成 $-i|1\rangle$，交叉项变成 $-iz+i\bar z=2\operatorname{Im}z$，故 $P(0)=\frac12+\frac12\operatorname{Im}z$。SWAP 检验中

$$\||\phi\rangle|\psi\rangle+|\psi\rangle|\phi\rangle\|^2=2+\langle\phi\psi|\psi\phi\rangle+\langle\psi\phi|\phi\psi\rangle=2+2|\langle\phi|\psi\rangle|^2. \qquad\square$$

**SWAP 检验的用途**：它常用来估计两个量子态的重叠：重叠接近 1 说明两个态几乎相同，接近 0 说明近似正交。这是量子机器学习里做核方法、态保真度估计的基本工具。

**SWAP 检验的边界**：要求两个态在同一希尔伯特空间、维数相同；受控 SWAP 要能作用到两个寄存器上。若维数不同，内积本身无定义，检验也就无从谈起。

**统计误差的来源**：$M_0\sim\mathrm{Bin}(M,P)$，$\operatorname{Var}(M_0/M)=P(1-P)/M\le\frac{1}{4M}$，故 $P(0)$ 的标准差至多 $\frac{1}{2\sqrt M}$；乘 2 得 $\operatorname{Re}z$ 的标准差至多 $\frac{1}{\sqrt M}$。要 $\epsilon$ 精度，取 $M\ge1/\epsilon^2$ 即可。

**精度与边界**：$P(0)$ 的统计标准差为 $O(1/\sqrt M)$，故 $\epsilon$ 精度需 $M=O(1/\epsilon^2)$。若 $U$ 不是酉的，干涉项的推导失效；若无法实现受控 $U$，整个检验无法进行。$z$ 为实数时（例如 $U$ 厄米）只需实部电路。

### 2.10 定理：QFT 的酉性与“直接测量必均匀”

**条件**：$N=2^n$，$F_N$ 由 (22) 定义，$\omega_N=e^{2\pi i/N}$ 为本原 $N$ 次单位根。

**结论**：（i）$F_N^\dagger F_N=I$，即 $F_N$ 酉；（ii）对输入 $|j\rangle$，直接测量输出得 $x$ 的概率为 $\frac1N$，与 $j$ 无关。

**证明（酉性）**：$(F_N)_{kj}=\frac{1}{\sqrt N}\omega_N^{jk}$，故

$$(F_N^\dagger F_N)_{k\ell}=\sum_{j=0}^{N-1}\overline{(F_N)_{jk}}(F_N)_{j\ell}=\frac1N\sum_{j=0}^{N-1}\omega_N^{j(\ell-k)}.$$

令 $r=\ell-k$。若 $r=0$，每项为 1，和为 $N$，故对角元为 1。若 $r\ne0$，这是公比 $q=\omega_N^r\ne1$ 的等比级数：

$$\sum_{j=0}^{N-1}q^j=\frac{1-q^N}{1-q}=\frac{1-\omega_N^{rN}}{1-q}=\frac{1-1}{1-q}=0.$$

故 $(F_N^\dagger F_N)_{k\ell}=\delta_{k\ell}$。$\square$

（ii）由 $\langle x|F_N|j\rangle=\frac{1}{\sqrt N}e^{2\pi ixj/N}$ 及 $|e^{i\vartheta}|=1$，得 $P(x\mid j)=\frac1N$。$\square$

直觉上，$F_N$ 只是把计算基换到“相位基”，基变换当然保内积；代数证明只是把这个直觉落实为等比级数求和。

逆变换为 $F_N^\dagger|k\rangle=\frac{1}{\sqrt N}\sum_{j=0}^{N-1}e^{-2\pi ijk/N}|j\rangle$，即把相位取共轭。相位估计的结构是：受控演化把相位写进辅助寄存器，再用 $F_N^\dagger$ 解码，概率峰就落在相位对应的整数上。这正是“直接测量 QFT 输出读不出相位、必须加逆变换”的另一面。

**适用边界**：均匀性只对“输入是计算基态、测量前不再干涉”成立。若先作用 $F_N^\dagger$ 再测量，概率会集中回 $j$；这正是相位估计等算法利用的干涉结构。$N$ 必须是 2 的幂，才方便用 $n$ 个量子比特表示。

### 2.11 一页纸公式速查与 Grover 五条必记式子

- 均匀叠加：$|s\rangle=H^{\otimes n}|0\rangle^{\otimes n}=\frac{1}{\sqrt N}\sum_{x=0}^{N-1}|x\rangle$。
- 非目标基：$|r\rangle=\frac{1}{\sqrt{N-1}}\sum_{x\ne\omega}|x\rangle$。
- 角度：$\sin\alpha=\frac{1}{\sqrt N}$，$\cos\alpha=\sqrt{1-\frac1N}$。
- 初态分解：$|s\rangle=\cos\alpha|r\rangle+\sin\alpha|\omega\rangle$。
- 标记：$U_\omega=I-2|\omega\rangle\langle\omega|$，$U_\omega|x\rangle=(-1)^{f(x)}|x\rangle$。
- 扩散：$D=2|s\rangle\langle s|-I$，$a_x\mapsto2\bar a-a_x$。
- 扩散线路：$D=H^{\otimes n}\left(2|0\rangle\langle0|-I\right)H^{\otimes n}$。
- 迭代：$G=DU_\omega$，$[G]_B=R(2\alpha)$。
- $k$ 步后：$G^k|s\rangle=\cos((2k+1)\alpha)|r\rangle+\sin((2k+1)\alpha)|\omega\rangle$。
- 成功概率：$p_k=\sin^2((2k+1)\alpha)$。
- 最优步数：$k^\star=\operatorname{round}\left(\frac{\pi}{4\alpha}-\frac12\right)\approx\frac{\pi}{4}\sqrt N$。
- 偏差：$|\delta|=\left|\frac{\pi}{2}-(2k^\star+1)\alpha\right|\le\alpha$。
- 成功率：$p_{k^\star}=\cos^2\delta\ge1-\frac1N$。
- 复杂度：查询 $\Theta(\sqrt N)$；门 $O(\sqrt N\log N)$。
- AA 分解：$|\psi\rangle=A|0\rangle=\sqrt p|G\rangle+\sqrt{1-p}|B\rangle$，$\sin\theta=\sqrt p$。
- AA 反射：$R_G=I-2|G\rangle\langle G|$，$R_\psi=2|\psi\rangle\langle\psi|-I=A(2|0\rangle\langle0|-I)A^\dagger$。
- AA 迭代：$Q=R_\psi R_G=R(2\theta)$。
- AA $k$ 步：$Q^k|\psi\rangle=\cos((2k+1)\theta)|B\rangle+\sin((2k+1)\theta)|G\rangle$。
- AA 步数：$k^\star\approx\frac{\pi}{4\theta}\approx\frac{\pi}{4\sqrt p}$；复杂度 $O(1/\sqrt p)$ 次 $A$ 调用。
- Hadamard 检验：$P(0)=\frac12+\frac12\operatorname{Re}z$（实部），$P(0)=\frac12+\frac12\operatorname{Im}z$（插 $S^\dagger$）。
- 反推：$\operatorname{Re}z=2\frac{M_0}{M}-1$，$\operatorname{Im}z=2\frac{M_0'}{M'}-1$。
- SWAP 检验：$P(0)=\frac12+\frac12|\langle\phi|\psi\rangle|^2$。
- Hadamard 检验精度：$P(0)$ 误差 $O(1/\sqrt M)$，$\epsilon$ 精度需 $M=O(1/\epsilon^2)$ 次测量。
- QFT：$F_N|j\rangle=\frac{1}{\sqrt N}\sum_{k=0}^{N-1}e^{2\pi ijk/N}|k\rangle$，$F_N^\dagger F_N=I$。
- QFT 测量：$P(x\mid j)=\frac1N$（均匀，相位读不出）。
- QFT 复杂度：门数 $O(\log^2 N)$；近似 $O(\log N\log\log N)$。

使用速查卡时注意三条边界：$k^\star$ 必须四舍五入；$p_{k^\star}\ge1-\frac1N$ 的推导用到 $\alpha<\frac{\pi}{2}$ 与 $\cos$ 的单调性；QFT 的 $O(\log^2N)$ 是门复杂度，不是查询复杂度。公式本身不带条件，套之前先确认前提。

## 3. 算法 / 解题步骤

### 3.1 Grover 算法的完整流程（Step 0–4）

**Step 0（制备）**：$|\psi_0\rangle=H^{\otimes n}|0\rangle^{\otimes n}=|s\rangle$，只用 $n$ 个 $H$ 门。目的是让所有候选等概率。

**Step 1（选定步数）**：

$$k^\star=\operatorname{round}\left(\frac{\pi}{4\arcsin(1/\sqrt N)}-\frac12\right)\approx\frac{\pi}{4}\sqrt N.$$

这一步决定“转多少度”，必须事先算好；不能边转边看。

**为什么不能边转边看**：迭代次数决定最终角度 $(2k+1)\alpha$，中途一旦测量，态就坍缩，无法继续相干旋转。顺序也不能反：必须先用 $U_\omega$ 把目标翻号，再用 $D$ 把负号放大；若先 $D$ 后 $U_\omega$，得到的是 $U_\omega D$，几何上是反向旋转 $2\alpha$，目标振幅会越转越小。

把两步合成 $G=DU_\omega$ 的好处：迭代就是 $G^k$，几何上是旋转 $k$ 次，可直接用矩阵幂与和角公式，不必每次重新分解两次反射。

**Step 2（迭代）**：重复 $k^\star$ 次

$$|\psi\rangle\leftarrow G|\psi\rangle=DU_\omega|\psi\rangle.$$

每次迭代调用 $U_\omega$ 一次（计入查询），$D$ 不含查询。

**Step 3（测量）**：在计算基下测量，得到某个 $x$。

**Step 4（验证）**：用经典方式检查 $f(x)=1$ 是否成立。是则输出 $x$；否则整套重跑，至多 2 轮。

**为什么需要 Step 4**：$p_{k^\star}\ge1-\frac1N$ 不是 1，测量仍可能落到非目标；经典验证一次 $f$ 很便宜（$O(1)$），用它把“概率成功”变成“确定正确”。先验证再决定是否重跑，比盲目多跑几轮量子线路划算得多。

**正确性一句话证明**：由 (24)，$G^{k^\star}|s\rangle=\cos((2k^\star+1)\alpha)|r\rangle+\sin((2k^\star+1)\alpha)|\omega\rangle$，测量成功概率 $p_{k^\star}\ge1-\frac1N$；失败概率至多 $\frac1N$，两轮全失败概率至多 $N^{-2}$。

### 3.2 手算模板：振幅表法

考试给 $N=4$ 或 $N=8$ 时，最稳的办法是列振幅表，逐位算，不背公式也能对。

**模板**：

1. 写出初态每个振幅 $a_x=1/\sqrt N$。
2. **标记**：只把 $a_\omega$ 变号，其余不动。
3. **求平均**：$\bar a=\frac1N\sum_x a_x$，负号必须参与求和。
4. **扩散**：对每一位算 $a_x'=2\bar a-a_x$，其中 $2\bar a$ 只算一次。
5. **读概率**：$p=|a_\omega'|^2$；若要继续迭代，回到第 2 步。

**$N=4$ 的完整表**：

| 步骤 | $a_0$ | $a_1$ | $a_2$ | $a_3$ | $\bar a$ |
|---|---|---|---|---|---|
| 初态 | $1/2$ | $1/2$ | $1/2$ | $1/2$ | $1/2$ |
| 标记后 | $1/2$ | $1/2$ | $1/2$ | $-1/2$ | $1/4$ |
| 扩散后 | $0$ | $0$ | $0$ | $1$ | —— |

扩散一步的算式：$2\bar a=\frac12$，故 $a_0'=\frac12-\frac12=0$，$a_3'=\frac12-(-\frac12)=1$。

**使用提醒**：多迭代一次就要再做一遍“标记 → 求平均 → 扩散”，不能把上一轮的 $2\bar a$ 沿用；每轮的平均值都可能变。表法适用于任何 $N=2^n$，只要逐个算 $2\bar a-a_x$；$N$ 很大时手算不现实，但考试只考小 $N$。

### 3.3 振幅放大 AA 的算法流程

1. **构造 $A$**：把问题写成“制备 + 判定”的形式，$|\psi\rangle=A|0\rangle$。
2. **定义成功判据**：通常加一个辅助寄存器，成功 $=$ 辅助寄存器为 $0^{\otimes m}$，即 $\Pi_1=|0^{\otimes m}\rangle\langle0^{\otimes m}|\otimes I$。
3. **确定 $p$ 与 $\theta$**：$p=\|\Pi_1|\psi\rangle\|^2$，$\sin\theta=\sqrt p$。
4. **算步数**：$k^\star=\operatorname{round}\left(\frac{\pi}{4\theta}-\frac12\right)\approx\frac{\pi}{4\sqrt p}$。
5. **迭代**：重复 $k^\star$ 次，先 $R_G=I-2|G\rangle\langle G|$，再 $R_\psi=A(2|0\rangle\langle0|-I)A^\dagger$（顺序与 Grover 的“先标记后扩散”一致）。
6. **测量辅助寄存器**：测得 $0^{\otimes m}$（概率 $\ge1-p$）则数据寄存器中即为成功解；否则重跑。

**关于 $k^\star$ 的估计误差**：AA 的步数用的是 $p$ 的估计值；若 $p$ 估小了，$k^\star$ 偏大，会转过头。所以实际算法常用“保守估计 + 指数搜索”，而不是把 $p$ 当精确已知。

**最简单的辅助比特例子（$m=1$）**：辅助比特 $|0\rangle$ 表示成功、$|1\rangle$ 表示失败，$\Pi_1=|0\rangle\langle0|\otimes I$。迭代 $k^\star$ 次后只测辅助比特：测得 0 就说明数据寄存器里已经（高概率）是解，测得 1 就重跑。这样“成功分支”就不是抽象投影，而是一个可测量的比特。两轮全失败的概率至多 $p^2$，与 Grover 的 $N^{-2}$ 同理。（这里的 $p$ 是**初始**成功概率：AA 迭代 $k^\star\approx\frac{\pi}{4\sqrt p}$ 次后成功率升到 $\ge1-p$，故每轮失败概率至多 $p$，两轮相乘得 $p^2$。）

**与 Grover 的唯一区别**：第 5 步的 $R_\psi$ 要把 $A$ 与 $A^\dagger$ 各调用一次，所以每次迭代对 $A$ 的调用数是 2；复杂度仍记作 $O(1/\sqrt p)$ 次 $A$ 调用（常数因子不影响阶）。

### 3.4 Hadamard 检验与 SWAP 检验的解题步骤

**Hadamard 检验（实部）**：

1. 准备 $|0\rangle_a|\psi\rangle$。
2. 对辅助比特作用 $H$。
3. 作用受控 $U$（控制位 $|1\rangle$）。
4. 再对辅助比特作用 $H$。
5. 测量辅助比特，重复 $M$ 次，记测得 0 的次数 $M_0$。
6. 计算 $\operatorname{Re}z=2M_0/M-1$。

**虚部**：在第 4 步之前对辅助比特插入 $S^\dagger$，其余不变，得 $\operatorname{Im}z=2M_0'/M'-1$。

**SWAP 检验**：把第 3 步的受控 $U$ 换成受控 $\mathrm{SWAP}$，数据寄存器准备成 $|\phi\rangle|\psi\rangle$，则 $P(0)=\frac12+\frac12|\langle\phi|\psi\rangle|^2$，故 $|\langle\phi|\psi\rangle|^2=2P(0)-1$。

**写作业的格式**：先写三步后的态，整理成 $\frac12|0\rangle(\cdots)+\frac12|1\rangle(\cdots)$，再算范数平方，最后代 $P(0)$。不要跳步，考试按步给分。

**$M$ 怎么选**：若要求 $\operatorname{Re}z$ 的误差不超过 $\epsilon$，由标准差 $\le1/\sqrt M$ 取 $M\ge1/\epsilon^2$；例如 $\epsilon=0.01$ 需 $M=10^4$ 次。这是 Hadamard 检验的主要成本。

### 3.5 QFT 矩阵的写法与复杂度核算

1. 确认 $N=2^n$，算 $\omega_N=e^{2\pi i/N}$。
2. 画 $N\times N$ 表，第 $k$ 行第 $j$ 列填 $\omega_N^{kj}$（$k,j$ 都从 0 起）。
3. 整体乘 $\frac{1}{\sqrt N}$。
4. 用“任取两列做内积”检查酉性：同列为 1，异列为 0。
5. 复杂度核算：$n$ 个 $H$ 门，$\frac{n(n-1)}{2}$ 个受控相位门，加若干 SWAP，合计 $O(n^2)=O(\log^2 N)$。

**指数表**：行 $k$、列 $j$，元素 $i^{kj}$。第 1 行全 1；第 2 行 $1,i,-1,-i$；第 3 行 $1,-1,1,-1$；第 4 行 $1,-i,-1,i$。写矩阵前先把这张表列出来，比直接背矩阵稳。

**易错**：$N=4$ 时 $\omega_4=i$，指数按 $i^{kj}$ 算，不是 $i^{k+j}$；第 4 行第 4 列是 $i^{9}=i$，不是 $i^3=-i$。

## 4. 典型例题

### 4.1 例1（板书原题）$N=4,\ \omega=3$：一次迭代精确命中

**题目**：$N=4$，$f(0)=f(1)=f(2)=0$、$f(3)=1$。用 Grover 算法求 $\omega$。

**思路**：先算 $\alpha$，再定 $k^\star$，然后用振幅表走一遍 $G$。

**板书过程**：

- Step 0：$|s\rangle=H^{\otimes2}|00\rangle=\frac12(|0\rangle+|1\rangle+|2\rangle+|3\rangle)$，四个振幅都是 $\frac12$。
- Step 1：$\sin\alpha=\frac{1}{\sqrt4}=\frac12$，故 $\alpha=\frac{\pi}{6}=30^\circ$，
$$k^\star=\operatorname{round}\left(\frac{\pi/4}{\pi/6}-\frac12\right)=\operatorname{round}(1.5-0.5)=1.$$
- Step 2：先作用 $U_\omega$，把 $|3\rangle$ 的振幅翻号：
$$|\psi_1'\rangle=\frac12(|0\rangle+|1\rangle+|2\rangle-|3\rangle),\qquad \bar a=\frac{1+1+1-1}{4\cdot2}=\frac14.$$
再作用 $D$，$2\bar a=\frac12$：
$$a_0'=\frac12-\frac12=0,\quad a_1'=0,\quad a_2'=0,\quad a_3'=\frac12-\left(-\frac12\right)=1.$$
故 $G|s\rangle=|3\rangle$。
- Step 3：测量必得 3，成功率 100%。

**验算**：公式 $p_1=\sin^2((2\cdot1+1)\cdot30^\circ)=\sin^2 90^\circ=1$，与振幅表一致；再验 $1-\frac1N=\frac34\le1$。

**答案**：$\omega=3$，一次迭代，成功概率 1。

**变式**：若目标改成 $\omega=0$，由对称性同样一次命中，只是负号出现在 $a_0$；若强行迭代 $k=2$，由 (25) 得 $p_2=\sin^2 150^\circ=\frac14$，反而退回初值。

### 4.2 例2（板书原题）只做 $U_\omega$：标记不改变概率

**题目**：仍取 $N=4$、$\omega=3$，只作用 $U_\omega$，求测量分布。

**板书**：$U_\omega|s\rangle=\frac12(|0\rangle+|1\rangle+|2\rangle-|3\rangle)$，振幅为 $(\frac12,\frac12,\frac12,-\frac12)$。

**答案**：每个基态的概率都是 $|\pm\frac12|^2=\frac14$，与初态完全相同；成功概率仍是 $\frac14=\frac1N$。

**结论**：标记只改相位、不改概率。必须靠第二次反射 $D$ 把“相位差”转成“振幅差”，这就是“振幅放大”名字的来历。

**变式**：若在标记后立刻测量，得到的仍是均匀分布，Grover 没有任何优势；这说明 $D$ 不可省。若目标改成 $\omega=0$，标记后振幅为 $(-\frac12,\frac12,\frac12,\frac12)$，平均仍是 $\frac14$，扩散后得 $(1,0,0,0)$，与 $\omega=3$ 完全对称。

### 4.3 例3 $N=8$：$k^\star$、成功率与“转过头”

**题目**：$N=8$，求最优步数、成功率，并比较 $k=1,2,3$。

**思路**：$\sin\alpha=1/\sqrt8$，先算 $\alpha$，再代 $k^\star$ 公式，最后用 $p_k=\sin^2((2k+1)\alpha)$。

**板书**：

$$\sin\alpha=\frac{1}{2\sqrt2}\approx0.3536,\qquad \alpha\approx20.70^\circ=0.3614\ \text{rad}.$$

$$k_{\mathrm{ideal}}=\frac{\pi}{4\times0.3614}-\frac12\approx2.1734-0.5=1.6734,\qquad k^\star=2.$$

$$(2k^\star+1)\alpha=5\alpha\approx103.5^\circ,\qquad p_{k^\star}=\sin^2 103.5^\circ\approx0.9454.$$

**验算**：$\delta=90^\circ-103.5^\circ=-13.5^\circ$，$|\delta|=13.5^\circ\le\alpha=20.7^\circ$，满足 (28)；下界 $1-\frac18=0.875\le0.9454$，满足 (29)。

**比较**：

- $k=1$：$3\alpha\approx62.1^\circ$，$p_1\approx0.781$。
- $k=2$：$p_2\approx0.945$（最优）。
- $k=3$：$7\alpha\approx144.9^\circ$，$p_3\approx0.330$（转过头，掉得很厉害）。

**两轮迭代的振幅表（精确值）**：初态七个非目标振幅与一个目标振幅都是 $1/\sqrt8$。

| 轮次 | 非目标振幅（7 个） | 目标振幅 | 成功概率 |
|---|---|---|---|
| 初态 | $1/\sqrt8\approx0.3536$ | $1/\sqrt8\approx0.3536$ | $1/8=0.125$ |
| 1 轮后 | $1/(4\sqrt2)\approx0.1768$ | $5/(4\sqrt2)\approx0.8839$ | $25/32\approx0.781$ |
| 2 轮后 | $-1/(8\sqrt2)\approx-0.0884$ | $11/(8\sqrt2)\approx0.9723$ | $121/128\approx0.945$ |

核对：第一轮平均值 $\bar a=(7\times0.3536-0.3536)/8=0.2652$，$2\bar a=0.5303$；第二轮 $\bar a=(7\times0.1768-0.8839)/8=0.0442$，$2\bar a=0.0884$。每一步的平方和都等于 1。

**答案**：$k^\star=2$，成功率约 $94.5\%$。

**变式**：$N=16$ 时 $\alpha=\arcsin\frac14\approx14.48^\circ$，$k^\star=3$，$p\approx0.961$。$N$ 变为四倍时步数约翻倍（$k^\star\propto\sqrt N$）；$N=16\to64$ 时 $k^\star$ 从 3 到 6，就是最直接的例子。

### 4.4 例4 振幅放大：$p=1/16$ 的步数与成功率

**题目**：某电路 $A$ 的成功概率 $p=\frac1{16}$。用 AA 把成功率推到接近 1，求步数与成功率，并与朴素重复比较。

**思路**：$\sin\theta=\sqrt p=\frac14$，代 AA 的步数公式。

**板书**：

$$\theta=\arcsin\frac14\approx14.48^\circ=0.2527\ \text{rad},$$

$$k_{\mathrm{ideal}}=\frac{\pi}{4\times0.2527}-\frac12\approx3.108-0.5=2.608,\qquad k^\star=3.$$

$$p_{k^\star}=\sin^2(7\theta)=\sin^2 101.3^\circ\approx0.961.$$

**验算**：$1-p=0.9375\le0.961$，满足 $p_{k^\star}\ge1-p$；若取 $k=2$，$p=\sin^2(5\theta)=\sin^2 72.4^\circ\approx0.909$，略低。

**比较**：朴素重复期望 $1/p=16$ 次调用 $A$；AA 只需 $k^\star=3$ 次迭代，每次调用 $A$ 与 $A^\dagger$ 各一次，共 6 次调用。这就是 $1/p\to1/\sqrt p$ 的具体含义（$16\to4$ 量级）。精确说：3 次迭代里有 3 次 $A$、3 次 $A^\dagger$；若只数 $A$ 是 3，若把正反都算上是 6，两种口径都远小于 16，阶都是 $\sqrt{16}=4$。

**答案**：$k^\star=3$，成功率约 $96.1\%$。这道题也说明 AA 与 Grover 完全同构：$p=1/16$ 对应 $N=16$，所以数值与 $N=16$ 的 Grover 一模一样。

**变式**：$p=\frac14$ 时 $\theta=30^\circ$，$k^\star=1$，$p_1=1$，与 $N=4$ 的 Grover 完全一样；这说明 Grover 是 $p=1/N$ 的 AA。

### 4.5 例5 Hadamard 检验：从频率反推实部与虚部

**题目**：某 $U$ 与 $|\psi\rangle$ 满足 $z=\langle\psi|U|\psi\rangle=0.6+0.8i$。实部电路重复 $M=1000$ 次测得 $M_0=800$，虚部电路重复 $M'=1000$ 次测得 $M_0'=900$。求估计值并说明误差。

**思路**：直接用 (40)。

**板书**：

$$\operatorname{Re}z=2\times\frac{800}{1000}-1=1.6-1=0.6,$$

$$\operatorname{Im}z=2\times\frac{900}{1000}-1=1.8-1=0.8.$$

**验算**：理论 $P(0)=\frac12+\frac12\operatorname{Re}z=0.8$，与 $M_0/M=0.8$ 一致；理论 $P(0)=\frac12+\frac12\operatorname{Im}z=0.9$，与 $M_0'/M'=0.9$ 一致。$|z|^2=0.36+0.64=1$，符合酉算符在归一态上的取值上界。

**误差**：单次伯努利标准差 $\sqrt{0.8\times0.2/1000}\approx0.0126$，故 $\operatorname{Re}z$ 的误差约 $2\times0.0126\approx0.025$。

**顺带练 SWAP 检验**：若同一套电路用于 SWAP 检验，设 $|\langle\phi|\psi\rangle|^2=0.64$，则理论 $P(0)=0.5+0.32=0.82$；测得 $M_0/M=0.82$ 就反推出重叠 $0.64$，再开方得 $|\langle\phi|\psi\rangle|=0.8$。

**答案**：$\operatorname{Re}z\approx0.6$，$\operatorname{Im}z\approx0.8$，误差约 $0.025$ 量级。

**变式**：若 $M_0=500$，则 $\operatorname{Re}z=0$，说明 $z$ 纯虚；若两路都测得接近 1000，则 $z\approx1$，说明 $|\psi\rangle$ 近似是 $U$ 的本征态。

### 4.6 例6（板书原题）$F_2=H$ 与 $F_4$ 的矩阵

**题目**：写出 $N=2$ 与 $N=4$ 的 QFT 矩阵，并验证 $F_4$ 的酉性。

**板书（$N=2$）**：$\omega_2=e^{\pi i}=-1$，

$$F_2|0\rangle=\frac{1}{\sqrt2}(|0\rangle+|1\rangle)=H|0\rangle,\qquad F_2|1\rangle=\frac{1}{\sqrt2}(|0\rangle+e^{\pi i}|1\rangle)=\frac{1}{\sqrt2}(|0\rangle-|1\rangle)=H|1\rangle.$$

故 $F_2=H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}$。

**板书（$N=4$）**：$\omega_4=e^{\pi i/2}=i$，$(F_4)_{kj}=\frac12 i^{kj}$，逐行写

$$F_4=\frac12\begin{pmatrix}1&1&1&1\\1&i&-1&-i\\1&-1&1&-1\\1&-i&-1&i\end{pmatrix}.$$

第二行是 $i^0,i^1,i^2,i^3=1,i,-1,-i$；第三行是 $i^0,i^2,i^4,i^6=1,-1,1,-1$；第四行是 $i^0,i^3,i^6,i^9=1,-i,-1,i$。

**验证酉性**：取第 1 列 $c_1=\frac12(1,1,1,1)^\top$、第 2 列 $c_2=\frac12(1,i,-1,-i)^\top$：

$$c_1^\dagger c_1=\frac14(1+1+1+1)=1,\qquad c_1^\dagger c_2=\frac14(1+i-1-i)=0.$$

再取第 2、3 列：

$$c_2^\dagger c_3=\frac14\left(1\cdot1+(-i)(-1)+(-1)(1)+i(-1)\right)=\frac14(1+i-1-i)=0.$$

列向量两两正交且归一，故 $F_4$ 酉。

**对称性**：$F_4$ 还是对称矩阵（$i^{kj}=i^{jk}$），故 $F_4^\dagger=\bar F_4$，酉性也可写成 $F_4\bar F_4=I$，验证时只需查列。

**与 $F_2$ 的关系**：$F_2=H$ 说明 $N=2$ 时 QFT 退化为一个 Hadamard 门；$N=4$ 才开始出现复数相位 $i$。这也解释了为什么 $N=2$ 的 QFT 看起来“什么也没做”。

**答案**：$F_2=H$；$F_4$ 如上，酉。

**变式**：$F_4|1\rangle=\frac12(1,i,-1,-i)^\top$，直接测量四个结果的概率各 $\frac14$，验证了“QFT 输出均匀”。

### 4.7 例7（作业模板）SWAP 检验的三步推导

**题目**：给定 $|\phi\rangle,|\psi\rangle$，用 Hadamard 检验的格式推导 $P(0)=\frac12+\frac12|\langle\phi|\psi\rangle|^2$。

**思路**：把受控 $U$ 换成受控 SWAP，数据寄存器准备成 $|\phi\rangle|\psi\rangle$，照三步走。

**板书**：

第一步（$H$ 作用于辅助比特）：

$$|\Psi_1\rangle=\frac{1}{\sqrt2}\left(|0\rangle_a+|1\rangle_a\right)|\phi\rangle|\psi\rangle.$$

第二步（受控 SWAP，控制位为 $|1\rangle$ 时交换两个寄存器）：

$$|\Psi_2\rangle=\frac{1}{\sqrt2}\left(|0\rangle_a|\phi\rangle|\psi\rangle+|1\rangle_a|\psi\rangle|\phi\rangle\right).$$

第三步（再作用 $H$）：

$$|\Psi_3\rangle=\frac12|0\rangle_a\left(|\phi\rangle|\psi\rangle+|\psi\rangle|\phi\rangle\right)+\frac12|1\rangle_a\left(|\phi\rangle|\psi\rangle-|\psi\rangle|\phi\rangle\right).$$

测量辅助比特：

$$P(0)=\frac14\left\||\phi\rangle|\psi\rangle+|\psi\rangle|\phi\rangle\right\|^2=\frac14\left(2+\langle\phi\psi|\psi\phi\rangle+\langle\psi\phi|\phi\psi\rangle\right).$$

其中

$$\langle\phi\psi|\psi\phi\rangle=\langle\phi|\langle\psi|\cdot|\psi\rangle|\phi\rangle=\langle\phi|\psi\rangle\langle\psi|\phi\rangle=|\langle\phi|\psi\rangle|^2,$$

另一项是它的复共轭，两者相等。故 $P(0)=\frac14(2+2|\langle\phi|\psi\rangle|^2)=\frac12+\frac12|\langle\phi|\psi\rangle|^2$。

**答案**：$|\langle\phi|\psi\rangle|^2=2P(0)-1$；要估计模（而不是模平方），再开一次方。

**变式**：取 $|\phi\rangle=|0\rangle$、$|\psi\rangle=|+\rangle$，内积 $\frac{1}{\sqrt2}$，故 $P(0)=\frac12+\frac14=\frac34$。

### 4.8 例8 $N=64$：大 $N$ 下的步数与精度

**题目**：$N=64$，求 $k^\star$、$p_{k^\star}$，并检验下界。

**板书**：

$$\sin\alpha=\frac18,\qquad \alpha=\arcsin\frac18\approx7.1808^\circ=0.12533\ \text{rad}.$$

$$k_{\mathrm{ideal}}=\frac{\pi}{4\times0.12533}-\frac12\approx6.2669-0.5=5.7669,\qquad k^\star=6.$$

$$(2k^\star+1)\alpha=13\alpha\approx93.35^\circ,\qquad p=\sin^2 93.35^\circ\approx0.9966.$$

**验算**：$\delta=90^\circ-93.35^\circ=-3.35^\circ$，$|\delta|=3.35^\circ\le\alpha=7.18^\circ$；下界 $1-\frac1{64}=0.9844\le0.9966$。

**答案**：$k^\star=6$，成功率约 $99.66\%$。与 $N=16$（$k^\star=3$）相比，$N$ 翻四倍、步数翻倍（$3\to6$），符合 $\frac{\pi}{4}\sqrt N$ 的增长。

### 4.9 例9 证明 $U_\omega G U_\omega=R(-2\alpha)$

**题目**：在基 $B=(|r\rangle,|\omega\rangle)$ 下证明 $U_\omega G U_\omega=R(-2\alpha)$，并解释它的含义。

**思路**：用 $G=DU_\omega$ 与 $U_\omega^2=I$，把三个矩阵按顺序相乘。

**板书**：记 $c=\cos2\alpha$、$s=\sin2\alpha$，则 $[G]_B=\begin{pmatrix}c&-s\\s&c\end{pmatrix}$。

$$[U_\omega G U_\omega]_B=\begin{pmatrix}1&0\\0&-1\end{pmatrix}\begin{pmatrix}c&-s\\s&c\end{pmatrix}\begin{pmatrix}1&0\\0&-1\end{pmatrix}.$$

先左乘 $\operatorname{diag}(1,-1)$：

$$\begin{pmatrix}1&0\\0&-1\end{pmatrix}\begin{pmatrix}c&-s\\s&c\end{pmatrix}=\begin{pmatrix}c&-s\\-s&-c\end{pmatrix}.$$

再右乘 $\operatorname{diag}(1,-1)$：

$$\begin{pmatrix}c&-s\\-s&-c\end{pmatrix}\begin{pmatrix}1&0\\0&-1\end{pmatrix}=\begin{pmatrix}c&s\\-s&c\end{pmatrix}=R(-2\alpha).$$

**含义**：用 $U_\omega$ 共轭 $G$ 会把旋转方向反过来，等价于 $G^{-1}$。因为 $G=DU_\omega$，所以 $U_\omega G U_\omega=U_\omega D=G^{-1}$；这从代数上解释了“先 $D$ 后 $U_\omega$ 会越转越远”。

**变式**：同理 $D G D=G^{-1}=R(-2\alpha)$；但**只共轭 $D$** 得到的 $U_\omega D U_\omega$ 仍是反射，不是旋转，不要与共轭 $G$ 混淆。

### 4.10 变式与自测式小问

- **变式 1（边界）**：$N=2$ 时 $k^\star$ 取 0 或 1 都使 $p=\frac12$，Grover 无法做得更好。为什么？因为 $\alpha=45^\circ$，无论转多少度，$|r\rangle$ 与 $|\omega\rangle$ 的振幅平方都是 $\frac12$。
- **变式 2（取整）**：$N=8$ 时 $k_{\mathrm{ideal}}=1.673$，若误用下取整得 $k=1$，成功率从 $0.945$ 掉到 $0.781$。这说明“四舍五入”不是形式要求，而是成功率下界证明的前提。
- **变式 3（AA 的 $p$ 未知）**：若不知道 $p$，不能直接算 $k^\star$；标准做法是用指数搜索逐步倍增试探，复杂度只多一个对数因子【补充】。
- **变式 4（$N=2$）**：$\alpha=45^\circ$，$p_k=\sin^2((2k+1)45^\circ)$。$k=0$ 得 $\frac12$，$k=1$ 得 $\sin^2 135^\circ=\frac12$，$k=2$ 得 $\sin^2 225^\circ=\frac12$，永远 $\frac12$。原因是 $|s\rangle$ 与 $|r\rangle$、$|\omega\rangle$ 的夹角都是 $45^\circ$，旋转只是在两个基之间来回交换，无法把概率集中；这也说明下界 $1-1/N=\frac12$ 是紧的。
- **变式 5（顺序反了）**：计算 $U_\omega D$ 在基 $B$ 下的矩阵：$[U_\omega]_B[D]_B=\begin{pmatrix}\cos2\alpha&\sin2\alpha\\-\sin2\alpha&\cos2\alpha\end{pmatrix}=R(-2\alpha)$。它把态往反方向转，目标振幅越转越小，所以“先标记后扩散”的顺序不能交换。

## 5. 易错点与反例

### 5.1 求平均时漏掉负号

**错法**：$N=4$、振幅 $(\frac12,\frac12,\frac12,-\frac12)$，把平均值算成 $\frac{1+1+1+1}{4}\cdot\frac12=\frac12$，于是 $2\bar a=1$，扩散后得到 $(\frac12,\frac12,\frac12,\frac32)$，概率和都不是 1。

**正确**：平均值必须带符号，$\bar a=\frac{1+1+1-1}{4\cdot2}=\frac14$，$2\bar a=\frac12$。这是本讲最高频的计算错误，老师点名过。自检：若误用 $\bar a=\frac38$，则 $2\bar a=\frac34$，扩散后 $a'_0=\frac14$、$a'_3=\frac54$，平方和为 $3\times\frac1{16}+\frac{25}{16}=\frac{28}{16}\ne1$，立刻能发现。

### 5.2 把 $2\bar a$ 当成逐位变化的量

**错法**：对每一位分别算“两倍的本位平均”，得到不同的数。

**正确**：$\bar a$ 是全分量共用的一个数，$2\bar a$ 只算一次，然后对每个 $x$ 做 $a_x\mapsto2\bar a-a_x$。可以记成“先把所有振幅搬到 $2\bar a$ 的镜像位置”。

### 5.3 认为 $k$ 越大越好

**错法**：既然每次迭代都让目标振幅变大，那就多迭代几次。

**正确**：$p_k=\sin^2((2k+1)\alpha)$ 是振荡的，转头后会掉下来。反例：$N=4$、$\alpha=30^\circ$，$k=1$ 时 $p=1$，$k=2$ 时 $p=\sin^2 150^\circ=\frac14$，$k=3$ 时 $p=\sin^2 210^\circ=\frac14$。Grover 与不动点迭代的本质区别就在这里：它必须恰好停在 $k^\star$。振荡的周期约为 $\frac{\pi}{2\alpha}\approx\frac{\pi}{2}\sqrt N$ 步，因为 $\sin^2$ 的周期是 $\pi$，而每步角度增加 $2\alpha$。

### 5.4 把 $\sqrt N$ 说成指数加速

**错法**：说“Grover 实现了指数加速”。

**正确**：Grover 是平方根加速，$\Theta(N)\to\Theta(\sqrt N)$，仍是指数级的 $2^{n/2}$（以比特数 $n$ 计），只是指数减半。

【复习推断】讲义的复杂度表把“FFT 相对 DFT”标成“指数（相对 $N^2$）”，这个措辞要小心：以 $n=\log_2N$ 为输入规模，FFT 仍是 $O(n2^n)$，并非多项式；FFT 相对 DFT 只是 $O(N^2)\to O(N\log N)$ 的多项式级改进。真正把规模变成 $n$ 的多项式的是 QFT（$n^2$），所以“指数加速”只应安在 QFT 上。考试填表可按讲义数字，但论述题不要写“FFT 相对 DFT 是指数加速”。正确表述示例：Grover 相对经典无序搜索是平方根加速；QFT 相对 FFT 才是以比特数计的指数加速。

### 5.5 混淆查询复杂度与门复杂度

**错法**：问“Grover 的复杂度”时答 $O(\sqrt N\log N)$，或问“总门数”时只答 $\Theta(\sqrt N)$。

**正确**：查询复杂度（调用黑箱 $U_\omega$ 的次数）是 $\Theta(\sqrt N)$，这是本课程主推口径；门复杂度（含 $H$、多控 $Z$）是 $O(\sqrt N\log N)$。题目若明确说“总的门数”，才补 $\log N$。

### 5.6 以为写出了 $U_\omega=I-2|\omega\rangle\langle\omega|$ 就等于知道 $\omega$

**错法**：由矩阵形式断言 $\omega$ 已知，因此 Grover 没有意义。

**正确**：矩阵只是黑箱作用的等价写法；物理上只能调用，不能读取内部，也不能从调用结果反推 $\omega$（测量分布不变）。每一次调用计一次查询。查询模型的正式表述是：算法只能以 $|x\rangle\mapsto(-1)^{f(x)}|x\rangle$ 的方式访问 $f$，不能读代码、不能求导、不能查询 $f$ 的经典描述。

### 5.7 Hadamard 检验中把范数平方算成 $2+2z$

**错法**：$\||\psi\rangle+U|\psi\rangle\|^2=1+z+z+1=2+2z$。

**正确**：第二项是 $\langle\psi|U^\dagger|\psi\rangle=\bar z$，不是 $z$；正确结果是 $2+z+\bar z=2+2\operatorname{Re}z$。同理，讲义推导中把 $\langle\psi|U^\dagger|\psi\rangle$ 写成 $z$ 是笔误，应为 $\bar z$。$z$ 带虚部时，这个差别直接决定 $P(0)$ 对不对。完整写法：

$$\||\psi\rangle+U|\psi\rangle\|^2=\langle\psi|\psi\rangle+\langle\psi|U|\psi\rangle+\langle\psi|U^\dagger|\psi\rangle+\langle\psi|U^\dagger U|\psi\rangle=2+z+\bar z.$$

### 5.8 以为测 QFT 的输出能读出相位

**错法**：对 $F_N|j\rangle$ 直接测量，期望看到与 $j$ 有关的分布。

**正确**：$P(x\mid j)=\frac1N$ 与 $j$ 无关，输出完全均匀。相位藏在相对相位里，必须再做逆变换（干涉）才能转成概率差异。

### 5.9 记号 $\omega$ 与 $\omega_N$ 混用

**错法**：在 QFT 证明中把单位根 $\omega_N=e^{2\pi i/N}$ 写成 $\omega$，与目标下标 $\omega$ 冲突，导致“$\omega$ 到底是数还是态”说不清。

**正确**：目标下标用 $\omega$、目标态 $|\omega\rangle$；单位根一律写 $\omega_N$，并在首次出现时注明“$N$ 次单位根”。

### 5.10 取整用下取整

**错法**：$k^\star=\lfloor k_{\mathrm{ideal}}\rfloor$。

**正确**：必须四舍五入，才能保证 $|k^\star-k_{\mathrm{ideal}}|\le\frac12$，进而 $|\delta|\le\alpha$、$p_{k^\star}\ge1-\frac1N$。用下取整时误差可达 $2\alpha$，下界不成立。反例：$N=8$，$k_{\mathrm{ideal}}=1.673$，下取整得 1，成功率从 $0.945$ 掉到 $0.781$。

### 5.11 扩散算符线路中的全局相位

**错法**：认为 $D_0=2|0^{\otimes n}\rangle\langle0^{\otimes n}|-I$ 就是“只给 $|0\cdots0\rangle$ 加负号”。

**正确**：$D_0$ 保持 $|0\cdots0\rangle$ 不变、翻转其余基态；它与 $I-2|0\cdots0\rangle\langle0\cdots0|$ 相差全局相位 $-1$，物理等价。标准线路是 $H^{\otimes n}X^{\otimes n}(C^nZ)X^{\otimes n}H^{\otimes n}$，其中多控 $Z$ 翻转 $|1\cdots1\rangle$ 的相位，两侧的 $X$ 把它搬到 $|0\cdots0\rangle$。写成式子就是

$$H^{\otimes n}X^{\otimes n}\left(I-2|1\cdots1\rangle\langle1\cdots1|\right)X^{\otimes n}H^{\otimes n}=I-2|s\rangle\langle s|=-D,$$

与 $D$ 只差全局相位 $-1$，物理上等价，可以放心当 $D$ 用。

### 5.12 成功率下界证明中忽略单调性条件

**错法**：由 $|\delta|\le\alpha$ 直接写 $\cos\delta\ge\cos\alpha$。

**正确**：要先说明 $|\delta|\le\alpha<\frac{\pi}{2}$，且 $\cos$ 在 $[0,\frac{\pi}{2}]$ 上单调递减。若 $\alpha$ 接近 $\frac{\pi}{2}$（如 $N=2$、$\alpha=45^\circ$），结论仍成立但已取到边界，不能进一步放缩。

### 5.13【补充】多解时公式要改

讲义只讨论“唯一解”。若共有 $M$ 个解，则 $\sin\alpha=\sqrt{M/N}$，$k^\star\approx\frac{\pi}{4}\sqrt{N/M}$，初态成功概率为 $M/N$。$M$ 未知时还要先估计 $M$（量子计数）。这是 Grover 的标准推广，考试若出现“多个目标”按此处理；不要直接把 $1/\sqrt N$ 代进去。

### 5.14 把振幅当概率

**错法**：算出目标振幅 $0.8839$，就说成功率是 $88.39\%$。

**正确**：概率是振幅的模平方，$0.8839^2\approx0.781$。振幅可以为负、可以是复数，概率必须非负且总和为 1；每次算完用“平方和为 1”自检。

### 5.15 以为反射会改变范数

**错法**：认为 $U_\omega$ 与 $D$ 是“操作”，会把态的长度改掉，所以概率和不再为 1。

**正确**：反射是酉变换，保范数；$U_\omega^2=I$、$D^2=I$、$D=D^\dagger$。计算时若出现平方和不为 1，一定是算术错，不是算符错。

### 5.16 小 $N$ 直接套渐近式 $k^\star\approx\frac{\pi}{4}\sqrt N$

**错法**：任何 $N$ 都用 $k^\star\approx\frac{\pi}{4}\sqrt N$。**正确**：这是 $N\gg1$ 的渐近式。$N=4$ 时它给出 $1.57$，四舍五入成 2，而精确值 $k^\star=1$（$\alpha=30^\circ$）；按 2 次迭代会把成功率从 1 打到 $\frac14$。小 $N$ 必须用含 $\arcsin$ 的精确式。

### 5.17【补充】以为“经典模拟也能享受加速”

**错法**：写个程序存下 $N$ 个振幅、跑 Grover，就宣称比线性搜索快。

**正确**：经典模拟要存 $2^n$ 个复振幅，每次迭代 $O(N)$，$k^\star$ 次共 $O(N\sqrt N)$，比经典线性搜索 $O(N)$ 还慢。Grover 的优势只在真实量子硬件上；小规模模拟只用于验证公式。

### 5.18 把成功率下界当成精确值

**错法**：认为 $p_{k^\star}$ 一定等于 $1-\frac1N$，或认为只要 $k=k^\star$ 就必成功。

**正确**：$1-\frac1N$ 是**最坏情形下界**。$k_{\mathrm{ideal}}$ 为整数时 $p=1$（如 $N=4$），否则 $p$ 落在 $1-\frac1N$ 与 1 之间：$N=8$ 时 $p\approx0.945>0.875$，$N=64$ 时 $p\approx0.9966>0.9844$。考试写“$\ge$”，不要写“$=$”。

## 6. 考点清单

### 6.1 课堂强调（按老师强调程度排序）

六个点的共同套路：先写二维基下的矩阵，再用旋转矩阵乘初始坐标，最后代 $k^\star$ 与 $p_k$；计算题、证明题都能套，差别只在最后问的是概率、步数还是复杂度。

1. **$U_\omega$ 与 $D$ 的矩阵推导**（证明题/计算题）：在基 $B=(|r\rangle,|\omega\rangle)$ 下，$[U_\omega]_B=\operatorname{diag}(1,-1)$，$[D]_B=\begin{pmatrix}\cos2\alpha&\sin2\alpha\\ \sin2\alpha&-\cos2\alpha\end{pmatrix}$，$[G]_B=R(2\alpha)$。老师板书逐项算过。
2. **$G^k|s\rangle$ 的闭式与 $p_k=\sin^2((2k+1)\alpha)$**（计算题）：用旋转矩阵乘初始坐标 $(\cos\alpha,\sin\alpha)^\top$，一步到位。
3. **为什么 $k$ 不能太大**（简答题）：$p_k$ 振荡，$\sin^2$ 会回头；与不动点迭代对比。
4. **$k^\star$ 与 $\delta\le\alpha$ 的取整误差分析**（证明题）：由此得 $p_{k^\star}\ge1-\frac1N$，故只需 $O(1)$ 次重复。
5. **AA 的复杂度口径**（辨析题）：$O(1)$ 次重复 $\times\,O(1/\sqrt p)$ 次迭代 $=\,O(1/\sqrt p)$ 次 $A$ 调用。老师专门回答了同学的疑问。
6. **Hadamard 检验的概率式与共轭转置陷阱**（计算题/改错题）：$\||\psi\rangle+U|\psi\rangle\|^2=2+2\operatorname{Re}z$，不是 $2+2z$。

老师课上点名的失分细节：$a$ 要带负号求平均（例1中 $\frac{1+1+1-1}{8}=\frac14$）；$2\bar a$ 是所有位置同一个数；$\sqrt N$ 是平方根加速不是指数；查询复杂度与门复杂度要分清；单位根 $\omega_N$ 与目标 $\omega$ 要写清楚；QFT 直接测量均匀、不能直接读相位。

**答题模板**：计算题按六步走——① 写 $N$、$\alpha=\arcsin(1/\sqrt N)$；② 写 $k_{\mathrm{ideal}}$ 与 $k^\star$；③ 列振幅表或写 $G^k|s\rangle$；④ 算 $p_{k^\star}$；⑤ 验证 $p_{k^\star}\ge1-\frac1N$；⑥ 写查询复杂度。证明题按三步走——写基 $B$ 下 $[U_\omega]_B$、$[D]_B$；相乘得 $[G]_B=R(2\alpha)$；用 $|\delta|\le\alpha$ 推成功率下界。

### 6.2 复习推断（可能考的补充题型）

- 【复习推断】给 $N=8$ 或 $N=16$，要求算 $k^\star$、$p_{k^\star}$ 并验证下界。步骤固定：$\alpha=\arcsin(1/\sqrt N)$ → $k_{\mathrm{ideal}}$ → 四舍五入 → 代 $p_k$。
- 【复习推断】给一个具体的 $p$（如 $\frac1{16}$），要求写 AA 的 $k^\star$ 与调用次数，并与 $1/p$ 对比。
- 【复习推断】Hadamard 检验给 $M_0,M$ 反推 $\operatorname{Re}z$，或给 $z$ 正推 $P(0)$；SWAP 检验给 $|\langle\phi|\psi\rangle|^2$ 求 $P(0)$。
- 【复习推断】验证 $F_4$ 的酉性（任取两列做内积），或写出 $F_4|j\rangle$ 并说明测量均匀。
- 【复习推断】$N=2$ 的边界：$p\equiv\frac12$，说明 Grover 在最小规模上无优势，同时验证下界取等。
- 【复习推断】把 Grover 的证明改写成 AA 的证明（$\alpha\to\theta$、$|\omega\rangle\to|G\rangle$、$|r\rangle\to|B\rangle$），考查“同构”理解。
- 【复习推断】问“$D$ 的线路为什么不含查询”，答：$D=H^{\otimes n}D_0H^{\otimes n}$，只用 $H$ 与多控门。
- 【复习推断】给 $N=8$，要求写出两轮迭代的振幅表并核对平方和为 1（4.3 的表）。
- 【复习推断】辨析题：$p_k$ 为什么会振荡，而不动点迭代为什么单调收敛？答：Grover 是旋转，角度超过 $\frac{\pi}{2}$ 后正弦回落；不动点迭代是压缩映射，误差单调减小。
- 【复习推断】改错题：把 $\delta$ 定义中的 $(2k+1)\alpha$ 写成 $2k\alpha$，或把 $\frac{\pi}{4\alpha}$ 写成 $\frac{\pi}{2\alpha}$，要求找出并改正。
- 【复习推断】作图题：画出 $p_k$ 随 $k$ 的曲线，标出 $k^\star$、$1-\frac1N$ 的水平线与“转过头”的位置。
- 【复习推断】给 $N=64$ 求 $k^\star$ 与成功率（答：$k^\star=6$，$p\approx0.9966$）。
- 【复习推断】辨析题：$DU_\omega D$ 是不是旋转？答：不是，反射共轭反射仍是反射；只有两个反射相乘才是旋转。

**复习建议**：先把 4.1 的振幅表默写一遍，再独立推 2.3 的三个矩阵，最后用 4.3 的 $N=8$ 检验公式；三件事做完，本章的计算题与证明题基本全覆盖。

### 6.3 本讲作业与课堂安排

**作业（两道，均来自板书）**：

1. **SWAP 检验**：仿照 Hadamard 检验的格式，写出电路三步后的态（整理成 $\frac12|0\rangle(\cdots)+\frac12|1\rangle(\cdots)$），计算 $P(0)$，验证出现 $|\langle\phi|\psi\rangle|^2$，并说明如何由此估计 $|\langle\phi|\psi\rangle|$。
2. **验证 $F_N$ 酉**：利用 $\sum_{j=0}^{N-1}\omega_N^{j(\ell-k)}=N\delta_{k\ell}$，证明 $F_N^\dagger F_N=I$。

作业 2 的完整步骤：写 $(F_N^\dagger F_N)_{k\ell}=\frac1N\sum_{j=0}^{N-1}\omega_N^{j(\ell-k)}$；$r=\ell-k=0$ 时和为 $N$；$r\ne0$ 时是等比级数，$q^N=\omega_N^{rN}=1$，故和为 0；于是矩阵等于单位阵 $I$。

作业 1 的答案要点：$|\Psi_3\rangle=\frac12|0\rangle(|\phi\rangle|\psi\rangle+|\psi\rangle|\phi\rangle)+\frac12|1\rangle(|\phi\rangle|\psi\rangle-|\psi\rangle|\phi\rangle)$；$P(0)=\frac14(2+2|\langle\phi|\psi\rangle|^2)$；故 $|\langle\phi|\psi\rangle|=\sqrt{2P(0)-1}$。

**作业评分点**：作业 1 看四步——三步后的态是否整理成 $\frac12|0\rangle(\cdots)+\frac12|1\rangle(\cdots)$、范数展开是否出现交叉项、内积 $\langle\phi\psi|\psi\phi\rangle$ 是否化简成 $|\langle\phi|\psi\rangle|^2$、最后是否说明开方；作业 2 看四步——矩阵元写法、等比级数公比、$q^N=\omega_N^{rN}=1$、$\delta_{k\ell}$ 的结论。

**课堂通知（据录音整理）**：当日下午数学院 401 有学术报告，报告人曾在 ICM 作邀请报告，老师建议去听，一方面听内容，一方面看别人怎么做报告，因为期中要做 presentation；期中 presentation 的分组由原定 7–8 人一组调整为约 4 人一组，报告分两场进行（本班教室与学院报告厅）。

## 7. 三分钟自测

**题 1**：写出相位标记算符的两种形式，并说明为什么它们等价。

**答案要点**：$U_\omega|x\rangle=(-1)^{f(x)}|x\rangle$ 与 $U_\omega=I-2|\omega\rangle\langle\omega|$。分 $x=\omega$ 与 $x\ne\omega$ 两种情形，利用 $\langle\omega|\omega\rangle=1$、$\langle\omega|x\rangle=0$ 验证。顺带记住 $U_\omega^\dagger=U_\omega$、$U_\omega^2=I$。

**题 2**：$N=4$、$\omega=2$，初态为均匀叠加。写出一次 Grover 迭代后的态与成功概率。

**答案要点**：$|s\rangle=\frac12(|0\rangle+|1\rangle+|2\rangle+|3\rangle)$；$U_\omega$ 后 $(\frac12,\frac12,-\frac12,\frac12)$；$\bar a=\frac14$、$2\bar a=\frac12$；$D$ 后 $(0,0,1,0)$，即 $|2\rangle$，成功率 1。

**题 3**：证明一次 $G$ 迭代是旋转 $2\alpha$，并写出 $[G]_B$。

**答案要点**：以 $|r\rangle$ 为 $x$ 轴、$|\omega\rangle$ 为 $y$ 轴，$U_\omega=R_0=\operatorname{diag}(1,-1)$，$D=R(\alpha)R_0R(-\alpha)$；用 $R(-\alpha)=R_0R(\alpha)R_0$ 得 $G=R(2\alpha)$。矩阵为 $\begin{pmatrix}\cos2\alpha&-\sin2\alpha\\ \sin2\alpha&\cos2\alpha\end{pmatrix}$。可用行列式自检：$\cos^2 2\alpha+\sin^2 2\alpha=1$。

**题 4**：为什么 $k$ 不能无限增大？举一个 $N=4$ 的反例。

**答案要点**：$p_k=\sin^2((2k+1)\alpha)$ 振荡。$N=4$、$\alpha=30^\circ$，$k=1$ 时 $p=1$，$k=2$ 时 $p=\sin^2 150^\circ=\frac14$。

**题 5**：把 $k^\star$ 的取整改成下取整，$\delta$ 的界会变成多少？对成功率下界有什么影响？

**答案要点**：下取整只能保证 $|k^\star-k_{\mathrm{ideal}}|<1$，故 $|\delta|<2\alpha$；$p_{k^\star}=\cos^2\delta\ge\cos^2(2\alpha)$，不再有 $1-\frac1N$ 的下界（除非 $\alpha$ 很小仍可估，但证明要重写）。补充：若 $k_{\mathrm{ideal}}$ 恰为半整数，四舍五入取哪边都满足 $|\delta|\le\alpha$（此时 $|\delta|=\alpha$），下界仍成立。

**题 6**：AA 的成功率已经 $\ge1-p$，为什么复杂度还是 $O(1/\sqrt p)$ 而不是 $O(1)$？

**答案要点**：重复测量次数是 $O(1)$，但每次成功前要迭代 $k^\star\approx\frac{\pi}{4\sqrt p}$ 次，每次迭代调用 $A$（含 $A^\dagger$）；总代价按对 $A$ 的调用次数计，故为 $O(1/\sqrt p)$。一句话：$O(1)$ 数的是“测几次”，$O(1/\sqrt p)$ 数的是“制备几次”。

**题 7**：写出 Hadamard 检验实部电路三步后的态与 $P(0)$，并说明为什么不能写成 $2+2z$。

**答案要点**：$|\Psi_3\rangle=\frac12|0\rangle(|\psi\rangle+U|\psi\rangle)+\frac12|1\rangle(|\psi\rangle-U|\psi\rangle)$；$P(0)=\frac14\||\psi\rangle+U|\psi\rangle\|^2=\frac12+\frac12\operatorname{Re}z$。交叉项是 $z+\bar z$，$\langle\psi|U^\dagger|\psi\rangle=\bar z$，所以不能写成 $2z$。

**题 8**：写出 $F_4$ 的第二行，并说明输入 $|1\rangle$ 时直接测量的输出分布。

**答案要点**：第二行为 $\frac12(1,i,-1,-i)$；$F_4|1\rangle=\frac12(|0\rangle+i|1\rangle-|2\rangle-i|3\rangle)$，四个结果概率各 $\frac14$，与 $j$ 无关。这也说明 $F_4$ 的第 2 列就是输入 $|1\rangle$ 的振幅列。

<!-- 关键词：Grover 搜索 Grover search 相位标记 phase oracle 相位 oracle 扩散算符 diffusion operator 关于均值反射 inversion about mean 振幅放大 amplitude amplification AA 旋转角 rotation angle 2α 成功概率 success probability 最优迭代次数 optimal iterations k* 二次加速 quadratic speedup 查询复杂度 query complexity 门复杂度 gate complexity 成功率下界 1-1/N Hadamard 检验 Hadamard test SWAP 检验 SWAP test 量子傅里叶变换 QFT DFT 酉矩阵 unitary 均匀叠加 uniform superposition 振幅表 amplitude table 转过头 over-rotation -->

