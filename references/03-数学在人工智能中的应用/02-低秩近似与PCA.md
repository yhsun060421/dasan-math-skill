# 第2章 低秩近似、SVD 与 PCA

> 适用课程：数学在人工智能中的应用 ｜ 对应：第2次课（第11–13节，2026-09-24）｜ 关键词：低秩近似、奇异值分解、SVD、Frobenius 范数、Eckart–Young–Mirsky 定理、截断 SVD、重构误差、主成分分析、PCA、目标秩、解释方差、投影矩阵

> 来源：第2次课课堂讲义（共22页，含第一讲、第二讲、第三讲与附录A）。原讲义中「核心」「重点」「重点关注」「留作习题」「课本出处」等标注，本笔记统一转写为【课堂强调】；本笔记自行补充或推断的内容，标为【复习推断】或【补充】。讲义目录中的全部小节均已覆盖。

## 0. 本章地图

本章只回答一个问题：给定一个 $d\times N$ 的数据矩阵 $X$，能否找到一个秩不超过 $k$ 的矩阵 $\hat X$，使它在 Frobenius 范数意义下离 $X$ 最近？答案是**截断奇异值分解（truncated SVD）**；如果把数据先减去均值，同一套推导就变成**主成分分析（principal component analysis, PCA）**。

一句话直觉：高维数据往往「住」在一个低维子空间附近，低秩近似就是把这个子空间找出来，再把每个样本投影上去，用 $k$ 个坐标代替原来的 $d$ 个坐标。

知识链如下：

维数灾难 → 降维就是降秩 → 用 Frobenius 范数度量「接近」 → 带秩约束的优化问题 → 逐样本正交投影（最近点存在且唯一）→ 编码 $Z=W^\top X$、解码 $\hat X=WW^\top X$ → 投影矩阵 $P=WW^\top$ → 困难集中在选字典 $W$ → 对 $C=XX^\top$ 谱分解、换元 $Y=U^\top W$ → 上界 $\sum_i\lambda_i\zeta_i\le\sum_{i\le k}\lambda_i$ → 最优字典 $W^\star=U_k$ → 主定理 $\hat X^\star=U_k\Sigma_kV_k^\top$ → 误差公式 $\|X-\hat X^\star\|_F^2=\sum_{i>k}\sigma_i^2$ → PCA → 目标秩 $k$ 的选择。

三节课的分工如下。

| 讲次 | 主要内容 |
|---|---|
| 第一讲 | 维数灾难与流形假设、低秩近似到底降什么、矩阵的秩、单位正交基与坐标、Frobenius 范数、把问题写成优化问题、记号约定 |
| 第二讲 | 正交投影定理、逐样本最优逼近、字典矩阵 $W$、编码与解码的矩阵化、投影矩阵 $P=WW^\top$ 的两条性质 |
| 第三讲 | 预备引理、目标函数展开、谱分解与换元、上界命题的完整证明、$W^\star=U_k$、主定理（截断 SVD）、误差公式、高斯图像例题 |

**符号约定**（全章统一）：

| 记号 | 含义 | 维数 |
|---|---|---|
| $d$ | 原始数据维数（每个样本的坐标个数） | — |
| $N$ | 样本个数 | — |
| $k$ | 目标秩（降维后的子空间维数），$k\le r$ | — |
| $r$ | 原始矩阵的秩，$r=\operatorname{rank}(X)\le\min(d,N)$ | — |
| $X=[x_1,\dots,x_N]$ | 原始数据矩阵，每列一个样本 | $d\times N$ |
| $x_m$ | 第 $m$ 个原始样本 | $d\times 1$ |
| $\hat X=[\hat x_1,\dots,\hat x_N]$ | 低秩近似后的数据矩阵 | $d\times N$ |
| $\hat x_m$ | 第 $m$ 个重构样本（仍是 $d$ 维） | $d\times 1$ |
| $W=[w_1,\dots,w_k]$ | 字典矩阵，$k$ 个单位正交基按列排列 | $d\times k$ |
| $z_m=W^\top x_m$ | 第 $m$ 个样本的低维坐标（编码） | $k\times 1$ |
| $Z=W^\top X$ | 全部样本的坐标矩阵 | $k\times N$ |
| $C=XX^\top$ | 样本外积矩阵（中心化并除以 $N$ 后才是协方差） | $d\times d$ |
| $\lambda_i$ | $C$ 的第 $i$ 大特征值，降序排列 | 标量 |
| $\sigma_i$ | $X$ 的第 $i$ 大奇异值，$\sigma_i=\sqrt{\lambda_i}$ | 标量 |
| $U,\Sigma,V$ | $X=U\Sigma V^\top$ 的 SVD 三因子 | $d\times d$、$d\times N$、$N\times N$ |
| $U_k,\Sigma_k,V_k$ | 只取前 $k$ 列（行）的截断因子 | $d\times k$、$k\times k$、$N\times k$ |
| $P$ | 投影矩阵 $P=WW^\top$ | $d\times d$ |
| $\mathcal W$ | 由 $w_1,\dots,w_k$ 张成的子空间 | $k$ 维子空间 |
| $S$ | 中心化数据的协方差矩阵 $S=\frac1N X_cX_c^\top$ | $d\times d$ |

**一个必须提前说清的记号冲突**：样本坐标记作 $z_m$（$k$ 维向量）；而在第三讲证明中，讲义用 $z_i$ 表示矩阵 $Y$ 第 $i$ 行的平方范数（标量）。二者不是同一个对象。为避免混淆，本章把证明中的标量记作 $\zeta_i$，并注明「讲义记作 $z_i$」。

## 1. 核心概念

### 1.1 从维数灾难到降维

**人话**：维数一高，数据就「稀」了。同样多的样本撒到高维空间里，彼此距离都差不多远，任何基于距离或密度的算法都会失灵；同时存储和计算的开销也按维数指数增长。

**严格说法**：设数据维数为 $d$。若每个坐标只取 $10$ 个离散值，则整个空间有 $10^d$ 个格子；要在每个格子里都有一个样本，样本量就得随 $d$ 指数增长。这就是**维数灾难（curse of dimensionality）**。因此希望把数据映射到一个低维空间，同时尽量保留原来的信息、结构或模式。

**降维的目标不是「随便丢坐标」**。丢掉若干坐标（例如只保留前两列）是一种粗暴的降维，可能把关键方向一并丢掉；本章要找的是一组「最能代表数据」的方向，把样本投影到这组方向上。

**流形假设（manifold hypothesis）**：数据表面上分布在高维空间 $\mathbb R^d$ 中，但实际上（近似地）落在其中一个低维流形上。形象地说就是「高维外衣、低维内核」：一张纸在三维空间里是二维的，一条曲线在平面上是一维的。流形假设是我们能用低维坐标近似描述数据的前提。

**最小例子**：三维空间中所有样本都落在平面 $z=0$ 上。虽然每个样本写成 $(x,y,0)$ 仍是三个数，但本质上只需要两个坐标 $(x,y)$ 就能无损描述。这就是把三维数据降到二维。

**常见误解**：降维不等于「把样本数量变少」，也不等于「把每个向量的长度变短」。降维降的是样本集合所张成的线性空间的维数。

### 1.2 低秩近似：到底「降」的是什么

设数据为 $N$ 个向量 $x_1,\dots,x_N\in\mathbb R^d$，按列排成矩阵

$$
X=\begin{pmatrix} x_1 & x_2 & \cdots & x_N\end{pmatrix}\in\mathbb R^{d\times N}.
$$

**低秩近似（low-rank approximation）的初步定义**：寻找矩阵 $\hat X\in\mathbb R^{d\times N}$，使得

$$
\operatorname{rank}(\hat X)\le k,\qquad \operatorname{rank}(X)>k,
$$

并希望 $\hat X\approx X$。一般 $k\ll r=\operatorname{rank}(X)$，所以这是一种压缩。

**老师专门澄清的误解（本章最重要的概念辨析）**：所谓「降维」，**不是**把每个样本 $x_m$ 的维数从 $d$ 砍成 $k$；而是把由这些样本张成的线性空间（列空间）的维数降下来。降维后得到的仍是一批 $d$ 维向量 $\hat x_1,\dots,\hat x_N$，只是它们全体被限制在一个 $k$ 维子空间内。

也就是说：

- 原始样本 $x_m$ 是 $d$ 维的；
- 重构样本 $\hat x_m$ 仍是 $d$ 维的，但它只能在一个 $k$ 维子空间里活动；
- 真正变成 $k$ 维的是**坐标** $z_m=W^\top x_m$。

【课堂强调】老师原话大意：「这里的降维并不是说把每一个向量的维度降低，而是把你这个向量形成的线性空间的维数降低」。这是本讲最容易被误解、也最常被考到的一处概念辨析。

**最小例子**：二维平面上的三个点 $(1,1),(2,2),(3,3)$ 都在直线 $y=x$ 上。取 $k=1$，重构后仍是二维点，但它们都落在这条直线上；每个点用一个坐标（沿直线的位置）就能描述。

**为什么秩能刻画「降维」**：$\operatorname{rank}(\hat X)\le k$ 等价于「$\hat X$ 的所有列向量都落在同一个 $k$ 维子空间里」，也等价于「$\hat X$ 的每一列都可由 $k$ 个线性无关的向量线性表示」。这正是「用 $k$ 个方向概括全部样本」。

### 1.3 矩阵的秩

**定义**：把矩阵的列向量全体看成一个线性空间（列空间），其极大线性无关组的向量个数称为矩阵的**秩（rank）**，记 $\operatorname{rank}(\cdot)$，也就是列空间的维数。矩阵的行秩等于列秩，所以秩也等于行空间的维数。

**基本事实**：

- $0\le\operatorname{rank}(X)\le\min(d,N)$；
- $\operatorname{rank}(X)=r$ 当且仅当 $X$ 有 $r$ 个线性无关的列，且任意 $r+1$ 个列都线性相关；
- $\operatorname{rank}(\hat X)\le k$ 当且仅当存在 $d\times k$ 的矩阵 $W$ 和 $k\times N$ 的矩阵 $Z$，使 $\hat X=WZ$。

最后一条是本章所有推导的起点：秩不超过 $k$ 的矩阵一定能「分解成 $d\times k$ 乘 $k\times N$」的形式。

**最小例子**：

$$
X=\begin{pmatrix}1&2\\2&4\end{pmatrix}.
$$

第二列是第一列的 $2$ 倍，两列线性相关，故 $\operatorname{rank}(X)=1$。取 $k=1$ 可以完全重构，误差为零。

**常见误解**：秩是「矩阵的大小」或「非零元素的个数」。都不对。秩是列空间维数；一个 $100\times 100$ 的矩阵完全可能秩为 $1$（所有列成比例）。

### 1.4 基向量、单位正交与坐标

生成子空间的 $k$ 个线性无关向量称为**基向量（basis vectors）**，记 $w_1,\dots,w_k$。极大线性无关组的选法有很多种；为计算简便，我们对它附加一个自然条件——单位正交。

**单位正交组（orthonormal set）**：称 $w_1,\dots,w_k$ 单位正交，若

$$
w_i^\top w_j=\begin{cases}1,&i=j,\\0,&i\ne j,\end{cases}\qquad i,j=1,\dots,k.
$$

把基按列拼成 $W=\begin{pmatrix}w_1&\cdots&w_k\end{pmatrix}\in\mathbb R^{d\times k}$，则上述条件等价于

$$
W^\top W=I_k\qquad(k\times k\text{ 单位阵}).
$$

注意不是 $WW^\top=I_d$：$WW^\top$ 是 $d\times d$ 的，只有当 $k=d$ 时才等于单位阵。

**坐标由内积给出**：设 $\mathcal W=\operatorname{span}\{w_1,\dots,w_k\}$，$\{w_1,\dots,w_k\}$ 是 $\mathcal W$ 的单位正交基。任意 $x\in\mathcal W$ 可唯一表示为

$$
x=\sum_{i=1}^k\bigl(w_i^\top x\bigr)w_i,
$$

其中 $w_i^\top x=\langle w_i,x\rangle$ 称为 $x$ 在该基向量上的**坐标（coefficient / coordinate）**，也叫投影系数。

**为什么是内积**：两边左乘 $w_j^\top$，利用 $w_j^\top w_i=\delta_{ji}$，立刻得到 $w_j^\top x=w_j^\top x$，系数被「筛选」出来。这就是单位正交基的最大好处：求坐标不需要解线性方程组，只需做 $k$ 次内积。

**最小例子**：标准基 $w_1=(1,0,0)^\top$、$w_2=(0,1,0)^\top$、$w_3=(0,0,1)^\top$，$x=(2,3,1)^\top$ 的坐标就是 $(2,3,1)$。

**非单位正交基的反例**：若取 $w_1=(1,0)^\top$、$w_2=(1,1)^\top$，二者不正交。$x=(2,1)^\top$ 的真实系数是 $x=w_1+w_2$，即 $(1,1)$；但内积 $w_1^\top x=2$、$w_2^\top x=3$，并不等于 $(1,1)$。直接把内积当坐标会出错，所以必须先正交化、再单位化。

**Gram–Schmidt 正交化**（把任意一组基化为单位正交基，且不改变张成的子空间）：

1. 令 $v_1=w_1/\|w_1\|_2$；
2. 对 $i=2,\dots,k$，先减去在已有方向上的投影：$\tilde v_i=w_i-\sum_{j=1}^{i-1}(v_j^\top w_i)v_j$，再单位化 $v_i=\tilde v_i/\|\tilde v_i\|_2$。

【课堂强调】老师指出，这一处理「借鉴高等代数里面的这个概念」：先取极大线性无关组，再用 Gram–Schmidt 化为单位正交组，张成的子空间不变。因此后面假设 $W^\top W=I_k$ 不失一般性。

### 1.5 Frobenius 范数

**人话**：把矩阵所有元素平方再相加，最后开方。它就是「把矩阵拉直成一个长向量」后的欧氏长度，用来衡量两个矩阵「差多少」。

**严格定义**：设 $A=(a_{ij})\in\mathbb R^{n\times m}$，定义**Frobenius 范数（Frobenius norm）**

$$
\|A\|_F=\sqrt{\sum_{i=1}^{n}\sum_{j=1}^{m}a_{ij}^2}.
$$

**三种等价算法**（老师板书由 $\sum_{i,j}a_{ij}^2=\operatorname{tr}(A^\top A)$ 直接推出）：

$$
\|A\|_F=\sqrt{\sum_{i,j}a_{ij}^2}
=\sqrt{\operatorname{tr}(A^\top A)}
=\sqrt{\sum_{i}\lambda_i(A^\top A)}
=\sqrt{\sum_{i}\sigma_i^2(A)}.
$$

其中 $\sigma_i(A)=\sqrt{\lambda_i(A^\top A)}$ 是 $A$ 的奇异值。

**最小例子**：

$$
A=\begin{pmatrix}1&2\\2&4\end{pmatrix}.
$$

逐元素平方和 $=1+4+4+16=25$，故 $\|A\|_F=5$。又

$$
A^\top A=\begin{pmatrix}1&2\\2&4\end{pmatrix}\begin{pmatrix}1&2\\2&4\end{pmatrix}
=\begin{pmatrix}5&10\\10&20\end{pmatrix},
$$

$\operatorname{tr}(A^\top A)=25$，同样得 $5$。其特征值为 $25$ 与 $0$，奇异值为 $5$ 与 $0$，$\sqrt{5^2+0^2}=5$，三种算法一致。

【课堂强调】老师明确说：矩阵的 F 范数「是在我们那个书上的附录里面就有，大家可以去看一下」；并强调「一个矩阵的 F 范数，我们可以有多种计算方式」。给定具体矩阵要你算 $\|A\|_F$ 时，任一式子都可以用；若题目已给出奇异值或 $A^\top A$ 的特征值，用最后一式最快。

**四条性质**（老师两次强调「留作习题，大家下来可以去做一下」）：

1. （Cauchy–Schwarz 型）$\bigl|\operatorname{tr}(A^\top B)\bigr|\le\|A\|_F\|B\|_F$；
2. （次乘性）对 $C\in\mathbb R^{m\times p}$，$\|AC\|_F\le\|A\|_F\|C\|_F$；
3. （三角不等式）$\|A+B\|_F\le\|A\|_F+\|B\|_F$；
4. （齐次性）$\|cA\|_F=|c|\,\|A\|_F$。

完整证明见 2.13 节，这属于应会证的题型。

【补充】F 范数与谱范数（2-范数）的关系是 $\|A\|_2=\sigma_{\max}(A)\le\|A\|_F\le\sqrt{r}\,\|A\|_2$，其中 $r=\operatorname{rank}(A)$。这解释了为什么 F 范数对「整体误差」敏感，而谱范数只看最大拉伸方向。

### 1.6 把低秩近似写成优化问题

机器学习问题通常被转化为优化问题：定义损失，再求最小值。低秩近似分两部分：

- **约束**：$\operatorname{rank}(\hat X)\le k$（把秩降低）；
- **目标**：$\hat X$ 尽可能接近 $X$，即 $\hat X\approx X$，保留信息越多越好。

「接近」用 F 范数度量，于是得到本章的主问题：

$$
\min_{\hat X}\ \|\hat X-X\|_F^2
\qquad\text{s.t.}\quad \operatorname{rank}(\hat X)\le k.
$$

**为什么用平方**：$\|A\|_F^2=\operatorname{tr}(A^\top A)$ 可展开成四项，配合迹的循环性可以把 $W$ 分离出来；若直接用 $\|A\|_F$，求导会多出根号，推导变复杂。平方不改变最优解（$t\mapsto t^2$ 在 $t\ge0$ 上单调递增）。

**为什么用 F 范数**：F 范数把矩阵当成一个整体向量，度量的是「所有元素的平方误差总和」，与最小二乘一脉相承。理论上也可用 2-范数、无穷范数等，思路不变，但解析解与误差公式会变。讲义选择 F 范数，是因为它能让后续推导最简洁。

**可行域的几何**：$\{\hat X:\operatorname{rank}(\hat X)\le k\}$ 不是凸集（两个秩 $k$ 矩阵之和的秩可能超过 $k$），所以这不是一个凸优化问题；但它有闭式解——这正是本章要证明的。

**最小例子**：$X=\operatorname{diag}(4,3)$，$k=1$。所有秩不超过 $1$ 的 $2\times2$ 矩阵中，离 $X$ 最近的是 $\operatorname{diag}(4,0)$，误差为 $3$。后面 4.2 节会用奇异值公式验证。

### 1.7 记号约定

老师反复提醒：三个记号必须分清。

- $x_m\in\mathbb R^d$：始终是**原始** $d$ 维样本；
- $\hat x_m\in\mathbb R^d$：**低秩重构**后的 $d$ 维样本；
- $z_m\in\mathbb R^k$：$k$ 维**坐标**。

三者维数与含义都不同。老师原话：「这里大家一定要首先要区分一下我们这里的一个记号」。

**维数核对例子**：取 $d=3$、$N=5$、$k=2$，则

$$
X\in\mathbb R^{3\times5},\quad
W\in\mathbb R^{3\times2},\quad
Z=W^\top X\in\mathbb R^{2\times5},\quad
x_m\in\mathbb R^{3},\quad
z_m\in\mathbb R^{2},\quad
\hat x_m=Wz_m\in\mathbb R^{3}.
$$

如果算出的 $\hat x_m$ 是 $2$ 维的，那一定是在某一步把 $W$ 和 $W^\top$ 乘反了。

### 1.8 正交投影与最近点

**人话**：把一个向量「垂直投影」到一个子空间上，垂足就是子空间里离它最近的点。这个垂足唯一存在，而且有显式公式。

**几何图像**：把 $k$ 维子空间 $\mathcal W$ 想成一张平面，$x$ 是悬在平面上方的一个向量；从 $x$ 向平面作垂线，垂足就是投影 $\hat x$。误差向量 $e=x-\hat x$ 垂直于平面。

**严格陈述（正交投影定理）**：设 $\mathcal W$ 是 $\mathbb R^d$ 的 $k$ 维子空间，$w_1,\dots,w_k$ 是它的一组单位正交基。则对任意 $x\in\mathbb R^d$，存在唯一的 $\hat x\in\mathcal W$ 使

$$
\|x-\hat x\|_2=\min_{y\in\mathcal W}\|x-y\|_2,
$$

且

$$
\hat x=\sum_{i=1}^k(w_i^\top x)w_i.
$$

证明见 2.4 节。这里先记住结论的两层含义：

1. **存在且唯一**：子空间中总能找到唯一一个最近点；
2. **最佳逼近**：$x$ 减去 $\hat x$ 的二范数，总是不大于 $x$ 减去任何其他 $y\in\mathcal W$ 的二范数。

**最小例子**：$\mathcal W=\operatorname{span}\{(1,0,0),(0,1,0)\}$（即 $xy$ 平面），$x=(1,2,3)$。则 $\hat x=(1,2,0)$，误差 $e=(0,0,3)$，$\|e\|_2=3$。平面上任何其他点 $y=(a,b,0)$ 都满足 $\|x-y\|_2^2=(1-a)^2+(2-b)^2+9\ge9$，确实在 $(1,2)$ 处取最小。

**常见误解**：投影公式 $\sum_i(w_i^\top x)w_i$ 只对**单位正交基**成立。若基不正交，最近点仍存在唯一，但系数要通过解正规方程 $(W^\top W)c=W^\top x$ 得到，不能直接取内积。

### 1.9 问题的核心：寻找字典矩阵 W

只要基定下来，坐标是内积、重构是线性组合，都很容易。故全部困难集中在：

> $w_1,\dots,w_k$ 到底取什么？

即如何构造**字典矩阵（dictionary matrix）**

$$
W=\begin{pmatrix}w_1&w_2&\cdots&w_k\end{pmatrix}\in\mathbb R^{d\times k},
\qquad \operatorname{rank}(W)=k,\quad W^\top W=I_k.
$$

**编码（encoding）**：把每个样本的坐标按列排成向量，

$$
z_m=W^\top x_m\in\mathbb R^k,
\qquad
\underbrace{W^\top}_{k\times d}\underbrace{x_m}_{d\times1}=\underbrace{z_m}_{k\times1}.
$$

**解码（decoding）**：用坐标乘基向量求和，得到重构样本，

$$
\hat x_m=Wz_m=WW^\top x_m\in\mathbb R^d,
\qquad
\underbrace{W}_{d\times k}\underbrace{z_m}_{k\times1}=\underbrace{\hat x_m}_{d\times1}.
$$

**从单个样本推广到整个数据矩阵**：

$$
\underbrace{Z}_{k\times N}=W^\top X,
\qquad
\underbrace{\hat X}_{d\times N}=WZ=WW^\top X.
$$

老师把整个流程画成「两个箭头」，并逐一核对维数：

$$
X\ \xrightarrow[\text{求坐标（编码）}]{Z=W^\top X}\ Z
\ \xrightarrow[\text{重构（解码）}]{\hat X=WZ}\ \hat X.
$$

【课堂强调】老师原话：「我们现在看这个形式还是比较复杂的，我们希望把它转化成这个矩阵运算的形式」。这不是可选项：后续所有推导（$G$ 的展开、谱分解、上界估计）只有在矩阵语言下才能进行。考试若要求推导，第一步往往就是把求和式写成 $Z=W^\top X$、$\hat X=WW^\top X$。

**推导中的一个细节**：把标量 $w_i^\top x_m$ 提到向量 $w_i$ 前面，是因为 $w_i^\top x_m$ 是一个数而不是矩阵，数乘可交换。老师课堂专门点明：「$w_i^\top x_m$ 相当于是一个数，所以你这个数乘上向量，可以放在前面，也可以放在后面」。

**压缩比**：存储 $W$（$dk$ 个数）加 $Z$（$kN$ 个数），共 $k(d+N)$ 个数；原始矩阵要 $dN$ 个数。当 $k\ll d,N$ 时压缩显著。

### 1.10 投影矩阵 P = WW^T

老师明确要求「重点关注」$WW^\top$。记

$$
P:=WW^\top\in\mathbb R^{d\times d},
\qquad
\hat X=PX.
$$

老师原话：「实际上就是要重点关注 W 乘 W 转置」「P 矩阵它的这个性质是非常的好」。这是第二讲中老师唯一用「重点关注」强调的对象。

**两条性质**：

1. **对称性**：$P^\top=P$；
2. **幂等性**：$P^2=P$。

**验证（课堂板书）**：

对称性：

$$
P^\top=(WW^\top)^\top=(W^\top)^\top W^\top=WW^\top=P.
$$

幂等性（用结合律与 $W^\top W=I_k$）：

$$
P^2=(WW^\top)(WW^\top)=W(W^\top W)W^\top=WI_kW^\top=WW^\top=P.
$$

老师原话：「这个很好去验证，按照它这个定义写开就行」。

**几何意义**：$P$ 是把任意向量正交投影到子空间 $\mathcal W=\operatorname{span}(w_1,\dots,w_k)$ 的矩阵。对任意 $x$，$Px\in\mathcal W$，且 $x-Px\perp\mathcal W$。因此 $PX$ 就是把 $X$ 的每一列都投影到 $\mathcal W$ 上。

【补充】$P$ 的秩等于 $k$，迹也等于 $k$：$\operatorname{tr}(P)=\operatorname{tr}(WW^\top)=\operatorname{tr}(W^\top W)=\operatorname{tr}(I_k)=k$。$P$ 的特征值只能是 $0$ 或 $1$（由 $P^2=P$ 得 $\mu^2=\mu$）。

**反例（幂等但不满足对称性）**：

$$
P_0=\begin{pmatrix}1&1\\0&0\end{pmatrix},\qquad P_0^2=P_0,
$$

但 $P_0^\top\ne P_0$。它是沿一个斜方向的「斜投影」，不是正交投影，不能写成 $WW^\top$ 的形式。这说明**对称性是正交投影的关键**，不能只验证幂等性。

**常见误解**：把 $P=WW^\top$ 当成 $k\times k$ 矩阵。它是 $d\times d$ 的；$k\times k$ 的是 $W^\top W=I_k$。

### 1.11 奇异值分解（SVD）

**人话**：任何矩阵都可以分解成「旋转—拉伸—旋转」三步：先用正交矩阵转一下，再沿坐标轴按奇异值缩放，再转一下。

**严格定义**：设 $X\in\mathbb R^{d\times N}$，$r=\operatorname{rank}(X)$。则存在正交矩阵 $U\in\mathbb R^{d\times d}$、$V\in\mathbb R^{N\times N}$，使得

$$
X=U\Sigma V^\top,
\qquad
\Sigma=\begin{pmatrix}
\operatorname{diag}(\sigma_1,\dots,\sigma_r)&0\\
0&0
\end{pmatrix}\in\mathbb R^{d\times N},
$$

其中 $\sigma_1\ge\sigma_2\ge\cdots\ge\sigma_r>0$ 称为**奇异值（singular values）**，$u_i$（$U$ 的列）称为左奇异向量，$v_i$（$V$ 的列）称为右奇异向量。

**基本事实**：

- SVD 对任意阶矩阵都存在，不要求方阵；
- $\sigma_i^2=\lambda_i(XX^\top)=\lambda_i(X^\top X)$；
- $\operatorname{rank}(X)$ 等于非零奇异值的个数；
- $X=\sum_{i=1}^r\sigma_i u_iv_i^\top$（外积展开）；
- 截断形式：$X_k=U_k\Sigma_kV_k^\top=\sum_{i=1}^k\sigma_i u_iv_i^\top$，其中 $U_k,V_k$ 只取前 $k$ 列。

【课堂强调】老师提示：「我们学高等代数，我们知道你这个奇异值分解的话，它不需要要求你这个矩阵一定是方阵」。这是后面引理 3 的教材依据。

**最小例子 1**：$X=\operatorname{diag}(4,3)$。取 $U=V=I_2$，$\Sigma=\operatorname{diag}(4,3)$，奇异值为 $4,3$，秩为 $2$。

**最小例子 2**：

$$
X=\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

$XX^\top=\begin{pmatrix}2&2\\2&2\end{pmatrix}$，特征值 $4,0$，故 $\sigma_1=2,\sigma_2=0$，秩为 $1$。$u_1=v_1=(1,1)^\top/\sqrt2$，且

$$
X=2\cdot\frac{1}{\sqrt2}\begin{pmatrix}1\\1\end{pmatrix}\cdot\frac{1}{\sqrt2}\begin{pmatrix}1&1\end{pmatrix}
=\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

**几何意义**：$V^\top$ 先把输入旋转到「主方向」坐标系，$\Sigma$ 沿各主方向拉伸 $\sigma_i$ 倍（不足的维补零），$U$ 再旋转到输出空间。奇异值就是各主方向上的拉伸倍数。

**与 $XX^\top$ 谱分解的关系**：

$$
XX^\top=U\Sigma V^\top V\Sigma^\top U^\top=U(\Sigma\Sigma^\top)U^\top
=U\operatorname{diag}(\sigma_1^2,\dots,\sigma_r^2,0,\dots,0)U^\top.
$$

所以 $U$ 就是 $XX^\top$ 的特征向量矩阵，$\sigma_i^2$ 就是特征值。同理 $X^\top X=V(\Sigma^\top\Sigma)V^\top$，$V$ 是 $X^\top X$ 的特征向量矩阵。

**常见误解**：把 $X^\top X$ 的特征向量当成 $W^\star$。$X^\top X$ 的特征向量是右奇异向量 $v_i$（长度 $N$），而 $W^\star$ 取自 $XX^\top$ 的左奇异向量 $u_i$（长度 $d$）。二者维度都不同，不能混用。

### 1.12 主成分分析（PCA）

**人话**：PCA 就是「先搬家到数据中心，再找方差最大的几个方向」。数据在哪个方向上撒得最开，那个方向就最能区分样本，就选它当第一主成分；在与之垂直的方向里再找方差最大的，作为第二主成分，依此类推。

**严格定义**：设 $x_1,\dots,x_N\in\mathbb R^d$，均值 $\mu=\frac1N\sum_m x_m$，**中心化数据** $x_m^c=x_m-\mu$，中心化矩阵

$$
X_c=\begin{pmatrix}x_1^c&\cdots&x_N^c\end{pmatrix}\in\mathbb R^{d\times N}.
$$

样本协方差矩阵（取 $1/N$ 版本）

$$
S=\frac1N X_cX_c^\top\in\mathbb R^{d\times d}.
$$

PCA 要找单位正交的 $w_1,\dots,w_k$，使投影后的总方差最大：

$$
\max_{W^\top W=I_k}\ \operatorname{tr}(W^\top SW)
=\max_{W^\top W=I_k}\ \frac1N\|W^\top X_c\|_F^2.
$$

**解**：$W^\star=U_k$，即 $S$（也即 $X_cX_c^\top$）的前 $k$ 大特征值对应的单位特征向量；第 $i$ 个主成分方向是 $u_i$，对应的方差是 $\lambda_i(S)=\sigma_i^2(X_c)/N$。

**主成分得分（scores）**：

$$
Z=U_k^\top X_c\in\mathbb R^{k\times N},
$$

第 $m$ 列 $z_m=U_k^\top x_m^c$ 就是第 $m$ 个样本的 $k$ 维主成分坐标。

**解释方差比（explained variance ratio）**：

$$
\eta_i=\frac{\lambda_i(S)}{\sum_{j=1}^r\lambda_j(S)}
=\frac{\sigma_i^2(X_c)}{\sum_{j=1}^r\sigma_j^2(X_c)}.
$$

前 $k$ 个主成分累计解释的方差比例为 $\eta_1+\cdots+\eta_k$。

**与低秩近似的关系**：对中心化矩阵 $X_c$ 做截断 SVD，等价于 PCA。重构公式为

$$
\hat X_c=U_kU_k^\top X_c,\qquad
\hat X=\hat X_c+\mu\mathbf 1^\top.
$$

**最小例子**：四个点 $(2,0),(-2,0),(0,1),(0,-1)$，均值已是 $0$。则

$$
X_cX_c^\top=\begin{pmatrix}8&0\\0&2\end{pmatrix},
\qquad
S=\frac14X_cX_c^\top=\begin{pmatrix}2&0\\0&0.5\end{pmatrix}.
$$

特征值 $2$ 与 $0.5$，第一主成分方向 $e_1=(1,0)$，解释方差比 $2/(2+0.5)=80\%$；第二主成分 $e_2$，解释 $20\%$。取 $k=1$ 时，四个点被压到 $x$ 轴上：$(2,0),(-2,0),(0,0),(0,0)$，误差平方和 $1^2+(-1)^2=2$，恰好等于 $\sigma_2^2=4\times0.5=2$。

【课堂强调】讲义把高斯图像的低秩分解称为「PCA 的招牌应用」：图像矩阵的奇异值衰减很快，所以少数几个主成分就能还原出主要轮廓。

**常见误解**：对未中心化的 $X$ 直接做 SVD 就以为在做 PCA。未中心化时，第一奇异方向会被均值方向「污染」；只有中心化后，奇异值才对应方差。二者在有明显均值偏移时会给出完全不同的方向。

【复习推断】PCA 是本章标题点名的内容，讲义把它作为低秩近似的统计版本；中心化、协方差、得分与解释方差比应按计算题掌握。

### 1.13 目标秩 k 的选择

$k$ 不是越大越好：$k$ 越大误差越小，但存储和计算成本越高，也越容易把噪声当成结构。选 $k$ 的常用准则如下。

**准则 1：累计能量比（cumulative energy）**。定义前 $k$ 个奇异值占总能量的比例

$$
\eta_k=\frac{\sum_{i=1}^k\sigma_i^2}{\sum_{i=1}^r\sigma_i^2}.
$$

给定阈值 $1-\varepsilon$（常用 $90\%$、$95\%$、$99\%$），取满足 $\eta_k\ge1-\varepsilon$ 的最小 $k$。

**准则 2：重构误差容忍度**。由误差公式，

$$
\frac{\|X-\hat X^\star\|_F^2}{\|X\|_F^2}
=\frac{\sum_{i=k+1}^r\sigma_i^2}{\sum_{i=1}^r\sigma_i^2}=1-\eta_k.
$$

若要求相对误差不超过 $\delta$，则需 $1-\eta_k\le\delta^2$（注意这里是平方误差比）。

**准则 3：肘部法（elbow / scree plot）**。把 $\sigma_i$ 从大到小画成曲线，找「下降由陡变缓」的拐点。拐点之前的奇异值被认为是信号，之后被认为是噪声。

**准则 4：奇异值间隙（spectral gap）**。若 $\sigma_k$ 与 $\sigma_{k+1}$ 之间有明显断层，说明数据本质上有 $k$ 个重要方向，取这个 $k$ 最自然。

**准则 5：下游任务验证**。把 $k$ 当作超参数，用交叉验证或验证集上的分类/回归/检索指标来选。重构误差小不等于下游效果好。

**边界情形**：

- $k=0$：$\hat X=0$，误差 $\|X\|_F^2$；
- $k=r$：$\hat X^\star=X$，误差为 $0$（完全重构，但可能没有压缩意义，尤其 $r$ 接近 $\min(d,N)$ 时）；
- $k>r$：没有意义，因为秩不可能超过 $r$，此时最优解仍是 $X$。

**最小例子**：奇异值 $(5,3,1,1)$，平方为 $(25,9,1,1)$，总和 $36$。累计能量比依次为 $69.4\%$、$94.4\%$、$97.2\%$、$100\%$。若要求 $90\%$，取 $k=2$；要求 $95\%$，取 $k=3$；要求 $99\%$，取 $k=4$。

【复习推断】目标秩选择在讲义中只给出能量视角的雏形；上述五条准则是把误差公式用于实际选 $k$ 的整理，考试更可能考「给定奇异值算能量比、选 $k$」这一种。

### 1.14 低秩近似的三种等价说法

同一个问题有三种语言，考试时经常换着说，必须能互译。

1. **秩约束最小二乘**：$\min_{\hat X}\|\hat X-X\|_F^2$，约束 $\operatorname{rank}(\hat X)\le k$。
2. **子空间投影**：找 $k$ 维子空间 $\mathcal W$，把 $X$ 的每一列正交投影到 $\mathcal W$，得 $\hat X=P_{\mathcal W}X$。
3. **截断 SVD**：保留 $X$ 的前 $k$ 个奇异三元组 $(\sigma_i,u_i,v_i)$，丢弃其余。

三者的桥梁是：$\mathcal W=\operatorname{span}(u_1,\dots,u_k)$，$P_{\mathcal W}=U_kU_k^\top$，于是

$$
\hat X=P_{\mathcal W}X=U_kU_k^\top X=U_k\Sigma_kV_k^\top.
$$

看到「投影到低维子空间」「保留主要成分」「丢掉小奇异值」「秩 $k$ 最优逼近」中的任何一种，都应立刻联想到另外两种。

### 1.15 数据矩阵的行列约定

本章统一约定：**每一列是一个样本**，$X\in\mathbb R^{d\times N}$，$d$ 是特征维数，$N$ 是样本数。很多教材和代码库恰好相反（每一行一个样本），换算时只需转置，但公式里的矩阵会整体对调，不能混着用。

**判别方法**：协方差矩阵必须是 $d\times d$（特征维数平方），不是 $N\times N$。若你算出的「协方差」是样本数平方，说明数据矩阵放反了。

**行样本约定下的对应关系**：若 $\tilde X\in\mathbb R^{N\times d}$ 每行一个样本，则令 $X=\tilde X^\top$ 即可回到本章约定；此时

$$
\tilde X^\top\tilde X=XX^\top\in\mathbb R^{d\times d}
$$

才是协方差（未归一化），而 $\tilde X\tilde X^\top=X^\top X\in\mathbb R^{N\times N}$ 是样本间的 Gram 矩阵。$W^\star$ 仍取 $\tilde X^\top\tilde X$ 的前 $k$ 大特征向量。

**中心化的方向**：中心化是「每个特征减去该特征的均值」，即对 $X$ 的每一**行**减均值：

$$
X_c=X-\mu\mathbf 1_N^\top,\qquad \mu=\frac1N X\mathbf 1_N\in\mathbb R^d.
$$

不是对每个样本内部减均值，也不是减去全体元素的平均值。搞错方向会得到完全不同的主成分。

## 2. 定理、公式与适用条件

本节的推导路线与课堂完全一致：先列三条预备引理，再展开目标函数，把问题等价转化为「最大化 $G$」，然后对 $C=XX^\top$ 做谱分解、换元 $Y=U^\top W$，把 $G$ 写成 $\sum_i\lambda_i\zeta_i$，用放缩证明上界并识别等号条件，最后得到 $W^\star=U_k$、主定理与误差公式。

### 2.1 预备引理 1：Frobenius 范数与迹

**引理 1**：对任意实矩阵 $A\in\mathbb R^{n\times m}$，

$$
\|A\|_F^2=\sum_{i=1}^{n}\sum_{j=1}^{m}a_{ij}^2=\operatorname{tr}(A^\top A).
$$

**证明**：$A^\top A$ 的第 $(i,i)$ 个对角元为

$$
(A^\top A)_{ii}=\sum_{p=1}^{n}(A^\top)_{ip}A_{pi}=\sum_{p=1}^{n}a_{pi}a_{pi}=\sum_{p=1}^{n}a_{pi}^2.
$$

对 $i$ 求和：

$$
\operatorname{tr}(A^\top A)=\sum_{i=1}^{m}\sum_{p=1}^{n}a_{pi}^2=\sum_{i,j}a_{ij}^2=\|A\|_F^2.
$$

$\blacksquare$

**用途**：把「矩阵的平方误差」翻译成「迹」，从而能用迹的循环性把 $W$ 移到一起。

### 2.2 预备引理 2：迹的三条运算性质

**引理 2**：在乘法维数相容时，

$$
\operatorname{tr}(A+B)=\operatorname{tr}A+\operatorname{tr}B,\qquad
\operatorname{tr}(AB)=\operatorname{tr}(BA),\qquad
\operatorname{tr}(A)=\operatorname{tr}(A^\top).
$$

**说明**：第一条是线性性；第二条是循环性（$A$ 为 $n\times m$、$B$ 为 $m\times n$ 时，$AB$ 与 $BA$ 都是方阵，且对角元之和相同）；第三条是转置不变性。

**用途**：本章最关键的一步是

$$
\operatorname{tr}(X^\top WW^\top X)=\operatorname{tr}(W^\top XX^\top W),
$$

把 $d\times d$ 的 $XX^\top$ 夹在 $W^\top$ 与 $W$ 中间，便于谱分解。

### 2.3 预备引理 3：SVD 与 XX^T 的谱分解

**引理 3**：设 $X\in\mathbb R^{d\times N}$，$r=\operatorname{rank}(X)$，SVD 为

$$
X=U\Sigma V^\top,
$$

其中 $U\in\mathbb R^{d\times d}$、$V\in\mathbb R^{N\times N}$ 为正交阵，$\Sigma$ 的对角元为 $\sigma_1\ge\cdots\ge\sigma_r>0$，其余为 $0$。则

$$
XX^\top=U\Sigma V^\top V\Sigma^\top U^\top=U(\Sigma\Sigma^\top)U^\top
=U\operatorname{diag}(\sigma_1^2,\dots,\sigma_r^2,0,\dots,0)U^\top,
$$

即 $XX^\top$ 的特征向量矩阵就是 $U$，特征值为 $\sigma_i^2$（非零的恰有 $r$ 个）。

**证明**：由 $V^\top V=I_N$ 得 $XX^\top=U(\Sigma\Sigma^\top)U^\top$。而

$$
\Sigma\Sigma^\top=\operatorname{diag}(\sigma_1^2,\dots,\sigma_r^2,0,\dots,0)\in\mathbb R^{d\times d}
$$

是对角阵，$U$ 正交，故上式正是 $XX^\top$ 的正交对角化（谱分解）。$\blacksquare$

**条件与边界**：$X$ 可以是任意实矩阵，不要求方阵；$\sigma_i>0$ 的个数等于秩；$XX^\top$ 半正定，特征值非负。数值计算中若出现很小的负特征值，应截断为 $0$。

### 2.4 正交投影定理

**定理（正交投影定理）**：设 $\mathcal W$ 是 $\mathbb R^d$ 的 $k$ 维子空间，$w_1,\dots,w_k$ 是它的一组单位正交基。则对任意 $x\in\mathbb R^d$，存在唯一的 $\hat x\in\mathcal W$ 使

$$
\|x-\hat x\|_2=\min_{y\in\mathcal W}\|x-y\|_2,
$$

且

$$
\hat x=\sum_{i=1}^k(w_i^\top x)w_i.
$$

**证明（分步板书）**：

**第一步：构造候选点。** 令

$$
\hat x=\sum_{i=1}^k(w_i^\top x)w_i.
$$

因为它是基向量的线性组合，故 $\hat x\in\mathcal W$。

**第二步：验证误差垂直于子空间。** 令 $e=x-\hat x$。对每个 $j=1,\dots,k$，

$$
w_j^\top e=w_j^\top x-\sum_{i=1}^k(w_i^\top x)(w_j^\top w_i)
=w_j^\top x-w_j^\top x=0,
$$

最后一步用了 $w_j^\top w_i=\delta_{ji}$。因此 $e$ 与每个基向量正交，从而 $e\perp\mathcal W$。

**第三步：勾股分解。** 对任意 $y\in\mathcal W$，有 $\hat x-y\in\mathcal W$，故 $e\perp(\hat x-y)$。于是

$$
\|x-y\|_2^2=\|e+(\hat x-y)\|_2^2
=\|e\|_2^2+\|\hat x-y\|_2^2
\ge\|e\|_2^2=\|x-\hat x\|_2^2.
$$

**第四步：唯一性。** 上式取等当且仅当 $\|\hat x-y\|_2=0$，即 $y=\hat x$。所以最近点唯一。$\blacksquare$

**适用边界**：

- 必须是**单位正交基**；非正交基要先 Gram–Schmidt 正交化（不改变子空间）；
- 结论对任意有限维欧氏空间成立，不限于 $\mathbb R^d$；
- 这里用的是二范数；若换其他范数，最近点可能不唯一，公式也不同。

【补充】这个定理在高等代数中已有完整陈述，课堂按已知结论引用；但它的「存在唯一 + 显式公式」正是低秩近似逐样本最优性的依据。

### 2.5 目标函数的完全展开

**为什么可以只考虑 $\hat X=WW^\top X$**：对任意满足 $\operatorname{rank}(\hat X)\le k$ 的矩阵，设其列空间为 $\mathcal W$（维数不超过 $k$）。由正交投影定理，把 $X$ 的每一列替换为它在 $\mathcal W$ 上的正交投影，误差不会变大；而该投影矩阵正是 $P_{\mathcal W}=WW^\top$（取 $\mathcal W$ 的一组单位正交基拼成 $W$）。因此最优解一定可以在「先投影、再重构」的形式 $WW^\top X$ 中取到，只需在 $W$ 上优化即可。

回顾优化目标（取 $\hat X=WW^\top X$，$W^\top W=I_k$）：

$$
\min_{W}\ \|X-\hat X\|_F^2.
$$

由引理 1，

$$
\|X-\hat X\|_F^2=\operatorname{tr}\bigl((X-\hat X)^\top(X-\hat X)\bigr).
$$

代入 $\hat X=WW^\top X$，并注意 $(WW^\top)^\top=WW^\top$：

$$
(X-\hat X)^\top(X-\hat X)
=(X^\top-X^\top WW^\top)(X-WW^\top X).
$$

**逐项展开（四项）**：

$$
(X^\top-X^\top WW^\top)(X-WW^\top X)
=\underbrace{X^\top X}_{(1)}
-\underbrace{X^\top WW^\top X}_{(2)}
-\underbrace{X^\top WW^\top X}_{(3)}
+\underbrace{X^\top WW^\top WW^\top X}_{(4)}.
$$

第 (4) 项用 $W^\top W=I_k$：

$$
X^\top W(W^\top W)W^\top X=X^\top WW^\top X.
$$

四项合并，第 (2)(3)(4) 项为 $-1-1+1=-1$：

$$
(X-\hat X)^\top(X-\hat X)=X^\top X-X^\top WW^\top X.
$$

两边取迹并用线性性：

$$
\|X-\hat X\|_F^2=\operatorname{tr}(X^\top X)-\operatorname{tr}(X^\top WW^\top X).
$$

再对第二项用循环性 $\operatorname{tr}(X^\top WW^\top X)=\operatorname{tr}(W^\top XX^\top W)$：

$$
\|X-\hat X\|_F^2
=\underbrace{\operatorname{tr}(X^\top X)}_{\text{与 }W\text{ 无关}}
-\underbrace{\operatorname{tr}(W^\top XX^\top W)}_{=:\,G}.
$$

**等价转化（本讲第一步关键）**：第一项只与 $X$ 有关、与 $W$ 无关，不影响寻优，故

$$
\min_{W}\|X-\hat X\|_F^2
\iff
\max_{W}G,\qquad G:=\operatorname{tr}(W^\top XX^\top W).
$$

使重构误差最小，等价于使 $G$ 最大。

【课堂强调】老师原话：「前面这一部分是 $X^\top X$ 的迹，它和你的 $W$ 矩阵没有任何关系……所以这一部分对于我们求解优化问题是可以不用管的」。这一步是全部证明的起点，务必能独立复述。

**验算小例子**：$X=\operatorname{diag}(4,3)$，$W=e_1=(1,0)^\top$。则

$$
\operatorname{tr}(X^\top X)=16+9=25,\qquad
G=W^\top XX^\top W=16,\qquad
25-16=9=\|X-\hat X\|_F^2,
$$

与 $\hat X=\operatorname{diag}(4,0)$、误差 $3^2=9$ 一致。

### 2.6 谱分解与换元 Y = U^T W

记

$$
C:=XX^\top\in\mathbb R^{d\times d}.
$$

由引理 3，$C$ 对称半正定，$\operatorname{rank}(C)=\operatorname{rank}(X)=r$。谱分解为

$$
C=U\Lambda U^\top,\qquad
\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_d),\quad
\lambda_1\ge\cdots\ge\lambda_d\ge0,
$$

且 $\lambda_1\ge\cdots\ge\lambda_r>0$、$\lambda_{r+1}=\cdots=\lambda_d=0$（因为非零特征值恰有 $r$ 个）。

代入 $G$：

$$
G=\operatorname{tr}(W^\top CW)
=\operatorname{tr}(W^\top U\Lambda U^\top W)
=\operatorname{tr}\bigl((U^\top W)^\top\Lambda(U^\top W)\bigr).
$$

引入新变量

$$
Y:=U^\top W\in\mathbb R^{d\times k},
$$

则

$$
G=\operatorname{tr}(Y^\top\Lambda Y).
$$

**为什么可以换元**：$U$ 是正交阵，$W\mapsto Y=U^\top W$ 是一个正交变换，不改变「列单位正交」这一约束；反过来 $W=UY$。于是「在 $W$ 上优化」等价于「在 $Y$ 上优化」。

### 2.7 把 G 展开为 Σ λ_i ζ_i

设 $Y$ 的列为 $y_1,\dots,y_k$，利用 $\Lambda$ 对角：

$$
G=\operatorname{tr}(Y^\top\Lambda Y)
=\sum_{j=1}^k y_j^\top\Lambda y_j
=\sum_{j=1}^k\sum_{i=1}^d\lambda_iY_{ij}^2.
$$

交换求和次序：

$$
G=\sum_{i=1}^d\lambda_i\sum_{j=1}^kY_{ij}^2.
$$

因 $\lambda_{r+1}=\cdots=\lambda_d=0$，内层只保留 $i=1,\dots,r$：

$$
G=\sum_{i=1}^r\lambda_i\underbrace{\sum_{j=1}^kY_{ij}^2}_{=:\,\zeta_i}.
$$

**定义**：

$$
\zeta_i:=\sum_{j=1}^kY_{ij}^2=\|r_i\|_2^2\ge0,
$$

其中 $r_i\in\mathbb R^k$ 是 $Y$ 的第 $i$ 行（视作列向量）。于是

$$
G=\sum_{i=1}^r\lambda_i\zeta_i.
$$

**注意**：这个 $\zeta_i$ 就是讲义中的标量 $z_i$，与样本坐标 $z_m$ 不是同一对象。

### 2.8 ζ_i 的三条关键性质

**性质一：$Y^\top Y=I_k$（$Y$ 的列单位正交）。**

$$
Y^\top Y=(U^\top W)^\top(U^\top W)=W^\top UU^\top W=W^\top W=I_k,
$$

其中用了 $UU^\top=I_d$。

**性质二：$\sum_{i=1}^d\zeta_i=k$。**

由 $\operatorname{tr}(Y^\top Y)=k$，而

$$
\operatorname{tr}(Y^\top Y)=\sum_{i=1}^d\sum_{j=1}^kY_{ij}^2=\sum_{i=1}^d\zeta_i,
$$

故总和为 $k$。

**性质三：$0\le\zeta_i\le1$（老师点名的课后习题 1.1）。**

非负性由平方和显然。上界见 2.14 节的完整证明。老师原话：「此外我们还可以验证一点，就是你这个 $z_i$ 它是大于等于 $0$、小于等于 $1$ 的，那这个的话我们也是留作习题，就是我们那个课后习题 1.1 去验证一下」。

**直观理解**：把 $\zeta_1,\dots,\zeta_d$ 看成一个「分配方案」：每个 $\zeta_i$ 非负、不超过 $1$，总和恰为 $k$。也就是说，$k$ 个单位的「预算」被分配到 $d$ 个方向上，每个方向最多拿 $1$。最优策略当然是优先把钱花在「收益」$\lambda_i$ 最大的前 $k$ 个方向上——这就是「取前 $k$ 个主成分」的直观来源。

### 2.9 核心命题：上界及等号条件

问题化为：在

$$
0\le\zeta_i\le1,\qquad \sum_{i=1}^d\zeta_i=k,\qquad
\lambda_1\ge\lambda_2\ge\cdots\ge\lambda_r>0
$$

下，最大化

$$
G=\sum_{i=1}^r\lambda_i\zeta_i.
$$

**核心命题（上界及其可达性）**：

$$
G=\sum_{i=1}^r\lambda_i\zeta_i\le\sum_{i=1}^k\lambda_i,
$$

且当 $k<r$ 与 $\lambda_1>\cdots>\lambda_k>\lambda_{k+1}$ 同时成立时，等号成立当且仅当

$$
\zeta_1=\cdots=\zeta_k=1,\qquad \zeta_{k+1}=\cdots=\zeta_r=0.
$$

**课堂完整证明（老师说「下面我们来具体证明一下」）**：

记 $M:=\sum_{i=1}^r\zeta_i$。由 $\zeta_i\ge0$ 与总和为 $k$，得 $0\le M\le k$。

**第一步：拆项。**

$$
G=\underbrace{\sum_{i=1}^k\lambda_i\zeta_i}_{=:A}
+\underbrace{\sum_{i=k+1}^r\lambda_i\zeta_i}_{=:B}.
$$

**第二步：放缩后段 $B$。** 对 $i\ge k+1$ 有 $\lambda_i\le\lambda_k$，且 $\zeta_i\ge0$，故

$$
B\le\lambda_k\sum_{i=k+1}^r\zeta_i
=\lambda_k\Bigl(M-\sum_{i=1}^k\zeta_i\Bigr).\tag{*}
$$

**第三步：放缩前段 $A$。** 对 $i\le k$ 有 $\lambda_i\ge\lambda_k$，且 $1-\zeta_i\ge0$，故

$$
\lambda_k(1-\zeta_i)\le\lambda_i(1-\zeta_i).
$$

对 $i=1,\dots,k$ 求和：

$$
\lambda_k\sum_{i=1}^k(1-\zeta_i)
\le\sum_{i=1}^k\lambda_i(1-\zeta_i)
=\sum_{i=1}^k\lambda_i-\sum_{i=1}^k\lambda_i\zeta_i.
$$

移项得

$$
A\le\sum_{i=1}^k\lambda_i-\lambda_k\Bigl(k-\sum_{i=1}^k\zeta_i\Bigr).\tag{**}
$$

**第四步：合并。** 把 $(*)$ 与 $(**)$ 相加，含 $\sum_{i\le k}\zeta_i$ 的项恰好抵消：

$$
G=A+B
\le\sum_{i=1}^k\lambda_i-\lambda_k(k-M)
\le\sum_{i=1}^k\lambda_i,
$$

最后一步用了 $M\le k$。

**第五步：等号条件。** 两处不等号同时取等，需要：

- $M=k$，即 $\sum_{i=1}^r\zeta_i=k$。结合总和为 $k$ 与 $\zeta_i\ge0$，得 $\zeta_i=0$（$i>r$）；
- 对 $i\ge k+1$，$(*)$ 取等要求 $\zeta_i=0$（当 $\lambda_i<\lambda_k$ 时严格）；
- 对 $i\le k$，$(**)$ 取等要求 $\zeta_i=1$（当 $\lambda_i>\lambda_k$ 时严格）。

故 $\zeta_1=\cdots=\zeta_k=1$、$\zeta_{k+1}=\cdots=\zeta_r=0$；此时 $G=\sum_{i\le k}\lambda_i$ 确实取到上界。$\blacksquare$

**为什么 $\lambda_k$ 是关键**：整个证明只用两条单调性——$i\ge k+1$ 时 $\lambda_i\le\lambda_k$，$i\le k$ 时 $\lambda_i\ge\lambda_k$。第 $k$ 个特征值 $\lambda_k$ 是所有「取舍」的分水岭，这正是「取前 $k$ 个主成分」的代数根源。

【补充·严谨性说明】讲义在性质二中直接写 $\sum_{i=1}^r\zeta_i=k$，这一步默认了 $\zeta_{r+1}=\cdots=\zeta_d=0$。但对任意可行 $W$，$Y$ 的第 $r+1$ 至 $d$ 行不一定为零（$W$ 可以含有零特征值方向的成分），所以严格来说只有 $\sum_{i=1}^d\zeta_i=k$ 与 $\sum_{i=1}^r\zeta_i=M\le k$。上面的证明用 $M\le k$ 代替等式，结论与等号条件完全不变；取等时才自动推出尾部 $\zeta_i=0$。这是讲义推导中一处可以补严的细节，不影响最终结果。

### 2.10 最优字典矩阵的完整识别

由 $\zeta_1=\cdots=\zeta_k=1$、$\zeta_{k+1}=\cdots=\zeta_r=0$，且 $\zeta_i=0$（$i>r$），得

$$
\zeta_i=\|r_i\|_2^2=\begin{cases}1,&i\le k,\\0,&i>k.\end{cases}
$$

于是 $Y$ 的第 $k+1$ 至 $d$ 行全为零，前 $k$ 行组成矩阵 $R\in\mathbb R^{k\times k}$。由 $Y^\top Y=I_k$ 得 $R^\top R=I_k$，即 $R$ 是正交阵。因此

$$
Y=\begin{pmatrix}R\\0_{(d-k)\times k}\end{pmatrix}.
$$

取 $R=I_k$（这是最自然的选择），得

$$
Y=\begin{pmatrix}I_k\\0\end{pmatrix}
=\begin{pmatrix}e_1&e_2&\cdots&e_k\end{pmatrix}.
$$

**最优 $W$**：由 $Y=U^\top W$、$U$ 正交得 $W=UY$，代入上式：

$$
W^\star=U\begin{pmatrix}I_k\\0\end{pmatrix}
=\begin{pmatrix}u_1&u_2&\cdots&u_k\end{pmatrix}
=U_k,
$$

其中 $u_i$ 是 $C=XX^\top$ 第 $i$ 大特征值 $\lambda_i$ 对应的单位特征向量。

【课堂强调】老师称这是「非常核心的一个结论」，并给出可操作步骤：**$W^\star$ 的列 $=$ $XX^\top$ 前 $k$ 大特征值对应的特征向量，再归一化并正交化**。老师评价这一步「这个非常简单」：先用 Gram–Schmidt 正交化，再单位化，即得一组标准正交基；「前 $k$ 个的意思就是按照特征值由大到小去选」。这是最适合出计算题的一步：给一个具体矩阵，求 $W^\star$。

【补充·最优解不唯一】上面的推导只说明 $Y=\begin{pmatrix}R\\0\end{pmatrix}$，其中 $R$ 可以是任意 $k\times k$ 正交阵。因此更一般的解是

$$
W^\star=U_kR,\qquad R^\top R=I_k.
$$

不同的 $R$ 对应同一子空间的不同正交基（包括特征向量的正负号翻转、以及重特征值情形下的旋转）。但投影矩阵

$$
P=W^\star(W^\star)^\top=U_kRR^\top U_k^\top=U_kU_k^\top
$$

与重构矩阵 $\hat X=PX$ 都不依赖 $R$，所以**$W$ 不唯一，$P$ 与 $\hat X$ 唯一**。考试若要求「求 $W^\star$」，写 $U_k$ 即可；若问唯一性，要说明可差一个正交右乘。

### 2.11 主定理：截断奇异值分解（Eckart–Young–Mirsky）

设 $X=U\Sigma V^\top$，由引理 3，$U$ 即 $XX^\top$ 的特征向量矩阵，故 $W^\star=U_k$。代入 $\hat X=WW^\top X$：

$$
\hat X^\star=U_kU_k^\top X=U_kU_k^\top U\Sigma V^\top.
$$

把 $U$ 分块为 $U=\begin{pmatrix}U_k&U_\perp\end{pmatrix}$，由正交性 $U_k^\top U_k=I_k$、$U_k^\top U_\perp=0$，故

$$
U_k^\top U=\begin{pmatrix}I_k&0\end{pmatrix},
\qquad
U_kU_k^\top U=\begin{pmatrix}U_k&0\end{pmatrix}.
$$

从而

$$
\hat X^\star=\begin{pmatrix}U_k&0\end{pmatrix}\Sigma V^\top
=U_k\Sigma_kV_k^\top.
$$

**主定理（低秩近似 $=$ 截断奇异值分解）**：设 $X\in\mathbb R^{d\times N}$，$r=\operatorname{rank}(X)$，SVD 为 $X=U\Sigma V^\top$。对任意 $0\le k\le r$，优化问题

$$
\min_{\hat X}\ \|\hat X-X\|_F^2
\qquad\text{s.t.}\quad \operatorname{rank}(\hat X)\le k
$$

的最优解为

$$
\boxed{\ \hat X^\star=U_k\Sigma_kV_k^\top=\sum_{i=1}^k\sigma_i u_iv_i^\top\ }
$$

即：最优低秩近似，就是把 SVD 中前 $k$ 个奇异值之外的全部置零。

**等价写法**：$U_k\Sigma_kV_k^\top$ 与 $\sum_{i=1}^k\sigma_i u_iv_i^\top$ 都要会写；前者便于矩阵运算，后者便于看出「逐项丢弃」。

**唯一性**：当 $\sigma_k>\sigma_{k+1}$ 时，最优 $\hat X^\star$ 唯一；若 $\sigma_k=\sigma_{k+1}$，最优解可能不唯一（可以在简并子空间内旋转），但最小误差值不变。

**退化情形**：

- $k=r$：$U_r\Sigma_rV_r^\top=U\Sigma V^\top=X$，完全重构、误差为零；
- $k=0$：$\hat X^\star=0$，误差 $\|X\|_F^2$。

【课堂强调】老师原话：「这也是我们本节课整个核心内容」「这个定理其实就是告诉我们，你这个低秩近似的这些向量它到底长什么样、你这个 $W$ 矩阵到底长什么样」。给出主定理时，老师先写和式 $\sum_{i=1}^k\sigma_i u_iv_i^\top$ 并说「这东西看着好像不是很好看，那没关系，一点一点给大家介绍」，随后解释 $\sigma_i$ 为奇异值（$\sigma_i=\sqrt{\lambda_i(X^\top X)}$，按降序排列）、$u_i,v_i$ 为左右奇异向量。

【补充】Eckart–Young–Mirsky 定理的更完整版本对任意酉不变范数成立；对谱范数（2-范数）有

$$
\min_{\operatorname{rank}(B)\le k}\|X-B\|_2=\sigma_{k+1},
$$

最优解同样是截断 SVD。本章只证明并使用的是 Frobenius 范数版本。

### 2.12 误差公式

将 $X$ 与 $\hat X^\star$ 都用 SVD 展开：

$$
X-\hat X^\star
=\sum_{i=1}^r\sigma_i u_iv_i^\top-\sum_{i=1}^k\sigma_i u_iv_i^\top
=\sum_{i=k+1}^r\sigma_i u_iv_i^\top.
$$

由引理 1，并利用 $(u_iv_i^\top)^\top=v_iu_i^\top$、$u_i^\top u_j=\delta_{ij}$、$v_j^\top v_i=\delta_{ij}$：

$$
\begin{aligned}
\|X-\hat X^\star\|_F^2
&=\sum_{i=k+1}^r\sum_{j=k+1}^r\sigma_i\sigma_j
\operatorname{tr}\bigl(v_iu_i^\top u_jv_j^\top\bigr)\\
&=\sum_{i=k+1}^r\sum_{j=k+1}^r\sigma_i\sigma_j
\underbrace{(u_i^\top u_j)}_{=\delta_{ij}}
\underbrace{(v_j^\top v_i)}_{=\delta_{ij}}
=\sum_{i=k+1}^r\sigma_i^2.
\end{aligned}
$$

**误差公式**：

$$
\boxed{\ \|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2\ }
$$

即重构误差恰等于被丢弃的（较小）奇异值的平方和。

**相对误差**：

$$
\frac{\|X-\hat X^\star\|_F^2}{\|X\|_F^2}
=\frac{\sum_{i=k+1}^r\sigma_i^2}{\sum_{i=1}^r\sigma_i^2}.
$$

**误差公式的意义**：老师原话：「我们这个 F 范数的误差，实际上就可以用剩余的这些奇异值的平方和去计算」「这样的话就可以得到非常想要的这样一个结果」。

**推论**：只要奇异值衰减够快（前 $k$ 个远大于其余），丢弃尾部带来的误差就很小——这正是「用少量信息近似表达原始数据」的依据。反之，若奇异值下降很慢（接近均匀），则低秩压缩必然损失大量信息。

**验算**：$X=\operatorname{diag}(4,3)$，$k=1$，$\hat X^\star=\operatorname{diag}(4,0)$，误差平方 $=(0)^2+(3)^2=9$，而 $\sigma_2^2=9$，一致。

### 2.13 Frobenius 范数的四条性质（留作习题，附证明）

**命题 1（Cauchy–Schwarz 型）**：$\bigl|\operatorname{tr}(A^\top B)\bigr|\le\|A\|_F\|B\|_F$。

**证明**：注意到

$$
\operatorname{tr}(A^\top B)=\sum_{i,p}(A^\top)_{ip}B_{pi}=\sum_{p,q}A_{pq}B_{pq}=\langle A,B\rangle_F,
$$

即把矩阵按元素拉直后的欧氏内积。对 $\langle A,B\rangle_F$ 用向量 Cauchy–Schwarz：

$$
\bigl|\langle A,B\rangle_F\bigr|
\le\sqrt{\sum_{p,q}A_{pq}^2}\sqrt{\sum_{p,q}B_{pq}^2}
=\|A\|_F\|B\|_F.
$$

$\blacksquare$

**命题 2（次乘性）**：对 $A\in\mathbb R^{n\times m}$、$C\in\mathbb R^{m\times p}$，$\|AC\|_F\le\|A\|_F\|C\|_F$。

**证明（不用谱范数，直接放缩）**：

$$
\|AC\|_F^2=\sum_{i=1}^n\sum_{j=1}^p\Bigl(\sum_{q=1}^m a_{iq}c_{qj}\Bigr)^2.
$$

对每个 $(i,j)$ 用 Cauchy–Schwarz：

$$
\Bigl(\sum_{q=1}^m a_{iq}c_{qj}\Bigr)^2
\le\Bigl(\sum_{q=1}^m a_{iq}^2\Bigr)\Bigl(\sum_{q=1}^m c_{qj}^2\Bigr).
$$

求和：

$$
\|AC\|_F^2
\le\Bigl(\sum_{i,q}a_{iq}^2\Bigr)\Bigl(\sum_{q,j}c_{qj}^2\Bigr)
=\|A\|_F^2\|C\|_F^2.
$$

开方即得。$\blacksquare$

**命题 3（三角不等式）**：$\|A+B\|_F\le\|A\|_F+\|B\|_F$。

**证明**：把 $A,B$ 按元素拉直为 $a,b\in\mathbb R^{nm}$，则 $\|A\|_F=\|a\|_2$、$\|A+B\|_F=\|a+b\|_2$。由欧氏范数的三角不等式即得。$\blacksquare$

**命题 4（齐次性）**：$\|cA\|_F=|c|\,\|A\|_F$。

**证明**：$\|cA\|_F^2=\sum_{i,j}(ca_{ij})^2=c^2\sum_{i,j}a_{ij}^2=c^2\|A\|_F^2$，开方取绝对值。$\blacksquare$

【课堂强调】老师两次强调这四条「留作习题，大家下来可以去做一下」「这四条性质，大家下来可以去证一下」。它们构成 F 范数作为「矩阵欧氏范数」的公理体系。

### 2.14 课后习题 1.1：证明 0 ≤ ζ_i ≤ 1

**命题**：在 $Y^\top Y=I_k$（$Y\in\mathbb R^{d\times k}$）下，对每个 $i=1,\dots,d$，

$$
\zeta_i=\sum_{j=1}^kY_{ij}^2=\|r_i\|_2^2
$$

满足 $0\le\zeta_i\le1$，其中 $r_i\in\mathbb R^k$ 是 $Y$ 的第 $i$ 行。

**证明**：

**非负性**：平方和显然 $\ge0$。

**上界**：把 $Y^\top Y=I_k$ 逐元素展开。对任意 $p,q$，

$$
(Y^\top Y)_{pq}=\sum_{i=1}^dY_{ip}Y_{iq}
=\sum_{i=1}^d(r_i)_p(r_i)_q
=\Bigl(\sum_{i=1}^dr_ir_i^\top\Bigr)_{pq},
$$

故

$$
\sum_{i=1}^dr_ir_i^\top=Y^\top Y=I_k.
$$

拆出第 $i$ 项：

$$
I_k-r_ir_i^\top=\sum_{j\ne i}r_jr_j^\top\succeq0
\quad\Longrightarrow\quad
r_ir_i^\top\preceq I_k.
$$

半正定矩阵 $r_ir_i^\top$ 的最大特征值为 $r_i^\top r_i=\|r_i\|_2^2$（当 $r_i\ne0$；$r_i=0$ 时 $\zeta_i=0$ 显然成立）。而 $r_ir_i^\top\preceq I_k$ 意味着最大特征值 $\le1$，故

$$
\zeta_i=\|r_i\|_2^2\le1.
$$

综上 $0\le\zeta_i\le1$。$\blacksquare$

**与性质二的呼应**：对 $\sum_{i=1}^dr_ir_i^\top=I_k$ 取迹，立得 $\sum_{i=1}^d\zeta_i=k$。可见「$0\le\zeta_i\le1$」与「$\sum\zeta_i=k$」同出一条矩阵恒等式，二者共同把 $\zeta$ 限制为一个「$r$ 维概率型」分配：总量为 $k$，每份不超过 $1$。

### 2.15 PCA 的最优性：方差最大 ⇔ 重构误差最小

**定理（PCA 最优性）**：设 $X_c$ 为中心化数据矩阵，$S=\frac1NX_cX_c^\top$。对任意 $W\in\mathbb R^{d\times k}$，$W^\top W=I_k$，

$$
\operatorname{tr}(W^\top SW)=\frac1N\|W^\top X_c\|_F^2
$$

是投影后样本的总方差；且

$$
\|X_c-WW^\top X_c\|_F^2
=\|X_c\|_F^2-\|W^\top X_c\|_F^2.
$$

因此「最大化投影方差」与「最小化重构误差」是同一个问题的两种说法，最优解都是 $W=U_k$（$X_c$ 的前 $k$ 个左奇异向量），最优值为 $\sum_{i=1}^k\lambda_i(S)$。

**证明**：

**第一步：方差恒等式。** 第 $m$ 个样本投影后的方差为 $\frac1N\sum_m\|W^\top x_m^c\|_2^2=\frac1N\|W^\top X_c\|_F^2$。又

$$
\operatorname{tr}(W^\top SW)
=\operatorname{tr}\Bigl(W^\top\frac1NX_cX_c^\top W\Bigr)
=\frac1N\operatorname{tr}(W^\top X_cX_c^\top W)
=\frac1N\|W^\top X_c\|_F^2,
$$

最后一步用引理 1 与循环性。

**第二步：重构误差恒等式。** 由 2.5 节的展开（把 $X$ 换成 $X_c$），

$$
\|X_c-WW^\top X_c\|_F^2
=\operatorname{tr}(X_c^\top X_c)-\operatorname{tr}(W^\top X_cX_c^\top W)
=\|X_c\|_F^2-\|W^\top X_c\|_F^2.
$$

**第三步：同一优化问题。** 因为 $\|X_c\|_F^2$ 与 $W$ 无关，最小化重构误差等价于最大化 $\|W^\top X_c\|_F^2$，即最大化投影方差。把 $C=X_cX_c^\top$ 代入 2.9 节的核心命题，最优 $W=U_k$，最大投影方差为 $\frac1N\sum_{i\le k}\sigma_i^2=\sum_{i\le k}\lambda_i(S)$。$\blacksquare$

**总方差与解释比例**：$\operatorname{tr}(S)=\frac1N\|X_c\|_F^2$ 是数据的总方差；第 $i$ 个主成分解释的比例为 $\lambda_i(S)/\operatorname{tr}(S)=\sigma_i^2/\sum_j\sigma_j^2$。

### 2.16 目标秩选择的定量准则

把 1.13 节的直观准则写成可执行的判别式。

**定义（能量比）**：

$$
\eta_k=\frac{\sum_{i=1}^k\sigma_i^2}{\sum_{i=1}^r\sigma_i^2},\qquad k=0,1,\dots,r.
$$

$\eta_0=0$，$\eta_r=1$，且 $\eta_k$ 单调不减。

**准则 A（能量阈值）**：给定 $0<\varepsilon<1$，取

$$
k^\star=\min\{k:\eta_k\ge1-\varepsilon\}.
$$

常用 $\varepsilon=0.10$（保留 $90\%$）或 $0.05$（保留 $95\%$）。

**准则 B（相对误差阈值）**：若要求

$$
\frac{\|X-\hat X^\star\|_F}{\|X\|_F}\le\delta,
$$

则由误差公式需

$$
1-\eta_k\le\delta^2
\quad\Longleftrightarrow\quad
\eta_k\ge1-\delta^2.
$$

注意阈值是 $\delta^2$ 而不是 $\delta$：相对误差 $5\%$ 对应能量比 $99.75\%$。

**准则 C（间隙准则）**：若存在 $k$ 使

$$
\frac{\sigma_k}{\sigma_{k+1}}\ge\tau
$$

（例如 $\tau=5$ 或 $10$），则取该 $k$；它表示第 $k$ 个方向之后出现明显断层。

**准则 D（肘部）**：令 $d_i=\sigma_i-\sigma_{i+1}$（$i=1,\dots,r-1$），取 $d_i$ 最大处的 $i$ 作为 $k$。这是「下降最快变慢」的离散版本。

**准则 E（下游验证）**：在候选集合 $\{1,2,\dots,r\}$ 上训练下游模型，用验证集指标选 $k$；重构误差最小不保证分类/检索最优。

**一致性检查**：无论用哪种准则，都必须满足 $0\le k\le r$；若算出的 $k>r$，说明阈值过严或数据本身接近满秩，此时低秩压缩没有意义。

### 2.17 从 SVD 直接读出 PCA 的全部量

设中心化矩阵 $X_c=U\Sigma V^\top$，$r=\operatorname{rank}(X_c)$。则 PCA 的所有量都可以直接从 SVD 读出，不必另算协方差：

| 量 | 公式 | 维数 |
|---|---|---|
| 主成分方向 | $U$ 的列 $u_i$ | $d\times1$ |
| 第 $i$ 个主成分方差 | $\lambda_i(S)=\sigma_i^2/N$ | 标量 |
| 得分矩阵 | $Z=U_k^\top X_c=\Sigma_kV_k^\top$ | $k\times N$ |
| 重构矩阵 | $\hat X_c=U_k\Sigma_kV_k^\top$ | $d\times N$ |
| 解释方差比 | $\sigma_i^2/\sum_{j=1}^r\sigma_j^2$ | 标量 |

得分公式 $U_k^\top X_c=\Sigma_kV_k^\top$ 来自 $U_k^\top U=\begin{pmatrix}I_k&0\end{pmatrix}$，它说明：**得分就是「奇异值乘右奇异向量」**，不需要先算 $U_k$ 再乘数据。

【补充·计算技巧】当 $d\gg N$ 时，$XX^\top$ 是 $d\times d$ 的大矩阵，直接特征分解很贵；改为对 $X^\top X$（$N\times N$）特征分解，得到 $V$ 与 $\sigma_i^2$，再用截断公式 $U_r=X_cV_r\Sigma_r^{-1}$ 还原左奇异向量。反之，$N\gg d$ 时对 $XX^\top$ 分解更省。二者数学上等价，只是计算路径不同。

## 3. 算法 / 解题步骤

### 3.1 算法 A：截断 SVD 求最优低秩近似

**输入**：数据矩阵 $X\in\mathbb R^{d\times N}$，目标秩 $k$（$0\le k\le r$）。
**输出**：最优低秩近似 $\hat X^\star$、误差、能量比。

**步骤**：

1. 对 $X$ 做 SVD：$X=U\Sigma V^\top$，奇异值按降序排列。
2. 取前 $k$ 个奇异值及对应的左右奇异向量：$U_k,\Sigma_k,V_k$。
3. 令 $\hat X^\star=U_k\Sigma_kV_k^\top=\sum_{i=1}^k\sigma_i u_iv_i^\top$。
4. 误差直接读奇异值：$\|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2$。
5. 能量比 $\eta_k=\sum_{i\le k}\sigma_i^2/\sum_{i\le r}\sigma_i^2$。

**为什么这样做**：主定理保证截断 SVD 就是秩约束下 F 范数误差的最小值，不需要迭代优化。

**复杂度**【补充】：完整 SVD 约为 $O(\min(dN^2,d^2N))$；若只需前 $k$ 个，可用截断 SVD 算法（如随机化 SVD、Lanczos），代价更低。

**小例子**：$X=\operatorname{diag}(4,3)$，$k=1$。$U=V=I_2$，$\Sigma=\operatorname{diag}(4,3)$。取 $U_1=(1,0)^\top$、$V_1=(1,0)^\top$、$\sigma_1=4$，得 $\hat X^\star=\operatorname{diag}(4,0)$；误差平方 $=\sigma_2^2=9$，误差 $=3$；能量比 $16/25=64\%$。

### 3.2 算法 B：编码—解码（给定 W）

**输入**：数据矩阵 $X\in\mathbb R^{d\times N}$，字典矩阵 $W\in\mathbb R^{d\times k}$（$W^\top W=I_k$）。
**输出**：坐标 $Z$、重构 $\hat X$。

**步骤**：

1. 编码：$Z=W^\top X\in\mathbb R^{k\times N}$，第 $m$ 列为 $z_m=W^\top x_m$。
2. 解码：$\hat X=WZ=WW^\top X\in\mathbb R^{d\times N}$。
3. 逐样本误差：$\|\hat x_m-x_m\|_2^2=\|x_m\|_2^2-\|z_m\|_2^2$（勾股定理）。
4. 总误差：$\|\hat X-X\|_F^2=\|X\|_F^2-\|Z\|_F^2$。

**为什么第 3 步成立**：$x_m=\hat x_m+(x_m-\hat x_m)$，且 $\hat x_m\in\mathcal W$、$x_m-\hat x_m\perp\mathcal W$，故 $\|x_m\|^2=\|\hat x_m\|^2+\|x_m-\hat x_m\|^2$，而 $\|\hat x_m\|=\|z_m\|$（正交变换保长度）。

**小例子**：取

$$
W=\begin{pmatrix}1/\sqrt2&1/\sqrt2\\1/\sqrt2&-1/\sqrt2\\0&0\end{pmatrix},
\qquad x=\begin{pmatrix}1\\1\\1\end{pmatrix}.
$$

编码：$z_1=(1+1+0)/\sqrt2=\sqrt2$，$z_2=(1-1+0)/\sqrt2=0$，故 $z=(\sqrt2,0)^\top$。
解码：$\hat x=\sqrt2\,w_1=(1,1,0)^\top$。
误差：$\|x-\hat x\|_2=\|(0,0,1)^\top\|_2=1$；用勾股公式 $\|x\|^2-\|z\|^2=3-2=1$，一致。

### 3.3 算法 C：由 XX^T 求最优字典 W*

**输入**：$X\in\mathbb R^{d\times N}$，目标秩 $k$。
**输出**：$W^\star\in\mathbb R^{d\times k}$。

**步骤**：

1. 计算 $C=XX^\top\in\mathbb R^{d\times d}$。
2. 对 $C$ 做特征分解 $C=U\Lambda U^\top$，特征值降序排列。
3. 取前 $k$ 个特征值对应的单位特征向量 $u_1,\dots,u_k$。
4. 若存在重特征值，对相应特征子空间内的向量做 Gram–Schmidt 正交化并单位化。
5. 拼成 $W^\star=\begin{pmatrix}u_1&\cdots&u_k\end{pmatrix}=U_k$。

**为什么用 $XX^\top$ 而不是 $X^\top X$**：我们需要的是 $d$ 维的左奇异向量 $u_i$，它们正是 $XX^\top$ 的特征向量；$X^\top X$ 给出的是 $N$ 维的右奇异向量 $v_i$。当 $d\ll N$ 时，算 $d\times d$ 的 $XX^\top$ 更省。

**小例子**：

$$
C=\begin{pmatrix}2&1&0\\1&2&0\\0&0&0.5\end{pmatrix},\qquad k=2.
$$

左上 $2\times2$ 块的特征值为 $3,1$，对应特征向量 $(1,1,0)^\top/\sqrt2$、$(1,-1,0)^\top/\sqrt2$；第三维特征值 $0.5$，特征向量 $e_3$。降序为 $3,1,0.5$，取前两个：

$$
W^\star=\begin{pmatrix}1/\sqrt2&1/\sqrt2\\1/\sqrt2&-1/\sqrt2\\0&0\end{pmatrix}.
$$

验证：$W^{\star\top}W^\star=I_2$。

### 3.4 算法 D：PCA 完整流程

**输入**：样本 $x_1,\dots,x_N\in\mathbb R^d$，目标维数 $k$。
**输出**：主成分方向、得分、解释方差比、重构。

**步骤**：

1. 计算均值 $\mu=\frac1N\sum_m x_m$。
2. 中心化：$x_m^c=x_m-\mu$，拼成 $X_c$。
3. 计算协方差 $S=\frac1NX_cX_c^\top$（或 $\frac1{N-1}$，只差常数，不影响特征向量）。
4. 对 $S$ 特征分解，或对 $X_c$ 做 SVD（$S=\frac1NU\Sigma^2U^\top$）。
5. 取前 $k$ 个特征向量 $U_k$ 作为主成分方向。
6. 计算得分 $Z=U_k^\top X_c$。
7. 计算解释方差比 $\lambda_i/\sum_j\lambda_j=\sigma_i^2/\sum_j\sigma_j^2$。
8. 重构 $\hat X_c=U_kU_k^\top X_c$，再加回均值 $\hat X=\hat X_c+\mu\mathbf 1^\top$。

**小例子**：四个点 $(2,0),(-2,0),(0,1),(0,-1)$，均值为 $0$，$S=\operatorname{diag}(2,0.5)$。取 $k=1$，$U_1=e_1$，得分 $(2,-2,0,0)$，解释方差比 $80\%$，重构点 $(2,0),(-2,0),(0,0),(0,0)$。

### 3.5 算法 E：目标秩 k 的选择流程

**输入**：奇异值 $\sigma_1\ge\cdots\ge\sigma_r>0$，阈值 $1-\varepsilon$。
**输出**：$k^\star$。

**步骤**：

1. 计算平方 $\sigma_i^2$ 与总和 $T=\sum_{i=1}^r\sigma_i^2$。
2. 依次累加，得到 $\eta_k=\sum_{i\le k}\sigma_i^2/T$。
3. 取满足 $\eta_k\ge1-\varepsilon$ 的最小 $k$。
4. 检查奇异值间隙：若 $\sigma_k/\sigma_{k+1}$ 很大，优先取该 $k$。
5. 若用于下游任务，在候选 $k$ 上用验证集指标最终确认。

**小例子**：$\sigma=(5,3,1,1)$，平方和 $36$。$\eta_1=25/36=69.4\%$，$\eta_2=34/36=94.4\%$，$\eta_3=35/36=97.2\%$。
若 $\varepsilon=0.10$（保留 $90\%$），取 $k=2$；若 $\varepsilon=0.05$（保留 $95\%$），取 $k=3$。

## 4. 典型例题

### 4.1 例题 1：Frobenius 范数的三种算法

**题目**：设

$$
A=\begin{pmatrix}1&2\\2&4\end{pmatrix},
$$

求 $\|A\|_F$，并用三种等价算法验证。

**思路**：分别用元素平方和、$\operatorname{tr}(A^\top A)$、奇异值平方和。

**板书**：

1. 元素平方和：$1^2+2^2+2^2+4^2=1+4+4+16=25$，故 $\|A\|_F=5$。
2. $A^\top A=\begin{pmatrix}5&10\\10&20\end{pmatrix}$，$\operatorname{tr}(A^\top A)=5+20=25$，故 $\|A\|_F=5$。
3. 特征多项式 $\det(A^\top A-\lambda I)=(5-\lambda)(20-\lambda)-100=\lambda^2-25\lambda=\lambda(\lambda-25)$，特征值 $25,0$；奇异值 $5,0$；$\sqrt{25+0}=5$。

**答案**：$\|A\|_F=5$，且 $\operatorname{rank}(A)=1$。

**变式**：$A=\operatorname{diag}(3,4)$。元素平方和 $9+16=25$，$\|A\|_F=5$；$A^\top A=\operatorname{diag}(9,16)$，特征值 $9,16$，奇异值 $3,4$，$\sqrt{9+16}=5$。

### 4.2 例题 2：SVD 与秩 1 最优近似

**题目**：设 $X=\operatorname{diag}(4,3)$，求 $k=1$ 时的最优低秩近似 $\hat X^\star$ 与误差。

**思路**：$X$ 已是对角阵，奇异值就是对角元，按降序为 $4,3$。

**板书**：

$U=V=I_2$，$\Sigma=\operatorname{diag}(4,3)$，$\sigma_1=4,\sigma_2=3$。取前 $1$ 个：

$$
\hat X^\star=\sigma_1u_1v_1^\top=4\begin{pmatrix}1\\0\end{pmatrix}\begin{pmatrix}1&0\end{pmatrix}
=\begin{pmatrix}4&0\\0&0\end{pmatrix}.
$$

误差：

$$
\|X-\hat X^\star\|_F^2=\sigma_2^2=9,\qquad \|X-\hat X^\star\|_F=3.
$$

**验算**：$X-\hat X^\star=\operatorname{diag}(0,3)$，F 范数 $=3$，一致。能量比 $16/25=64\%$。

**变式**：$X=\begin{pmatrix}1&1\\1&1\end{pmatrix}$，$k=1$。$X$ 本身秩为 $1$，故 $\hat X^\star=X$，误差为 $0$。

### 4.3 例题 3：由 XX^T 求 W* 与投影矩阵 P

**题目**：设某数据矩阵满足

$$
XX^\top=C=\begin{pmatrix}2&1&0\\1&2&0\\0&0&0.5\end{pmatrix},
$$

取 $k=2$，求 $W^\star$ 与 $P=W^\star W^{\star\top}$，并验证 $P$ 的两条性质。

**思路**：对 $C$ 特征分解，取前两个特征向量。

**板书**：

左上块特征值：$\det\begin{pmatrix}2-\lambda&1\\1&2-\lambda\end{pmatrix}=(2-\lambda)^2-1=(\lambda-3)(\lambda-1)$，故 $3,1$；第三维特征值 $0.5$。降序 $3,1,0.5$。

对应单位特征向量：

$$
u_1=\frac{1}{\sqrt2}\begin{pmatrix}1\\1\\0\end{pmatrix},\quad
u_2=\frac{1}{\sqrt2}\begin{pmatrix}1\\-1\\0\end{pmatrix},\quad
u_3=\begin{pmatrix}0\\0\\1\end{pmatrix}.
$$

故

$$
W^\star=\begin{pmatrix}1/\sqrt2&1/\sqrt2\\1/\sqrt2&-1/\sqrt2\\0&0\end{pmatrix}.
$$

投影矩阵：

$$
P=u_1u_1^\top+u_2u_2^\top
=\begin{pmatrix}1&0&0\\0&1&0\\0&0&0\end{pmatrix}.
$$

**验证**：$P^\top=P$；$P^2=P$（对角元 $0/1$ 的幂等性显然）；$\operatorname{tr}(P)=2=k$。

**答案**：$W^\star$ 如上，$P=\operatorname{diag}(1,1,0)$。

**变式**：若取 $k=3$，则 $W^\star=I_3$，$P=I_3$，$\hat X=X$。

### 4.4 例题 4：上界命题的具体验证

**题目**：设 $C=\operatorname{diag}(5,3)$，$k=1$，$w=(\cos\theta,\sin\theta)^\top$。求 $G=w^\top Cw$，验证 $G\le\lambda_1=5$，并指出等号条件。

**思路**：把 $G$ 写成 $\theta$ 的函数，直接看最大值。

**板书**：

$$
G=w^\top Cw=5\cos^2\theta+3\sin^2\theta=3+2\cos^2\theta.
$$

因为 $0\le\cos^2\theta\le1$，所以

$$
3\le G\le5.
$$

最大值 $5$ 在 $\cos^2\theta=1$（即 $\theta=0$，$w=e_1=u_1$）时取到；最小值 $3$ 在 $\theta=\pi/2$（$w=e_2$）时取到。

用 $\zeta$ 的语言：$Y=U^\top w=w$（因 $U=I$），$\zeta_1=\cos^2\theta$，$\zeta_2=\sin^2\theta$，满足 $\zeta_1+\zeta_2=1=k$、$0\le\zeta_i\le1$。于是

$$
G=5\zeta_1+3\zeta_2.
$$

等号 $G=5$ 要求 $\zeta_1=1,\zeta_2=0$，正是「把全部预算给最大的 $\lambda_1$」。

**误差视角**：$\operatorname{tr}(C)=8$，故 $\|X-\hat X\|_F^2=8-G=5-2\cos^2\theta$，最小值 $3=\lambda_2$ 在 $\theta=0$ 取到，与误差公式 $\sigma_2^2=3$ 一致。

**答案**：$G=3+2\cos^2\theta\le5$，等号当且仅当 $w=\pm e_1$。

### 4.5 例题 5：编码—解码全流程

**题目**：取 4.3 中的 $W^\star$，对 $x=(1,1,1)^\top$ 做编码、解码，并求投影矩阵作用的结果与误差。

**思路**：先算 $z=W^\top x$，再算 $\hat x=Wz$，最后验证 $\hat x=Px$。

**板书**：

编码：

$$
z_1=w_1^\top x=\frac{1+1+0}{\sqrt2}=\sqrt2,\qquad
z_2=w_2^\top x=\frac{1-1+0}{\sqrt2}=0,
$$

故 $z=(\sqrt2,0)^\top$。

解码：

$$
\hat x=Wz=\sqrt2\,w_1=\sqrt2\cdot\frac{1}{\sqrt2}\begin{pmatrix}1\\1\\0\end{pmatrix}
=\begin{pmatrix}1\\1\\0\end{pmatrix}.
$$

用投影矩阵：

$$
Px=\begin{pmatrix}1&0&0\\0&1&0\\0&0&0\end{pmatrix}\begin{pmatrix}1\\1\\1\end{pmatrix}
=\begin{pmatrix}1\\1\\0\end{pmatrix},
$$

与解码结果一致。

误差：

$$
\|x-\hat x\|_2=\|(0,0,1)^\top\|_2=1.
$$

用勾股公式：$\|x\|_2^2-\|z\|_2^2=3-2=1$，一致。

**答案**：$z=(\sqrt2,0)^\top$，$\hat x=(1,1,0)^\top$，误差 $1$。

### 4.6 例题 6：PCA 手算与解释方差

**题目**：四个二维点 $(2,0),(-2,0),(0,1),(0,-1)$，做 PCA，求主成分、得分、解释方差比；若要求累计解释 $85\%$，取几个主成分？

**思路**：均值已是 $0$，直接算 $XX^\top$ 与协方差。

**板书**：

$$
X=\begin{pmatrix}2&-2&0&0\\0&0&1&-1\end{pmatrix},
\qquad
XX^\top=\begin{pmatrix}8&0\\0&2\end{pmatrix}.
$$

协方差（$1/N$，$N=4$）：

$$
S=\frac14XX^\top=\begin{pmatrix}2&0\\0&0.5\end{pmatrix}.
$$

特征值 $2,0.5$，特征向量 $e_1,e_2$。第一主成分 $u_1=(1,0)^\top$，第二主成分 $u_2=(0,1)^\top$。

得分：$z_m=u_1^\top x_m$，依次为 $2,-2,0,0$。

解释方差比：$2/(2+0.5)=80\%$，$0.5/2.5=20\%$。

累计：$k=1$ 为 $80\%<85\%$；$k=2$ 为 $100\%\ge85\%$。故取 $k=2$。

若只要求 $75\%$，则 $k=1$ 即可；此时重构点为 $(2,0),(-2,0),(0,0),(0,0)$，误差平方和 $1+1=2=\sigma_2^2$。

**答案**：主成分方向 $e_1,e_2$；得分 $(2,-2,0,0)$；解释比 $80\%,20\%$；$85\%$ 阈值下取 $k=2$。

**变式**：若把四个点整体平移到 $(102,100),(-98,100),(100,101),(100,99)$，不中心化直接 SVD，第一奇异方向会被均值 $(100,100)$ 拉偏；中心化后仍得到 $e_1,e_2$。这说明 PCA 必须先中心化。

### 4.7 例题 7：目标秩的选择

**题目**：某矩阵的奇异值为 $(5,3,1,1)$，分别按 $90\%$、$95\%$、$99\%$ 的能量阈值选 $k$，并给出对应的相对重构误差。

**思路**：算平方、累计能量比。

**板书**：

平方：$(25,9,1,1)$，总和 $36$。

| $k$ | 前 $k$ 个平方和 | $\eta_k$ | $1-\eta_k$ | 相对误差 $\sqrt{1-\eta_k}$ |
|---|---|---|---|---|
| 1 | 25 | 69.4% | 30.6% | 55.3% |
| 2 | 34 | 94.4% | 5.6% | 23.6% |
| 3 | 35 | 97.2% | 2.8% | 16.7% |
| 4 | 36 | 100% | 0 | 0 |

**答案**：$90\%$ 阈值取 $k=2$（$94.4\%$）；$95\%$ 阈值取 $k=3$（$97.2\%$）；$99\%$ 阈值取 $k=4$（$100\%$）。

**注意**：若题目要求「相对误差不超过 $5\%$」，需要 $1-\eta_k\le0.05^2=0.0025$，即 $\eta_k\ge99.75\%$，本例只能取 $k=4$。这说明能量阈值与误差阈值不能混用。

### 4.8 课本例题：高斯图像的低秩压缩

**题目（课本例题）**：一张 $512\times512$ 的黑白图像，视作 $512\times512$ 矩阵，元素表示像素灰度。对它做低秩分解，观察奇异值分布。

**课堂讲法**：老师原话：「比如说我们这个书上给了一个低秩分解这样一个例子，比如这个图像……大家应该都认识，就是高斯，这个图像是一个黑白的，比如说它是一个 $512\times512$ 的矩阵」。计算分三步：

1. 对该矩阵作 SVD，得奇异值；
2. 把奇异值按从大到小排列；
3. 画出奇异值分布曲线，观察其形态。

**观察结果**：老师描述「大的特征值非常的大，远远超过了其他奇异值」，即奇异值快速衰减。

**理论解释**：由误差公式，取前 $k$ 个奇异值的重构误差平方为 $\sum_{i>k}\sigma_i^2$。奇异值衰减快，意味着尾部平方和很小，故少量主成分就能高保真还原图像的主要结构。

**存储估算**【补充，用来说明压缩效果，不是讲义给出的具体数值】：

| $k$ | 需存储 $k(2\times512+1)$ 个数 | 占原矩阵 $512^2=262144$ 的比例 |
|---|---|---|
| 10 | 10250 | 3.9% |
| 50 | 51250 | 19.5% |
| 100 | 102500 | 39.1% |

**说明**：讲义明确「这个例题的话，我们下节课再给大家去进行详细的介绍，今天就先讲到这里」。本次课只讲到「奇异值分布」这一步观察；完整的数值计算（不同 $k$ 下的误差与图像质量）留待后续展开。复习时先掌握「矩阵化 → SVD → 排序看分布 → 用误差公式估算」这条框架即可。

### 4.9 补充例题：2×3 矩阵的完整 SVD 与秩 1 近似

**题目**：设

$$
X=\begin{pmatrix}1&1&0\\0&1&1\end{pmatrix},
$$

求完整 SVD，并求 $k=1$ 时的最优低秩近似与误差。

**思路**：先算 $XX^\top$（$2\times2$，手算方便），再回代求右奇异向量。

**板书**：

第一步，算 $C=XX^\top$：

$$
XX^\top=\begin{pmatrix}1&1&0\\0&1&1\end{pmatrix}\begin{pmatrix}1&0\\1&1\\0&1\end{pmatrix}
=\begin{pmatrix}2&1\\1&2\end{pmatrix}.
$$

特征值：$\det\begin{pmatrix}2-\lambda&1\\1&2-\lambda\end{pmatrix}=(2-\lambda)^2-1=(\lambda-3)(\lambda-1)$，故 $\lambda_1=3,\lambda_2=1$，$\sigma_1=\sqrt3,\sigma_2=1$。

单位特征向量：$u_1=(1,1)^\top/\sqrt2$，$u_2=(1,-1)^\top/\sqrt2$。

第二步，求右奇异向量 $v_i=X^\top u_i/\sigma_i$：

$$
X^\top u_1=\frac{1}{\sqrt2}\begin{pmatrix}1\\2\\1\end{pmatrix},
\qquad
v_1=\frac{1}{\sqrt3}\cdot\frac{1}{\sqrt2}\begin{pmatrix}1\\2\\1\end{pmatrix}
=\frac{1}{\sqrt6}\begin{pmatrix}1\\2\\1\end{pmatrix}.
$$

$$
X^\top u_2=\frac{1}{\sqrt2}\begin{pmatrix}1\\0\\-1\end{pmatrix},
\qquad
v_2=\frac{1}{1}\cdot\frac{1}{\sqrt2}\begin{pmatrix}1\\0\\-1\end{pmatrix}
=\frac{1}{\sqrt2}\begin{pmatrix}1\\0\\-1\end{pmatrix}.
$$

验证：$\|v_1\|^2=(1+4+1)/6=1$，$\|v_2\|^2=(1+0+1)/2=1$，$v_1^\top v_2=(1+0-1)/\sqrt{12}=0$。

第三步，$k=1$ 的截断：

$$
\hat X^\star=\sigma_1u_1v_1^\top
=\sqrt3\cdot\frac{1}{\sqrt2}\begin{pmatrix}1\\1\end{pmatrix}\cdot\frac{1}{\sqrt6}\begin{pmatrix}1&2&1\end{pmatrix}
=\frac12\begin{pmatrix}1&2&1\\1&2&1\end{pmatrix}
=\begin{pmatrix}0.5&1&0.5\\0.5&1&0.5\end{pmatrix}.
$$

第四步，误差：

$$
\|X-\hat X^\star\|_F^2=\sigma_2^2=1.
$$

直接验算：$X-\hat X^\star=\begin{pmatrix}0.5&0&-0.5\\-0.5&0&0.5\end{pmatrix}$，平方和 $=0.25+0.25+0.25+0.25=1$，一致。能量比 $3/4=75\%$。

**答案**：$\sigma=(\sqrt3,1)$，$u_1=(1,1)^\top/\sqrt2$，$u_2=(1,-1)^\top/\sqrt2$，$v_1=(1,2,1)^\top/\sqrt6$，$v_2=(1,0,-1)^\top/\sqrt2$；$\hat X^\star$ 如上，误差平方为 $1$。

## 5. 易错点与反例

### 5.1 把「降维」理解成「把每个样本变成 k 维」

**错在哪**：认为降维后 $x_m$ 从 $d$ 维变成 $k$ 维，于是把 $\hat x_m$ 写成 $k$ 维向量，后续所有维数全乱。

**正确做法**：降的是**列空间的维数（秩）**。重构样本 $\hat x_m\in\mathbb R^d$ 仍是 $d$ 维，只是被限制在一个 $k$ 维子空间里；真正 $k$ 维的是坐标 $z_m=W^\top x_m$。判别方法：检查 $\hat x_m=Wz_m$ 的维数，$W$ 是 $d\times k$、$z_m$ 是 $k\times1$，乘出来必须是 $d\times1$。

### 5.2 把 W^T W = I_k 与 WW^T = I_d 混为一谈

**错在哪**：由 $W^\top W=I_k$ 推出 $WW^\top=I_d$，进而认为 $P=WW^\top$ 是单位阵、$\hat X=X$。

**正确做法**：$W$ 是 $d\times k$ 的长方阵，$W^\top W$ 是 $k\times k$，$WW^\top$ 是 $d\times d$。$WW^\top=I_d$ 只在 $k=d$ 时成立；一般 $k<d$ 时 $P$ 是秩 $k$ 的投影矩阵，特征值为 $k$ 个 $1$ 和 $d-k$ 个 $0$。

### 5.3 只验证 P^2 = P 就断言「正交投影」

**错在哪**：幂等性只是投影的必要条件，不是正交投影的充分条件。

**反例**：

$$
P_0=\begin{pmatrix}1&1\\0&0\end{pmatrix},\qquad P_0^2=P_0,
$$

但 $P_0^\top\ne P_0$。它把向量沿斜方向投影，不是正交投影。

**正确做法**：正交投影必须同时满足 $P^\top=P$ 与 $P^2=P$，且能写成 $P=WW^\top$（$W^\top W=I_k$）。考试若要求「证明 $P$ 是正交投影」，两条性质都要写。

### 5.4 特征值不排序，或取了最小的 k 个

**错在哪**：求出特征值后按自然顺序取前 $k$ 个，或误以为「小特征值更重要」。

**正确做法**：先降序排列 $\lambda_1\ge\cdots\ge\lambda_r$，再取前 $k$ 个。低秩近似保留的是**最大**的奇异值/特征值，丢弃的是尾部。若题目给出的是乱序特征值，第一步就是排序。

### 5.5 误差公式记错：漏平方、漏开方、阈值混用

**错在哪**：

- 把 $\|X-\hat X^\star\|_F^2=\sum_{i>k}\sigma_i^2$ 记成 $\sum_{i>k}\sigma_i$；
- 题目问「误差」时直接答平方和，忘记开方；
- 要求「相对误差不超过 $5\%$」时用 $1-\eta_k\le0.05$，而正确应为 $1-\eta_k\le0.05^2=0.0025$。

**正确做法**：分清「平方误差」「误差（F 范数）」「相对平方误差」「相对误差」四个量；能量比 $\eta_k$ 对应的是平方误差比。

### 5.6 把奇异值与特征值混用

**错在哪**：写 $\sigma_i=\lambda_i(XX^\top)$ 或 $\lambda_i=\sigma_i$。

**正确做法**：$\sigma_i^2=\lambda_i(XX^\top)=\lambda_i(X^\top X)$，且 $\sigma_i\ge0$。只有当矩阵本身是半正定对称阵时，奇异值才等于特征值；一般矩阵二者不同（特征值甚至可以是负数或复数）。

### 5.7 PCA 不中心化

**错在哪**：直接对原始 $X$ 做 SVD，把第一左奇异向量当第一主成分。

**反例**：数据点都在 $(100,100)$ 附近，只有很小的波动。未中心化时，均值方向 $(1,1)/\sqrt2$ 的能量压倒一切，第一奇异向量几乎就是均值方向；中心化后才会指向真正的波动方向。

**正确做法**：PCA 的第一步永远是减去均值 $\mu$；重构时再把均值加回去。判断题目是否要求 PCA，看它是否说「中心化」「协方差」「主成分」。

### 5.8 用 X^T X 的特征向量当字典矩阵

**错在哪**：对 $X^\top X$ 特征分解，取特征向量 $v_i\in\mathbb R^N$ 拼成 $W$，但 $W$ 需要的是 $d$ 维向量。

**正确做法**：$W^\star=U_k$，取自 $XX^\top$（$d\times d$）的特征向量 $u_i$；$X^\top X$ 的特征向量 $v_i$ 是右奇异向量，用于构造 $V_k$ 和得分（$U_k^\top X=\Sigma_kV_k^\top$）。当 $d\ne N$ 时二者维数不同，混用会直接报维数错误。

### 5.9 认为最优字典 W* 唯一

**错在哪**：认为 $W^\star=U_k$ 是唯一解，忽略特征向量符号与重特征值带来的旋转。

**正确做法**：$W^\star=U_kR$（$R$ 为任意 $k\times k$ 正交阵）都是最优解；特征向量本身也有正负号两种取法。但投影矩阵 $P=U_kU_k^\top$ 与重构 $\hat X=PX$ 唯一。若题目只要求「写出一个最优 $W^\star$」，写 $U_k$ 即可；若问唯一性，要说明可差一个正交右乘。

### 5.10 忽略 k 的取值范围

**错在哪**：取 $k>r$ 还继续套公式，或认为 $k$ 越大误差一定严格变小。

**正确做法**：$0\le k\le r=\operatorname{rank}(X)$。$k=r$ 时 $\hat X^\star=X$，误差为 $0$；$k>r$ 时最优解仍是 $X$，没有额外收益。另外，当 $\sigma_k=\sigma_{k+1}$ 时，增加 $k$ 可能不改变误差（简并），不能说「误差严格下降」。

### 5.11 数值计算中的负特征值

**错在哪**：用浮点算法算 $XX^\top$ 的特征值时出现 $-10^{-15}$ 之类的小负数，仍对它开方，得到复数或 NaN。

**正确做法**：理论上 $XX^\top$ 半正定，特征值非负；数值上把绝对值小于容差（如 $10^{-10}\|\sigma\|$）的负特征值截断为 $0$，再开方。

### 5.12 把 F 范数的误差公式套到其他范数

**错在哪**：题目若问谱范数（2-范数）误差，仍答 $\sqrt{\sum_{i>k}\sigma_i^2}$。

**正确做法**：F 范数的最优误差是 $\sqrt{\sum_{i>k}\sigma_i^2}$；谱范数的最优误差是 $\sigma_{k+1}$。两种范数的最优解都是截断 SVD，但误差值不同。

## 6. 考点清单

### 6.1 课堂强调（讲义明确标注）

**第一档：老师称「整个核心内容」「非常核心的结论」**

1. **主定理**：$\hat X^\star=U_k\Sigma_kV_k^\top=\sum_{i\le k}\sigma_iu_iv_i^\top$ 的陈述与两种写法。【题型：简答、计算】
2. **$W^\star=U_k$**：由 $XX^\top$ 前 $k$ 大特征向量归一正交化构造。【题型：计算题，最适合出具体矩阵】
3. **误差公式**：$\|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2$。【题型：计算、简答】

**第二档：老师称「重点关注」「具体证明一下」**

4. **投影矩阵 $P=WW^\top$** 的对称性与幂等性。【题型：小证明】
5. **上界命题** $\sum_{i\le r}\lambda_i\zeta_i\le\sum_{i\le k}\lambda_i$ 的放缩证明与等号条件。【题型：证明题】
6. **编码/解码** $Z=W^\top X$、$\hat X=WW^\top X$。【题型：推导起点、填空】

**第三档：老师「留作习题」或指明课本出处**

7. **课后习题 1.1**：$0\le\zeta_i\le1$。【题型：证明】
8. **F 范数四条性质**（Cauchy–Schwarz 型、次乘性、三角不等式、齐次性）。【题型：证明】
9. **高斯图像低秩分解**（课本例题，三步框架）。【题型：应用题、简答】

**概念辨析与考核方式**

10. 降维 $=$ 降秩（降列空间维数），不是砍样本维数。【题型：概念辨析，最易错】
11. $x_m$（原始）、$\hat x_m$（重构）、$z_m$（坐标）三者维数与含义不可混。【题型：概念辨析】
12. **不要求手写代码**（老师课末口头说明）。【题型：无编程题】

### 6.2 复习推断（讲义未明说，按内容重要性推断）

1. 给定 $2\times2$ 或 $2\times3$ 矩阵，手算 SVD、截断近似与误差。【复习推断】
2. PCA 的中心化步骤、协方差矩阵、得分与解释方差比。【复习推断】
3. 目标秩 $k$ 的能量比准则与阈值换算（尤其是相对误差 $\delta$ 对应 $\delta^2$）。【复习推断】
4. $W^\star$ 的非唯一性（可右乘正交阵）与 $P$ 的唯一性。【复习推断】
5. Eckart–Young–Mirsky 定理对谱范数的版本 $\sigma_{k+1}$。【补充】

### 6.3 本讲小结：五个必会结果

1. 优化问题 $\min_{\hat X}\|\hat X-X\|_F^2$ s.t. $\operatorname{rank}(\hat X)\le k$，可经「引理 1–3 → 目标展开 → 等价为最大化 $G$ → $C=XX^\top$ 谱分解 → 换元 $Y=U^\top W$ → 对 $\zeta_i$ 求上界」求出解析解。
2. 上界 $\sum_{i=1}^r\lambda_i\zeta_i\le\sum_{i=1}^k\lambda_i$，等号条件 $\zeta_1=\cdots=\zeta_k=1$、$\zeta_{k+1}=\cdots=\zeta_r=0$。
3. 最优字典 $W^\star=U_k$（$XX^\top$ 前 $k$ 大特征向量，归一正交化）。
4. 主定理（截断 SVD）：$\hat X^\star=U_k\Sigma_kV_k^\top=\sum_{i=1}^k\sigma_iu_iv_i^\top$。
5. 误差公式：$\|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2$；奇异值衰减快 $\Rightarrow$ 少量主成分即可高保真还原。

### 6.4 题型与答题模板

**模板 A：求截断 SVD 与误差（计算题）**

1. 写出 $X$ 的 SVD 或 $XX^\top$ 的特征分解；
2. 奇异值/特征值降序排列；
3. 取前 $k$ 个，写 $\hat X^\star=U_k\Sigma_kV_k^\top$；
4. 误差 $=\sum_{i>k}\sigma_i^2$，需要时开方；能量比 $=\sum_{i\le k}\sigma_i^2/\sum_i\sigma_i^2$。

**模板 B：求最优字典 $W^\star$（计算题）**

1. 算 $C=XX^\top$；
2. 求特征值并降序；
3. 求对应单位特征向量；
4. 重特征值时 Gram–Schmidt 正交化；
5. 拼成 $W^\star=U_k$，并验证 $W^{\star\top}W^\star=I_k$。

**模板 C：证明 $P=WW^\top$ 是正交投影（证明题）**

1. 对称性：$P^\top=(WW^\top)^\top=WW^\top=P$；
2. 幂等性：$P^2=W(W^\top W)W^\top=WW^\top=P$；
3. 说明 $Px\in\mathcal W$ 且 $x-Px\perp\mathcal W$。

**模板 D：证明上界命题（证明题）**

拆成前段 $A$ 与后段 $B$；后段用 $\lambda_i\le\lambda_k$ 放缩，前段用 $\lambda_i\ge\lambda_k$ 与 $1-\zeta_i\ge0$ 放缩；两式相加消去 $\sum_{i\le k}\zeta_i$；最后用 $\sum_i\zeta_i=k$（等价地 $M\le k$）得 $G\le\sum_{i\le k}\lambda_i$；再令 $\zeta_i=1$（$i\le k$）、$0$（$i>k$）说明可达。

### 6.5 公式速查（考前五分钟）

- **F 范数**：$\|A\|_F^2=\sum_{i,j}a_{ij}^2=\operatorname{tr}(A^\top A)=\sum_i\lambda_i(A^\top A)=\sum_i\sigma_i^2$。
- **主问题**：$\min_{\hat X}\|\hat X-X\|_F^2$，s.t. $\operatorname{rank}(\hat X)\le k$。
- **逐样本投影**：$\hat x=\sum_{i=1}^k(w_i^\top x)w_i$。
- **编码 / 解码**：$Z=W^\top X$，$\hat X=WW^\top X$。
- **投影矩阵**：$P=WW^\top$，$P^\top=P$，$P^2=P$，$\operatorname{tr}(P)=k$。
- **最大化目标**：$G=\operatorname{tr}(W^\top CW)$，$C=XX^\top=U\Lambda U^\top$，$G=\sum_i\lambda_i\zeta_i$。
- **上界**：$\sum_{i=1}^r\lambda_i\zeta_i\le\sum_{i=1}^k\lambda_i$；等号当 $\zeta_1=\cdots=\zeta_k=1$、$\zeta_{k+1}=\cdots=\zeta_r=0$。
- **最优字典**：$W^\star=U_k$（$XX^\top$ 前 $k$ 大特征向量）。
- **主定理**：$\hat X^\star=U_k\Sigma_kV_k^\top=\sum_{i=1}^k\sigma_i u_iv_i^\top$。
- **误差公式**：$\|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2$。
- **PCA**：$S=\frac1NX_cX_c^\top=\frac1NU\Sigma^2U^\top$；得分 $Z=U_k^\top X_c=\Sigma_kV_k^\top$；解释方差比 $\sigma_i^2/\sum_j\sigma_j^2$。
- **选 $k$**：$\eta_k=\sum_{i\le k}\sigma_i^2/\sum_{i\le r}\sigma_i^2\ge1-\varepsilon$；相对误差 $\delta$ 对应 $\eta_k\ge1-\delta^2$。

## 7. 三分钟自测

**题 1**：低秩近似中的「降维」降的到底是什么？重构样本 $\hat x_m$ 是几维？

**答案要点**：降的是样本矩阵列空间的维数（秩），把 $\operatorname{rank}(X)=r$ 压到 $\le k$；$\hat x_m$ 仍是 $d$ 维，只是落在 $k$ 维子空间内；$k$ 维的是坐标 $z_m=W^\top x_m$。

**题 2**：求 $A=\begin{pmatrix}1&2\\2&4\end{pmatrix}$ 的 Frobenius 范数，并用另外两种方法验证。

**答案要点**：$\|A\|_F=\sqrt{1+4+4+16}=5$；$A^\top A=\begin{pmatrix}5&10\\10&20\end{pmatrix}$，迹为 $25$，开方为 $5$；特征值 $25,0$，奇异值 $5,0$，平方和开方仍为 $5$。

**题 3**：设 $W^\top W=I_k$，证明 $P=WW^\top$ 满足 $P^\top=P$、$P^2=P$。

**答案要点**：$P^\top=(WW^\top)^\top=WW^\top=P$；$P^2=W(W^\top W)W^\top=WI_kW^\top=P$。注意还要说明 $P$ 是 $d\times d$，不是 $k\times k$。

**题 4**：$X=\operatorname{diag}(4,3)$，取 $k=1$，求 $\hat X^\star$、误差与能量比。

**答案要点**：奇异值 $4,3$，保留 $4$，$\hat X^\star=\operatorname{diag}(4,0)$；误差平方 $\sigma_2^2=9$，误差 $3$；能量比 $16/25=64\%$。

**题 5**：写出低秩近似的误差公式，并解释为什么它说明「奇异值衰减快就可以大幅压缩」。

**答案要点**：$\|X-\hat X^\star\|_F^2=\sum_{i=k+1}^r\sigma_i^2$，误差只由被丢弃的尾部奇异值决定；若前 $k$ 个远大于其余，尾部平方和很小，故少量主成分即可高保真。

**题 6**：PCA 为什么必须先中心化？不中心化会怎样？

**答案要点**：PCA 最大化的是投影**方差**，方差以均值为基准；不中心化时均值方向的能量会主导第一奇异向量，得到的是「均值方向」而非「波动最大的方向」。中心化后 $S=\frac1NX_cX_c^\top$，特征值才对应方差。

**题 7**：奇异值 $(5,3,1,1)$，要求保留 $90\%$ 能量，取 $k$ 为多少？若要求相对误差不超过 $5\%$，又取多少？

**答案要点**：平方和 $36$；$\eta_1=69.4\%$，$\eta_2=94.4\%$，故 $90\%$ 取 $k=2$。相对误差 $5\%$ 需 $1-\eta_k\le0.0025$，即 $\eta_k\ge99.75\%$，只能取 $k=4$。

**题 8**：最优字典 $W^\star$ 唯一吗？投影矩阵 $P$ 唯一吗？

**答案要点**：$W^\star=U_kR$（$R$ 任意 $k\times k$ 正交阵）都是最优解，特征向量还可整体变号，故 $W^\star$ 不唯一；但 $P=U_kRR^\top U_k^\top=U_kU_k^\top$ 与 $\hat X=PX$ 唯一。若 $\sigma_k>\sigma_{k+1}$，则 $\hat X^\star$ 唯一。

<!-- 关键词：低秩近似 low-rank approximation、奇异值分解 SVD singular value decomposition、Frobenius 范数 Frobenius norm、Eckart–Young–Mirsky 定理、截断 SVD truncated SVD、重构误差 reconstruction error、误差公式、主成分分析 PCA principal component analysis、目标秩 target rank、解释方差 explained variance、累计能量比 cumulative energy、投影矩阵 projection matrix、正交投影 orthogonal projection、编码解码 encode decode、字典矩阵 dictionary matrix、单位正交基 orthonormal basis、Gram–Schmidt 正交化、谱分解 spectral decomposition、特征值 eigenvalue、奇异值 singular value、矩阵的秩 matrix rank、降维 dimension reduction、流形假设 manifold hypothesis、图像压缩 image compression、高斯图像低秩分解 -->
