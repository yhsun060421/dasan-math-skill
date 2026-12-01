# 第 7 章 量子相位估计与 HHL 算法

> 适用课程：量子计算的数学基础与科学计算 ｜ 对应：量子科学的数学基础与科学计算_第7次课、第8次课 ｜ 关键词：量子相位估计、QPE、量子傅里叶变换、HHL 算法、厄米化、条件数、受控旋转、反计算、振幅放大、Grover 迭代、泊松方程、薛定谔化

## 0. 本章地图

本章把两次课合成一条完整的逻辑链。第 7 次课先用上一讲的量子傅里叶变换（quantum Fourier transform, QFT）搭出**量子相位估计（quantum phase estimation, QPE）**：给定酉算符 $U$ 与它的特征向量 $|\psi\rangle$，把特征值 $e^{2\pi i\varphi}$ 中的相位 $\varphi$ 读成寄存器里的整数 $k$。再用 QPE 当引擎，求解最经典的科学计算问题 $Ax=b$，这就是 **HHL 算法**（Harrow–Hassidim–Lloyd, PRL 2009）。第 8 次课先补上 HHL 的最后一块拼图——**振幅放大（amplitude amplification, AA）**，把成功概率从 $\kappa^{-2}$ 抬到常数；再把量子线性求解器与经典**共轭梯度法（conjugate gradient, CG）**放在同一把尺子上比较；最后把战场从线性方程组推进到微分方程，介绍**薛定谔化（Schrödingerisation）**。

知识链可以压缩成一行：**相位 → 整数 → 倒数 → 解 → 概率放大 → 复杂度比较 → 微分方程**。QPE 把“辐角”翻译成“二进制整数”；HHL 把“矩阵求逆”翻译成“对每个特征值取倒数”；反计算把“辅助信息”翻译成“零”；振幅放大把“重复实验”翻译成“旋转”；薛定谔化把“不酉的演化”翻译成“更大空间里的酉演化”。

本章的重点不是背线路符号，而是三件事。第一，QPE 的几何和为什么恰好等于 $\delta$ 函数——这是全章唯一必须独立写出的证明。第二，HHL 的每一条输入假设（厄米、可逆、可高效制备、$\varepsilon$-近似）分别买到了什么、又付出了什么。第三，条件数 $\kappa$ 如何从“最小特征值的倒数”一路长成复杂度里的 $\kappa^2$、$\kappa^3$，以及为什么高维泊松方程才可能出现量子优势。

## 1. 核心概念

### 1.1 符号约定

本章统一使用下列记号，后文不再重复解释：

- $U$：作用在 $N$ 维系统上的酉算符（unitary operator），$U^\dagger U=I$。
- $|\psi\rangle$：$U$ 的一个特征向量（eigenvector），满足 $U|\psi\rangle=e^{2\pi i\varphi}|\psi\rangle$。
- $\varphi\in[0,1)$：待估计的**相位（phase）**，无量纲实数。
- $d$：相位寄存器的量子比特数（精度位数）；$T=2^d$；$k\in\{0,1,\dots,T-1\}$ 是整数计数。
- $A\in\mathbb{C}^{N\times N}$：线性方程组的系数矩阵；$b\in\mathbb{C}^N$ 是右端项；$x=A^{-1}b$ 是真解。
- $\tilde A$：$A$ 的**厄米化（Hermitianization）**分块矩阵，见 1.5。
- $\sigma_j$：奇异值（singular value），$\sigma_j\ge0$；$\lambda_j$：特征值（eigenvalue），厄米时可负。
- $\kappa=\operatorname{cond}(A)=\sigma_{\max}/\sigma_{\min}$：条件数（condition number）。
- $\varepsilon$：解的精度目标；$\delta$：QPE 的加性相位误差。
- $C$：受控旋转里的缩放常数；$P$：测得辅助位为 $1$ 的概率；$\theta$：振幅放大中的小角度。

**符号约定的一条硬规则**：$k$ 永远是无量纲整数，$\varphi$ 永远是无量纲实数，两者只通过 $\varphi=k/T$ 相连。考试中把 $k$ 直接写进 $e^{2\pi i\varphi}$ 的位置，是最常见的失分点之一。

### 1.2 QPE 解决的是什么问题

**人话解释**：酉算符的特征值都落在单位圆上，形状是 $e^{2\pi i\varphi}$。$\varphi$ 不写在任何寄存器里，只藏在这个复数的辐角里。QPE 的工作，就是把“角度”读成“二进制整数”。

**严格定义（QPE 问题）**：给定一个 $N$ 维酉算符 $U$ 及其一个特征向量 $|\psi\rangle$，满足
$$U|\psi\rangle=e^{2\pi i\varphi}|\psi\rangle,\qquad 0\le\varphi<1,$$
目标是用多项式规模（关于 $d$ 与 $U$ 的线路复杂度）的量子线路，输出 $\varphi$ 的 $d$ 位二进制近似。

**最小例子**：取 $U=Z$（泡利 $Z$），$|\psi\rangle=|1\rangle$。因为 $Z|1\rangle=-|1\rangle=e^{i\pi}|1\rangle$，所以 $\varphi=1/2$。用一位相位寄存器（$T=2$）就足以精确表示：$k=1$，二进制为 $0.1$。

**常见误解**：QPE 并不要求预先知道 $\varphi$（否则就不必估了），它要求的是**已知特征向量**。喂进去一个叠加态，线路会线性地同时处理所有特征分量，但测量只能取回一个 $k$。这个“条件性”正是它与 HHL 的分水岭，后面会以成功概率的形式重新出现。

### 1.3 为什么 HHL 必须建立在 QPE 之上

HHL 要处理的是 $A^{-1}$，而量子计算机只会做酉演化。桥是这样搭的：若 $A$ 厄米，则 $e^{2\pi iA}$ 是酉的，且与 $A$ 共享特征向量，特征值为 $e^{2\pi i\lambda_j}$。于是“求 $A$ 的特征值”就变成“对酉算符 $e^{2\pi iA}$ 做 QPE”。这正是老师说“因为 $A$ 是厄米的，才会有 $e^{2\pi iA}$ 是一个酉矩阵”的含义。

关键差别在这里：QPE 需要你喂入特征向量，HHL 不需要。老师原话是“执行的时候，我们并不需要预先知道 $A$ 的特征向量和特征值”。HHL 把 $|b\rangle$ 写成特征基的叠加，QPE 自动把每个分量投影到对应的特征向量上，再把特征值写进寄存器。也就是说，**QPE 是“逐分量并行”的**：一次线路处理全部 $j$，代价却与 $N$ 无关（只与精度 $d$ 和 $U$ 的模拟代价有关）。

【复习推断】这就是量子线性代数的基本范式：不问“矩阵长什么样”，只问“我能不能高效模拟 $e^{iAt}$”。只要后者可行，谱信息就能被 QPE 提取。

### 1.4 问题约定：d 位二进制与 T=2^d

**约定**：设 $\varphi$ 可写成 $d$ 位二进制小数
$$\varphi=0.b_1b_2\cdots b_d=\sum_{j=1}^{d}b_j2^{-j},\qquad b_j\in\{0,1\},$$
令
$$k=b_12^{d-1}+b_22^{d-2}+\cdots+b_d2^0\in\{0,1,\dots,2^d-1\},\qquad T=2^d,$$
则 $\varphi=k/T=k/2^d$。

**最小例子**：$d=2$，$\varphi=1/4$。二进制写作 $0.01$，即 $b_1=0,b_2=1$，$k=0\cdot2+1=1$，$T=4$，验证 $k/T=1/4$。

**常见误解（量纲）**：$k$ 的取值范围是 $0\le k\le 2^d-1$，共 $2^d=T$ 个格点，格点间距是 $1/T=2^{-d}$。$\varphi$ 与 $k$ 一一对应只在这 $T$ 个格点上成立；若真实的 $\varphi$ 不在格点上，QPE 只能给近似——这就是第 3 章加性误差的来源。绝不能写 $U|\psi\rangle=e^{2\pi ik}|\psi\rangle$，因为 $e^{2\pi ik}=1$，等于什么都没说。正确写法是 $U|\psi\rangle=e^{2\pi i k/T}|\psi\rangle$。

### 1.5 线性方程组与厄米化

**问题**：给定可逆矩阵 $A\in\mathbb{C}^{N\times N}$ 与右端项 $b\in\mathbb{C}^N$，求 $x$ 满足 $Ax=b$，即 $x=A^{-1}b$。$A$ 必须可逆；若奇异，则 $A^{-1}$ 不存在，本讲不讨论（需改求最小二乘解）。

**厄米化构造**：对任意 $A\in\mathbb{C}^{N\times N}$，定义 $2N\times2N$ 分块矩阵
$$\tilde A=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}.$$
则 (i) $\tilde A^\dagger=\tilde A$，即 $\tilde A$ 厄米；(ii) 求解 $Ax=b$ 等价于求解
$$\tilde A\begin{pmatrix}x\\ 0\end{pmatrix}=\begin{pmatrix}0\\ b\end{pmatrix}.$$

**人话解释**：把 $x$ 和 $b$ 分别塞进上下两半，让 $A$ 和 $A^\dagger$ 交叉作用。上半行给出 $A^\dagger\cdot0=0$，下半行给出 $Ax=b$。

**最小例子**：$A=(3)$（一维），$b=(6)$。则 $\tilde A=\begin{pmatrix}0&A^\dagger\\A&0\end{pmatrix}=\begin{pmatrix}0&3\\3&0\end{pmatrix}$，方程 $\tilde A(x,0)^T=(0,6)^T$ 即 $(0,3x)^T=(0,6)^T$，得 $x=2$，与原方程 $3x=6$ 一致。（若取 $A=(1)$、$b=(6)$，则 $\tilde A=\begin{pmatrix}0&1\\1&0\end{pmatrix}$、$x=6$；两组数据不可混用。）

**量子代价**：经典计算机升维要存 $2N$ 个数，代价 $\operatorname{poly}(N)$；量子计算机存 $2N$ 维归一化态只需 $\lceil\log_2(2N)\rceil=\lceil\log_2N\rceil+1$ 个量子比特，只多一个 qubit。这就是“量子存储指数压缩”的直接后果，也是 HHL 能做到对数复杂度的前提。

### 1.6 条件数

**严格定义**：设 $A$ 可逆，
$$\operatorname{cond}(A)=\|A\|\cdot\|A^{-1}\|=\frac{\sigma_{\max}(A)}{\sigma_{\min}(A)},$$
其中 $\|\cdot\|$ 取谱范数（诱导 $2$-范数）。若 $A$ 厄米，则 $\sigma_j=|\lambda_j|$，故
$$\operatorname{cond}(A)=\frac{|\lambda_{\max}|}{|\lambda_{\min}|};$$
若进一步 $A$ 正定，绝对值可以去掉，$\operatorname{cond}(A)=\lambda_{\max}/\lambda_{\min}$。

**人话解释**：条件数衡量“右端项的小扰动会被放大多少倍”。$\kappa=1$ 是完美良态（如正交矩阵、数量矩阵）；$\kappa=10^{4}$ 意味着解可能丢掉四位有效数字。

**最小例子**：$A=\operatorname{diag}(1,10^{-4})$，则 $\kappa=10^4$，$A^{-1}=\operatorname{diag}(1,10^4)$。

**关键性质**：$\operatorname{cond}(\tilde A)=\operatorname{cond}(A)$。因为 $\tilde A$ 的谱是 $\{\pm\sigma_1,\dots,\pm\sigma_N\}$，最大与最小绝对值之比仍是 $\sigma_{\max}/\sigma_{\min}$。所以厄米化不改变问题的病态程度，也不改变算法复杂度的量级——“不失一般性”四个字才站得住。

### 1.7 HHL 的输入假设：态制备

HHL 的输入不是一张 $N\times N$ 的数表，而是一个“能制备 $|b\rangle$ 的黑箱”。完整假设有三条：

- **(H1) 厄米性**：$A=A^\dagger$（由厄米化引理，不失一般性）。
- **(H2) 可逆性**：$A$ 可逆，即所有 $\lambda_j\ne0$。
- **(H3) 态制备（state preparation）**：存在已知量子线路 $U_b$，使 $U_b|0\rangle=|b\rangle$，且 $U_b$ 的规模是 $\operatorname{poly}(\log N)$。满足此条时称 $|b\rangle$ **可高效制备**。

**为什么 (H3) 最容易被攻击**：任意 $N$ 维向量要 $N$ 个实数才能描述，一般需要 $\Omega(N)$ 个门才能写成量子态；只有具备特殊结构（稀疏、低秩、张量积形式等）的 $b$ 才能用 $\operatorname{poly}(\log N)$ 个门制备。HHL 的“指数加速”是相对于 $N$ 的，但态制备本身可能吃掉这个加速。

**常见误解**：不能说“HHL 比经典算法快指数级”就完事。准确表述是：在 $A$ 稀疏、$e^{iAt}$（或 $e^{2\pi iA}$）可高效模拟、$|b\rangle$ 可高效制备、且只需 $\varepsilon$ 精度输出的前提下，HHL 的复杂度对 $N$ 是对数级的。少任何一个前提，加速都可能消失。

### 1.8 ε-近似解与 ℓ2 范数

量子态必须归一化，所以 HHL 的“解”只能是方向，不能是模长。记真解归一化后的量子态为
$$|x\rangle=\frac{A^{-1}b}{\|A^{-1}b\|}.$$
算法输出一个量子态 $|\hat x\rangle$，使
$$\big\||\hat x\rangle-|x\rangle\big\|_2\le\varepsilon,$$
其中 $\ell_2$ 范数为 $\|v\|_2=\sqrt{\sum_{i=1}^{N}|v_i|^2}$。

**为什么用 $\ell_2$**：量子力学里态矢量的自然内积是 $\ell_2$ 的（$\langle\psi|\phi\rangle=\sum_i\bar\psi_i\phi_i$），而保真度（fidelity）与 $\ell_2$ 距离直接挂钩：
$$1-|\langle\hat x|x\rangle|\le\big\||\hat x\rangle-|x\rangle\big\|_2\le\sqrt{2(1-|\langle\hat x|x\rangle|)}.$$
所以 $\ell_2$ 误差 $\varepsilon$ 等价于“保真度至少 $1-\varepsilon^2$”，这是量子信息里唯一有操作意义的误差度量。

**尺度不可观测**：对任意 $c>0$，$c|x\rangle$ 与 $|x\rangle$ 描述同一个物理态。因此任何量子算法都不可能输出 $\|A^{-1}b\|$ 的精确值；能输出的只有 $|x\rangle$ 的方向，以及形如 $\langle x|M|x\rangle$ 的比值型量。

### 1.9 HHL 输出态与成败子空间

HHL 线路跑完后，把相位寄存器与其余辅助寄存器省略掉（它们只是“寄存相位”，不影响成败结构），输出态可以写成两项之和：
$$|\psi\rangle=U_{\text{HHL}}|0\rangle|b\rangle=\sqrt{P}\,|1\rangle|\chi\rangle+\sqrt{1-P}\,|0\rangle|f_{\text{fail}}\rangle,$$
其中 $P$ 是测量辅助位得到 $1$ 的概率，$|\chi\rangle$ 正比于 $A^{-1}b$，是“好”分量；第二项是一切“没算对”的分量。记
$$|g\rangle=|1\rangle|\chi\rangle,\qquad |f\rangle=|0\rangle|f_{\text{fail}}\rangle.$$
由于 $|1\rangle$ 与 $|0\rangle$ 正交，而其余寄存器上的内积再乘上去仍然是零，所以
$$\langle g|f\rangle=\langle1|0\rangle\langle\chi|f_{\text{fail}}\rangle=0.$$
**人话解释**：好坏两个分支是垂直的，整个算法其实只在一个二维平面里转。这正是振幅放大能写得像平面几何一样干净的原因。

### 1.10 从量子比特到薛定谔方程：薛定谔化的动机

HHL 只能解 $Ax=b$ 这种“定常态”问题，而科学计算里更多的是微分方程。要把微分方程搬上量子计算机，先得看清量子计算机到底会算什么。答案只有一句话：**它会算酉演化，而酉演化由薛定谔方程生成**。

量子计算的三段式是：输入不是一个确定的比特串，而是一个模长为 $1$ 的复向量 $|\psi\rangle=\sum_j c_j|j\rangle$；中间不是加减乘除，而是一个酉矩阵作用在 $|\psi\rangle$ 上；输出不是直接读出向量，而是测量，按概率得到一个经典结果。$n$ 个 qubit 做张量积给出 $2^n$ 个基态，这就是“$n$ 个 qubit 表示 $2^n$ 个比特信息量”的来源，但容量不等于可读性：一次测量只能给出一个 $n$ 位结果。

问题在于，热传导方程 $\partial_tu=\Delta u$ 能写成 $du/dt=Au$，但这里的 $A=\Delta$ 不是 $i$ 乘厄米矩阵，$e^{At}$ 不是酉的，范数会衰减（扩散方程、Fokker–Planck 同理）。**注意纯对流方程 $\partial_tu+a\partial_xu=0$ 不算这一类**：在周期或无界边界下 $A=-a\partial_x$ 满足 $A^\dagger=-A$，$e^{At}$ 是酉的、$\ell_2$ 范数守恒，解只是平移；只有含扩散项、耗散边界或变系数时生成元才非反厄米。量子计算机不能直接模拟“范数不守恒”的演化。薛定谔化要做的，就是构造一个更大的薛定谔型方程，把原方程的解 $u$ 藏进去，再从大系统的解里恢复出来。

## 2. 定理、公式与适用条件

### 2.1 线路结构与受控酉算符

QPE 线路由四个部件串联：

1. 第一寄存器（$d$ 位）初态 $|0^d\rangle$，作用 $H^{\otimes d}$；
2. 第二寄存器（系统）初态 $|\psi\rangle$；
3. 受控 $U$ 系列门；
4. 对第一寄存器作用 $\mathrm{QFT}^\dagger$，最后测量。

受控运算的块对角形式为
$$U_c=\sum_{k=0}^{T-1}|k\rangle\langle k|\otimes U^k.$$
**为什么可以这样写**：设第一寄存器处于计算基态 $|k\rangle$，$k$ 的二进制是各控制位的取值。规则是“当且仅当第 $j$ 个控制位为 $1$ 时对目标作用 $U^{2^j}$”，而
$$U^k=U^{b_12^{d-1}+b_22^{d-2}+\cdots+b_d2^0}=U^{b_12^{d-1}}U^{b_22^{d-2}}\cdots U^{b_d2^0}.$$
所以只要对第 $j$ 位放置一个受控 $U^{2^j}$，串联起来就自动实现了受控 $U^k$。这就是黑板右上角那个式子的来历。

**适用边界**：$U$ 必须是酉的；$U^{2^j}$ 必须能高效实现（通常靠重复平方或 Hamiltonian 模拟）。$k=0$ 时 $U^0=I$，对应什么都不做。

【课堂强调】画量子线路时门必须用方框圈起来。老师原话是“我们之所以叫它门，就是因为我们把它给框起来了”。框是“在时间轴上占据一段、不可交换”的记号，不画框无法区分“同时作用”与“先后作用”，作业里会扣分。

### 2.2 三步态演化：从均匀叠加到相位叠加

把线路拆成三个时刻的态，记为 $|\psi_1\rangle,|\psi_2\rangle,|\psi_3\rangle$。

**第一步：Hadamard 均匀化。** 初态 $|0^d\rangle|\psi\rangle$，对每一位作用 $H$，利用 $H|0\rangle=\frac{1}{\sqrt2}(|0\rangle+|1\rangle)$：
$$|\psi_1\rangle=H^{\otimes d}|0^d\rangle\otimes|\psi\rangle=\frac{1}{2^{d/2}}\sum_{b_1,\dots,b_d\in\{0,1\}}|b_1\cdots b_d\rangle|\psi\rangle=\frac{1}{\sqrt T}\sum_{k=0}^{T-1}|k\rangle|\psi\rangle.$$
这里用到 $2^{d/2}=\sqrt T$。

**第二步：受控 $U$ 把特征值写成相位。** 对 $|\psi_1\rangle$ 作用受控 $U$。因为 $U|k\rangle|\psi\rangle=|k\rangle\otimes U^k|\psi\rangle$，而 $|\psi\rangle$ 是 $U$ 的特征向量，$U^k|\psi\rangle=e^{2\pi i\varphi k}|\psi\rangle$，所以
$$|\psi_2\rangle=\frac{1}{\sqrt T}\sum_{k=0}^{T-1}|k\rangle\otimes U^k|\psi\rangle=\frac{1}{\sqrt T}\sum_{k=0}^{T-1}e^{2\pi i\varphi k}|k\rangle|\psi\rangle.$$
这一步是整个算法的心脏：**特征值被打包进了计算基 $|k\rangle$ 的相位里**。此时若直接测量第一寄存器，得到每个 $k$ 的概率都是 $1/T$，与 $\varphi$ 完全无关——相位信息在概率上“看不见”。所以必须再走一步。

**第三步：逆 QFT 把相位“聚焦”。** 回忆
$$\mathrm{QFT}|k\rangle=\frac{1}{\sqrt T}\sum_{j=0}^{T-1}e^{2\pi ijk/T}|j\rangle,\qquad \mathrm{QFT}^\dagger|k\rangle=\frac{1}{\sqrt T}\sum_{j=0}^{T-1}e^{-2\pi ijk/T}|j\rangle.$$
对 $|\psi_2\rangle$ 的第一寄存器作用 $\mathrm{QFT}^\dagger$：
$$|\psi_3\rangle=\frac{1}{T}\sum_{j=0}^{T-1}\left(\sum_{k=0}^{T-1}e^{2\pi ik(\varphi-j/T)}\right)|j\rangle\otimes|\psi\rangle.$$
括号里是等比级数，公比 $q=e^{2\pi i(\varphi-j/T)}$：
$$S_j=\sum_{k=0}^{T-1}q^k=\begin{cases}T,&q=1,\\ \dfrac{1-q^T}{1-q},&q\ne1.\end{cases}$$
由假设 $\varphi=k_0/T$，当且仅当 $j=k_0$ 时 $q=1$；当 $j\ne k_0$ 时 $q\ne1$，且
$$q^T=e^{2\pi i(\varphi T-j)}=e^{2\pi i(k_0-j)}=1,$$
故分子 $1-q^T=0$，$S_j=0$。所以
$$|\psi_3\rangle=|k_0\rangle\otimes|\psi\rangle.$$
第一个寄存器恰好坍缩到 $|k_0\rangle$。

**几何直观**：$\mathrm{QFT}$ 把整数 $k$ 变成相位，QPE 就是把这个过程倒过来。相位 $2\pi\varphi k$ 随 $k$ 线性增长；逆 QFT 做的是“对线性相位求离散傅里叶变换”，而线性相位的谱是一条 $\delta$ 线——这就是干涉的数学本质。

### 2.3 QPE 精确版本与几何和

**定理（QPE 精确版本）**：设 $U$ 为酉算符，$|\psi\rangle$ 为其特征向量，$U|\psi\rangle=e^{2\pi i\varphi}|\psi\rangle$，且 $\varphi=k_0/2^d$ 可被 $d$ 位二进制精确表示。则在初态 $|0^d\rangle|\psi\rangle$ 上执行 QPE 线路，测量第一寄存器，以概率 $1$ 得到 $k_0$，从而
$$\varphi=\frac{k_0}{2^d}.$$

**条件**：$U$ 酉；$|\psi\rangle$ 精确已知；$\varphi$ 精确落在 $2^{-d}$ 网格上。
**结论**：单次测量必然得到正确整数。
**适用边界**：真实问题中 $\varphi$ 几乎从不落在网格上，定理退化为 2.4 的加性误差版本。

**证明的唯一实质步骤**就是上面的几何和：$S_j=T\delta_{j,k_0}$。必须能独立写出，包括 $q=1$ 与 $q\ne1$ 的分支、以及 $q^T=e^{2\pi i(k_0-j)}=1$ 这一步。

### 2.4 加性误差、成功概率与查询复杂度

**定理（QPE 加性误差版本）**：设 $U|\psi\rangle=e^{2\pi i\varphi}|\psi\rangle$，$\varphi\in[0,1)$ 任意。用 $d$ 位精度的 QPE 得到估计 $\tilde\varphi=\tilde k/2^d$，则对任意 $\varepsilon>0$，只要
$$d=O\!\left(\log\frac1\varepsilon\right),$$
就有
$$\Pr\left[|\tilde\varphi-\varphi|\le\varepsilon\right]\ge\frac23,$$
即以常数级成功概率获得加性误差 $\varepsilon$ 以内的相位估计。若要把成功概率提到 $1-\delta$，独立重复 $O(\log\frac1\delta)$ 次并取多数即可。

**“加性误差”的含义**：$|\tilde\varphi-\varphi|\le\varepsilon$，而不是相对误差 $|\tilde\varphi-\varphi|\le\varepsilon|\varphi|$。加性误差对 $\varphi$ 很小时更宽松，这是 QPE 的固有性质：格点间距 $2^{-d}$ 是绝对的，靠近 $0$ 的相位反而更容易估准。

**为什么不是“以概率 1”**：若 $\varphi$ 不是 $k/T$，则 $q^T=e^{2\pi i(\varphi T-j)}\ne1$，分子不为零，概率会“泄漏”到相邻的 $j$ 上。泄漏集中在离 $\varphi T$ 最近的整数附近，形成一个宽度约 $1$ 的峰（Dirichlet 核的典型形状）。这不是错误，而是测不准的数学表现。

**命题（QPE 的查询次数）**：用 $d$ 位精度实现 QPE，需要对受控 $U^{2^j}$（$j=0,1,\dots,d-1$）各调用一次。若把一次受控 $U^{2^j}$ 计为 $2^j$ 次 $U$ 的调用，则总调用次数为
$$N_U=\sum_{j=0}^{d-1}2^j=2^d-1=T-1.$$
由 $d=O(\log\frac1\varepsilon)$ 得 $T=O(1/\varepsilon)$，故
$$N_U=O\!\left(\frac1\varepsilon\right).$$

**为什么受控 $U^{2^j}$ 要算 $2^j$ 次**：$U^{2^j}$ 本身不是基本门，它要么由 $2^j$ 次 $U$ 串联实现（直接模拟），要么通过 Hamiltonian 模拟实现，但代价下界仍是 $2^j$。所以 QPE 的总代价被最大的那一项 $2^{d-1}\approx T/2$ 主导，是一个几何级数求和。

【复习推断】更精细的分析给出 $O(\frac1\varepsilon\log\frac1\varepsilon)$：要让泄漏概率降到 $\varepsilon$ 以下，除 $d$ 位之外还需额外的 $\log\frac1\varepsilon$ 因子做振幅放大或重复。本讲统一用粗粒度记法 $O(1/\varepsilon)$。

### 2.5 Ã 的特征值与条件数不变量

**引理（厄米化）**：对任意 $A\in\mathbb{C}^{N\times N}$，$\tilde A=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}$ 满足 (i) $\tilde A^\dagger=\tilde A$；(ii) $Ax=b\iff\tilde A(x;0)=(0;b)$。

**证明**：(i) 按分块转置，
$$\tilde A^\dagger=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}^\dagger=\begin{pmatrix}0^\dagger&A^\dagger\\ (A^\dagger)^\dagger&0^\dagger\end{pmatrix}=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}=\tilde A.$$
(ii) 按分块乘法，
$$\tilde A\begin{pmatrix}x\\0\end{pmatrix}=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}\begin{pmatrix}x\\0\end{pmatrix}=\begin{pmatrix}A^\dagger\cdot0\\ Ax+0\cdot0\end{pmatrix}=\begin{pmatrix}0\\ Ax\end{pmatrix},$$
故 $\tilde A(x;0)=(0;b)\iff Ax=b$。$\square$

**奇异值分解回顾**：任意 $A\in\mathbb{C}^{N\times N}$ 有 $A=U\Sigma V^\dagger$，其中 $U,V$ 酉，$\Sigma=\operatorname{diag}(\sigma_1,\dots,\sigma_N)$，$\sigma_j\ge0$。按列写成向量形式：设 $u_j,v_j$ 分别为 $U,V$ 的第 $j$ 列，则
$$A=\sum_{j=1}^{N}\sigma_ju_jv_j^\dagger\iff Av_j=\sigma_ju_j,\qquad A^\dagger u_j=\sigma_jv_j.$$

**定理（$\tilde A$ 的谱）**：
$$\operatorname{spec}(\tilde A)=\{\pm\sigma_1,\pm\sigma_2,\dots,\pm\sigma_N\}.$$

**证明（三行）**：取候选特征向量 $(v_j;\pm u_j)^T$，直接作用：
$$\tilde A\begin{pmatrix}v_j\\ \pm u_j\end{pmatrix}=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}\begin{pmatrix}v_j\\ \pm u_j\end{pmatrix}=\begin{pmatrix}\pm A^\dagger u_j\\ Av_j\end{pmatrix}=\begin{pmatrix}\pm\sigma_jv_j\\ \sigma_ju_j\end{pmatrix}=\pm\sigma_j\begin{pmatrix}v_j\\ \pm u_j\end{pmatrix}.$$
所以 $\pm\sigma_j$ 都是 $\tilde A$ 的特征值，共 $2N$ 个（计重数），恰好填满 $2N$ 维空间。$\square$

**推论**：$\operatorname{cond}(\tilde A)=\operatorname{cond}(A)$。厄米化不改变条件数。

**常见误解（特征值 ≠ 奇异值）**：对一般方阵，特征值可以是复数、可以为负；奇异值一定是非负实数。只有 $A$ 厄米且半正定时二者才重合。老师说“现在 $A$ 是厄米的，特征值没有什么区别”，准确含义是“厄米矩阵的特征值的绝对值就是奇异值”，而不是“特征值等于奇异值”。

### 2.6 谱分解：特征值范围与整体缩放

**定理（厄米矩阵的谱定理）**：设 $A=A^\dagger\in\mathbb{C}^{N\times N}$，则存在一组标准正交基 $\{|v_j\rangle\}_{j=1}^{N}$ 与实数 $\lambda_j$，使得
$$A=\sum_{j=1}^{N}\lambda_j|v_j\rangle\langle v_j|,\qquad \langle v_i|v_j\rangle=\delta_{ij},\qquad \sum_{j=1}^{N}|v_j\rangle\langle v_j|=I.$$
从而对任意多项式 $p$，
$$p(A)=\sum_{j=1}^{N}p(\lambda_j)|v_j\rangle\langle v_j|.$$
特别地取 $p(t)=1/t$，得
$$A^{-1}=\sum_{j=1}^{N}\frac{1}{\lambda_j}|v_j\rangle\langle v_j|.$$
这就是“**求逆 = 对每个特征值取倒数**”的严格含义。

**为什么可以假设 $0<\lambda_j\le1$**：设 $A$ 的特征值为 $\lambda_j$，记 $\lambda_{\max}=\max_j|\lambda_j|$，令 $\hat A=A/\lambda_{\max}$。则
$$\hat Ax=b\iff Ax=\lambda_{\max}b.$$
解 $\hat x$ 得到的是原方程在右端项为 $\lambda_{\max}b$ 时的解；由线性性，原解 $x$ 与它只差一个已知常数。由于 HHL 只输出归一化的方向 $|x\rangle$，这个常数被自动吸收，不影响结果。

**为什么还要收紧到 $\lambda_j\le1/2$**：相位 $\varphi_j=\lambda_j$ 必须严格小于 $1$，否则 $\lambda_j=1$ 会绕回到 $0$；同时受控旋转里要算 $\arcsin(C/\lambda_j)$，定义域要求 $C\le\lambda_j$。取 $\lambda_j\le1/2$ 给这两件事都留出了余量。再缩放一次 $A\to A/2$ 即可，同样不影响解的方向。

**不要求正定的说明**：要求 $\lambda_j>0$ 只是为了让 $1/\lambda_j$ 不变号、推导简洁。若 $A$ 只是厄米而含负特征值，则倒数会变号，算法需要额外一个符号寄存器（用受控 $Z$ 或相位翻转实现）。老师说“真正的 HHL 算法其实是不依赖于 $\lambda_j>0$ 的”，正定只是为了本讲推导方便。

### 2.7 谱分解：展开系数与倒数的出现

由 $\{|v_j\rangle\}$ 是完备正交基，把 $|b\rangle$ 展开：
$$|b\rangle=\sum_{j=1}^{N}\beta_j|v_j\rangle,\qquad \beta_j=\langle v_j|b\rangle,\qquad \sum_j|\beta_j|^2=\|b\|^2=1.$$
这一步在算法里是“免费”的：你不需要事先算出 $\beta_j$，QPE 会把 $|b\rangle$ 自动投影到各特征向量上。

现在作用 $A^{-1}$：
$$A^{-1}|b\rangle=A^{-1}\sum_j\beta_j|v_j\rangle=\sum_j\beta_jA^{-1}|v_j\rangle=\sum_j\beta_j\cdot\frac{1}{\lambda_j}|v_j\rangle.$$
归一化后
$$|x\rangle=\frac{A^{-1}|b\rangle}{\|A^{-1}b\|}=\frac{1}{\mathcal N}\sum_{j=1}^{N}\frac{\beta_j}{\lambda_j}|v_j\rangle,\qquad \mathcal N=\sqrt{\sum_j\frac{|\beta_j|^2}{\lambda_j^2}}.$$
这个式子把 HHL 的目标彻底暴露了：只需要在特征基下把每个 $\beta_j$ 乘以 $1/\lambda_j$。所有量子线路的设计，都是为这一个标量乘法服务。

**几何后果**：小特征值对应的分量被 $1/\lambda_j$ 显著放大，最大放大倍数是 $1/\lambda_{\min}=\kappa$。这就是条件数 $\kappa$ 进入复杂度的几何原因：$\lambda_{\min}$ 越小，柱子越高，误差也被放大得越厉害。

### 2.8 受控旋转与常数 C 的选取

**引理（旋转是可实现的）**：设 $C\le\lambda_{\min}$。则对每个计算基态 $|\lambda_j\rangle$，存在只依赖 $\lambda_j$ 的实角度 $\theta_j=\arcsin(C/\lambda_j)\in(0,\pi/2]$，使受控 $R_y(2\theta_j)$ 实现
$$|\lambda_j\rangle|0\rangle_a\longmapsto|\lambda_j\rangle\left(\sqrt{1-\frac{C^2}{\lambda_j^2}}|0\rangle_a+\frac{C}{\lambda_j}|1\rangle_a\right).$$
若 $\lambda_j$ 以 $d$ 位二进制给出，则该受控旋转可由 $O(d)$ 个基本门实现。

**证明思路**：$R_y(2\theta)=\begin{pmatrix}\cos\theta&-\sin\theta\\ \sin\theta&\cos\theta\end{pmatrix}$ 作用在 $|0\rangle$ 上得 $\cos\theta|0\rangle+\sin\theta|1\rangle$。取 $\cos\theta=\sqrt{1-C^2/\lambda_j^2}$、$\sin\theta=C/\lambda_j$ 即得。$C\le\lambda_j$ 保证根号内非负、角度为实数。

**为什么 $C\le\lambda_{\min}$**：两层原因。第一，可行性：$\sqrt{1-C^2/\lambda_j^2}$ 必须为实数，故 $C\le\lambda_j$ 对所有 $j$ 成立，即 $C\le\lambda_{\min}$。第二，最优性：成功概率
$$P(1)=C^2\|A^{-1}b\|^2$$
随 $C$ 单调递增，故应取到上界 $C=\lambda_{\min}$。取 $\lambda_{\max}=1$ 的归一化，则 $C=\lambda_{\min}=1/\kappa$，最坏情况下 $P(1)\ge\kappa^{-2}$。

**常见误解**：把 $C$ 取得比 $\lambda_{\min}$ 大，会让 $\sqrt{1-C^2/\lambda_j^2}$ 变成虚数，线路不可实现；取小了虽然合法，但成功概率白白降低。

### 2.9 反计算与 HHL 主定理

**第三步（逆 QPE 与反计算）**：对 $|\Psi_2\rangle$ 的第一个寄存器作用 $\mathrm{QPE}^\dagger$。因为 QPE 把 $|0^d\rangle|v_j\rangle\mapsto|\lambda_j\rangle|v_j\rangle$，其逆把 $|\lambda_j\rangle|v_j\rangle\mapsto|0^d\rangle|v_j\rangle$，所以
$$|\Psi_3\rangle=|0^d\rangle_R\otimes\sum_{j=1}^{N}\beta_j\left(\sqrt{1-\frac{C^2}{\lambda_j^2}}|0\rangle_a+\frac{C}{\lambda_j}|1\rangle_a\right)|v_j\rangle_S.$$
寄存器 $R$ 回到全零，与其余部分解除纠缠（张量积分离）。

**为什么必须做反计算**：在 ① 之后，$|\lambda_j\rangle$ 与 $|v_j\rangle$ 已经绑定；② 之后辅助位也加入纠缠。只有 ③ 把 $R$ 复位为 $|0^d\rangle$ 后，张量积才“分离”，辅助位与系统位才成为独立的两个子系统。若省略，$R$ 与系统纠缠，系统的约化密度矩阵是混合态，测辅助位后得不到纯态 $|x\rangle$。老师原话：“反计算的目的就是要把这个地方零给释放出来……要不然你把 $\lambda_j$ 放在这里，搅和在一块的话，你是得不到的。”

**定理（HHL 主定理）**：设 $A$ 厄米、正定、可逆，$0<\lambda_j\le1/2$，$|b\rangle$ 可高效制备。则 HHL 线路在辅助位测得 $1$ 时，系统寄存器处于
$$|x\rangle=\frac{A^{-1}b}{\|A^{-1}b\|},$$
成功概率
$$P(1)=C^2\|A^{-1}b\|^2\ge C^2=\lambda_{\min}^2=\kappa^{-2}\quad(\text{取 }C=\lambda_{\min},\ \lambda_{\max}=1).$$
中间一步用了 $\|A^{-1}b\|\ge\|b\|/\lambda_{\max}=1$。

**证明**：测量辅助位 $1$，由玻恩规则，概率等于 $|1\rangle_a$ 分支的模长平方：
$$P(1)=\left\|\sum_j\beta_j\frac{C}{\lambda_j}|v_j\rangle\right\|^2=C^2\sum_j\frac{|\beta_j|^2}{\lambda_j^2}=C^2\|A^{-1}b\|^2.$$
给定测得 $1$，系统寄存器的条件态为
$$\frac{1}{\sqrt{P(1)}}\sum_j\beta_j\frac{C}{\lambda_j}|v_j\rangle=\frac{1}{\|A^{-1}b\|}\sum_j\frac{\beta_j}{\lambda_j}|v_j\rangle=|x\rangle.$$
故“测到 $1$”这个后选择（post-selection）恰好制备出归一化的解。$\square$

### 2.10 二维不变子空间与几何表示

定义 $|g\rangle=|1\rangle|\chi\rangle$，$|f\rangle=|0\rangle|f_{\text{fail}}\rangle$。由 1.9，$\langle g|f\rangle=0$，于是 $|\psi\rangle$ 落在 $\{|g\rangle,|f\rangle\}$ 张成的二维平面里。令
$$\sin\theta=\sqrt P,\qquad \cos\theta=\sqrt{1-P},\qquad 0\le\theta\le\frac{\pi}{2},$$
就有
$$|\psi\rangle=\sin\theta|g\rangle+\cos\theta|f\rangle.$$
这里 $\theta$ 是 $|\psi\rangle$ 与失败方向 $|f\rangle$ 的夹角。当 $P$ 很小时，$\theta\approx\sqrt P$，是一个很小的角。整个振幅放大算法，就是在这个二维平面里把 $|\psi\rangle$ 一步步转向 $|g\rangle$。

**为什么 $P$ 会小到 $\kappa^{-2}$**：设 $A$ 的特征分解为 $A=\sum_j\lambda_j|v_j\rangle\langle v_j|$，并已归一化使 $1/\kappa\le|\lambda_j|\le1$。把 $|b\rangle=\sum_j\beta_j|v_j\rangle$ 代入，HHL 的受控旋转把辅助比特转过 $2\arcsin(C/\lambda_j)$，其中 $C=\Theta(1/\kappa)$ 是为了让旋转角不超过 $\pi/2$ 而取的。于是第 $j$ 个特征分量贡献的成功振幅是 $C/\lambda_j$，
$$P=\sum_j|\beta_j|^2\frac{C^2}{\lambda_j^2}.$$
若 $|\lambda_j|$ 都接近 $1$，则 $C/\lambda_j\approx C=\Theta(1/\kappa)$，故 $P=\Theta(\kappa^{-2})$；若 $|\lambda_j|$ 接近 $1/\kappa$，则 $C/\lambda_j\approx1$，这一分量的成功概率反而接近 $1$。因此 $\kappa^{-2}$ 是最坏情形下的量级，也是复杂度分析必须按它来估的量级。

### 2.11 Grover 迭代：两次反射合成一次旋转

振幅放大的全部机关，是把 Grover 迭代拆成两次镜面反射：一次关于成功方向 $|g\rangle$，一次关于当前态 $|\psi\rangle$。两次反射的乘积不是反射，而是一个旋转；旋转角恰好是 $2\theta$。

**第一次反射**：只给成功分支加一个负号。在 $\{|g\rangle,|f\rangle\}$ 基底里应为
$$R_{\text{good}}=I-2|g\rangle\langle g|=\begin{pmatrix}-1&0\\ 0&1\end{pmatrix}.$$
它由辅助比特上的 $Z$ 实现：$Z|1\rangle=-|1\rangle$，$Z|0\rangle=|0\rangle$。因为 $|g\rangle=|1\rangle|\chi\rangle$、$|f\rangle=|0\rangle|f_{\text{fail}}\rangle$，所以 $Z\otimes I$ 正好把 $|g\rangle$ 变号、把 $|f\rangle$ 保持不变。这是整个算法里最便宜的一步，只需要一个 $Z$ 门。

**第二次反射**：以 $|\psi\rangle$ 为轴做镜面反射，即
$$R_f=2|\psi\rangle\langle\psi|-I.$$
它保持 $|\psi\rangle$ 不变，把与 $|\psi\rangle$ 正交的分量变号。问题是 $|\psi\rangle$ 不是某个基态，怎么实现“关于 $|\psi\rangle$ 的反射”？答案是先把 $|\psi\rangle$ 旋转到 $|0^m\rangle$，在计算基上做反射 $2|0^m\rangle\langle0^m|-I$，再转回来：
$$R_f=U_\psi\left(2|0^m\rangle\langle0^m|-I\right)U_\psi^\dagger,\qquad U_\psi|0^m\rangle=|\psi\rangle.$$
这里 $U_\psi$ 正是制备 HHL 输出态的电路 $U_{\text{HHL}}$。所以一次 Grover 迭代的真实开销是：一次正向 HHL、一次逆向 HHL，共两次 HHL；而每次 HHL 内部要跑正向 QPE 与逆 QPE（$\mathrm{QPE}^\dagger$）各一次，即 2 次相位估计调用，于是一次迭代对应 4 次相位估计调用。这个“2 次 HHL、4 次 QPE”的账，算总复杂度时还要再用一次。

**旋转矩阵**：在 $\{|g\rangle,|f\rangle\}$ 基底里，$|\psi\rangle=(\sin\theta,\cos\theta)^T$，于是
$$R_f=2|\psi\rangle\langle\psi|-I=\begin{pmatrix}2\sin^2\theta-1&2\sin\theta\cos\theta\\ 2\sin\theta\cos\theta&2\cos^2\theta-1\end{pmatrix}=\begin{pmatrix}-\cos2\theta&\sin2\theta\\ \sin2\theta&\cos2\theta\end{pmatrix}.$$
再左乘 $R_{\text{good}}=\operatorname{diag}(-1,1)$：
$$R_fR_{\text{good}}=\begin{pmatrix}\cos2\theta&\sin2\theta\\ -\sin2\theta&\cos2\theta\end{pmatrix}.$$
Grover 算子取
$$G=-R_fR_{\text{good}}=\begin{pmatrix}-\cos2\theta&-\sin2\theta\\ \sin2\theta&-\cos2\theta\end{pmatrix}.$$
前面的整体负号是全局相位，不影响测量概率。

**闭合形式**：把 $G$ 作用在 $|\psi\rangle$ 上：
$$G|\psi\rangle=\begin{pmatrix}-\cos2\theta\sin\theta-\sin2\theta\cos\theta\\ \sin2\theta\sin\theta-\cos2\theta\cos\theta\end{pmatrix}=\begin{pmatrix}-\sin3\theta\\ -\cos3\theta\end{pmatrix}\sim\sin3\theta|g\rangle+\cos3\theta|f\rangle.$$
一次迭代把角度从 $\theta$ 推到 $3\theta$，净旋转 $2\theta$。归纳得 $k$ 次迭代后
$$G^k|\psi\rangle=(-1)^k\left[\sin((2k+1)\theta)|g\rangle+\cos((2k+1)\theta)|f\rangle\right].$$

**迭代次数**：要让成功概率接近 $1$，只需 $(2k+1)\theta\approx\pi/2$，即
$$k\approx\frac{\pi}{4\theta}-\frac12.$$
当 $P$ 很小时 $\theta\approx\sin\theta=\sqrt P$，故
$$k=O\!\left(\frac{1}{\sqrt P}\right).$$
取 $P=\Theta(\kappa^{-2})$，得 $k=O(\kappa)$。这正是“少了一个条件数”的来源：直接测量要 $O(1/P)=O(\kappa^2)$ 次，振幅放大只要 $O(1/\sqrt P)=O(\kappa)$ 次。

### 2.12 特征值误差到解向量误差的传播

**引理**：设 QPE 给出的特征值估计满足 $|\tilde\lambda_j-\lambda_j|\le\delta$，且 $\delta\le\frac12\lambda_{\min}$。则相应的归一化解满足
$$\frac{\big\||\hat x\rangle-|x\rangle\big\|}{\|x\|}\le2\kappa\delta.$$

**证明（分步板书）**：
第一步，单个分量的倒数误差：
$$\left|\frac{1}{\tilde\lambda_j}-\frac{1}{\lambda_j}\right|=\frac{|\lambda_j-\tilde\lambda_j|}{|\tilde\lambda_j\lambda_j|}\le\frac{\delta}{\lambda_j(\lambda_j-\delta)}\le\frac{2\delta}{\lambda_j^2},$$
最后一步用了 $\lambda_j-\delta\ge\lambda_j/2$（由 $\delta\le\lambda_{\min}/2\le\lambda_j/2$）。

第二步，未归一化的差的范数：
$$\left\|\sum_j\beta_j\left(\frac{1}{\tilde\lambda_j}-\frac{1}{\lambda_j}\right)|v_j\rangle\right\|\le2\delta\left(\sum_j\frac{|\beta_j|^2}{\lambda_j^4}\right)^{1/2}\le\frac{2\delta}{\lambda_{\min}}\left(\sum_j\frac{|\beta_j|^2}{\lambda_j^2}\right)^{1/2}=\frac{2\delta}{\lambda_{\min}}\|A^{-1}b\|.$$
第三步，两边都除以 $\|A^{-1}b\|$（归一化），并注意 $\lambda_{\min}=1/\kappa$（在 $\lambda_{\max}=1$ 的归一化下），即得 $2\kappa\delta$。$\square$

**推论（单次 HHL 的代价）**：要让相对误差 $\le\varepsilon$，需
$$\delta\le\frac{\varepsilon}{2\kappa}.$$
而 QPE 的加性误差为 $\delta$ 时需要 $O(1/\delta)$ 次 $U$，每次 $U=e^{2\pi iA}$ 又要调用 $A$ 一次。故单次 HHL 的查询复杂度为
$$O\!\left(\frac1\delta\right)=O\!\left(\frac{\kappa}{\varepsilon}\right).$$
**为什么是 $\kappa/\varepsilon$ 而不是 $1/\varepsilon$**：多出来的 $\kappa$ 纯粹来自“求逆放大误差”：小特征值 $\lambda_j$ 对应的倒数 $1/\lambda_j$ 最大，误差被它放大。若 $A$ 是良态的（$\kappa=O(1)$），复杂度退化为 $O(1/\varepsilon)$，与 QPE 同阶。所以 HHL 的“额外代价”全在条件数上。

### 2.13 薛定谔方程与酉演化

量子计算机最擅长的方程是薛定谔型方程：
$$i\frac{\partial u}{\partial t}=Hu,\qquad H=H^\dagger,$$
其中 $H$ 是 $D\times D$ 厄米矩阵。解的闭合表达式为
$$|u(t)\rangle=\sum_ju_j(t)|j\rangle=\exp(-iHt)|u(0)\rangle.$$
**为什么 $e^{-iHt}$ 是酉的**：因为 $H=H^\dagger$，所以
$$(e^{-iHt})^\dagger e^{-iHt}=e^{iH^\dagger t}e^{-iHt}=e^{iHt}e^{-iHt}=I.$$
反过来，任何酉演化都可以写成某个厄米 $H$ 生成的 $e^{-iHt}$（在适当的正则条件下）。所以“量子计算机能算薛定谔方程”与“量子计算机能算酉演化”是同一句话的两种说法。

**适用边界**：热传导方程 $\partial_tu=\Delta u$ 中 $\Delta$ 是负定的、实对称的，$e^{\Delta t}$ 不是酉的，范数会衰减；扩散方程、Fokker–Planck 方程同理。**纯对流方程 $\partial_tu+a\partial_xu=0$ 不在其列**：在周期或无界边界下 $\partial_x^\dagger=-\partial_x$，生成元 $A=-a\partial_x$ 满足 $A^\dagger=-A$，$e^{At}$ 是酉矩阵，$\ell_2$ 范数守恒（解只是以速度 $a$ 平移）；只有当方程含扩散项、耗散边界或变系数时，生成元才不是 $i$ 乘厄米矩阵。量子计算机不能直接模拟“范数不守恒”的演化，必须借助薛定谔化。

### 2.14 H1、H2 分解与辅助维度

任意复矩阵 $A$ 都可以拆成“厄米 + $i$ 乘厄米”：
$$A=H_1+iH_2,\qquad H_1=\frac{A+A^\dagger}{2},\qquad H_2=\frac{A-A^\dagger}{2i}.$$
**验证 $H_1,H_2$ 厄米**：
$$H_1^\dagger=\frac{A^\dagger+A}{2}=H_1,\qquad H_2^\dagger=\frac{A^\dagger-A}{-2i}=\frac{A-A^\dagger}{2i}=H_2.$$
**验证拼回 $A$**：
$$H_1+iH_2=\frac{A+A^\dagger}{2}+i\cdot\frac{A-A^\dagger}{2i}=\frac{A+A^\dagger}{2}+\frac{A-A^\dagger}{2}=A.$$
$H_1$ 称为对称部分（物理上对应耗散/传输），$H_2$ 称为反对称部分（对应相位旋转）。

**升维**：引入辅助变量 $p\ge0$，令
$$w(t,p)=e^{-p}u(t),$$
并关于 $p$ 作偶延拓到 $p<0$，即初值取 $w(0,p)=e^{-|p|}u(0)$。在 $p>0$ 上，
$$\frac{\partial w}{\partial t}=e^{-p}\frac{du}{dt}=e^{-p}Au=Aw,\qquad\frac{\partial w}{\partial p}=-e^{-p}u=-w,$$
于是 $w=-\partial_pw$。把它代进 $Aw=(H_1+iH_2)w$ 的 $H_1$ 那一项，而 $H_2$ 保持原样：
$$\frac{\partial w}{\partial t}=-H_1\frac{\partial w}{\partial p}+iH_2w.$$
两边乘以 $i$，把一阶时间导数写成薛定谔形式：
$$i\frac{\partial w}{\partial t}=\left(-iH_1\frac{\partial}{\partial p}-H_2\right)w.$$
定义算子
$$H=-iH_1\otimes\partial_p-H_2\otimes I.$$
它是不是厄米的？$H_1$ 厄米；$\partial_p$ 是反厄米的（$\partial_p^\dagger=-\partial_p$），所以 $-i\partial_p$ 厄米；两项都是厄米算子之积且作用在不同变量上，故 $H=H^\dagger$。于是得到一个真正的薛定谔型方程：
$$i\frac{\partial w}{\partial t}=Hw,\qquad H=H^\dagger.$$
这就完成了“嵌入”：原方程不酉，但升维后的 $w$ 方程是酉的。代价是多了一个连续变量 $p$，离散后要多一个寄存器。

### 2.15 傅里叶离散与恢复定理

**辅助维度上的傅里叶谱方法**：$p$ 是连续变量，必须离散。把 $p$ 截断到 $[-L,L]$，取 $N_p$ 个格点，做离散傅里叶变换。设傅里叶变换矩阵为 $\Phi$，则
$$\partial_p\longleftrightarrow iP,\qquad P=\Phi D_p\Phi^{-1},\qquad D_p=\operatorname{diag}(\nu_1,\dots,\nu_{N_p}),$$
其中 $\nu_k$ 是格点对应的频率。把 $w$ 展开成傅里叶模态 $W_k$，原方程变成一组解耦的常微分方程：
$$\frac{dW_k}{dt}=-i(\nu_kH_1-H_2)W_k,\qquad k=1,\dots,N_p.$$
对每个固定的 $k$，$\nu_kH_1-H_2$ 是厄米矩阵，故 $e^{-i(\nu_kH_1-H_2)t}$ 是酉的。这就是“用一组哈密顿量模拟替代一个不酉演化”的全部秘密：辅助维度的频率 $\nu_k$ 把 $A$ 的系数参数化了。

**截断长度**：$L$ 要足够大，使波包在演化时间内不会碰到边界。由于 $H_1$ 的特征值最大为 $\lambda_{\max}(H_1)$，波包在 $p$ 方向的速度不超过它，故取
$$L\gtrsim\lambda_{\max}(H_1)T+\log\frac1\varepsilon$$
即可把边界反射控制在 $\varepsilon$ 以内。多出的 $\log(1/\varepsilon)$ 来自初值 $e^{-|p|}$ 的尾部衰减。

**恢复定理（标量情形）**：取 $A=a<0$，$u_0=1$，则 $H_1=a$，$H_2=0$，方程退化为
$$\frac{\partial w}{\partial t}=-a\frac{\partial w}{\partial p},\qquad w(0,p)=e^{-|p|}.$$
这是速度为 $-a>0$ 的对流方程：初值是一个以 $p=0$ 为峰的尖峰，随时间向右平移。直接验证可知
$$w(t,p)=e^{-|p-at|}.$$
当 $p\ge at$ 时 $|p-at|=p-at$，于是
$$w(t,p)=e^{-(p-at)}=e^{-p}e^{at}=e^{-p}u(t),\qquad u(t)=e^{at}.$$
所以
$$u(t)=e^{p}w(t,p)\qquad(p\ge at).$$
特别地，若 $at<0$，取 $p=0$ 就有 $u(t)=w(t,0)$。

**恢复定理（矩阵情形）**：把标量情形按 $H_1$ 的特征方向叠加。设 $H_1=\sum_j\lambda_j|\phi_j\rangle\langle\phi_j|$，并假设 $H_1$ 与 $H_2$ 可交换（从而可以同时对角化；不可交换的一般情形由 Jin–Liu–Ma 的定理保证）。沿第 $j$ 个特征方向，波包速度为 $\lambda_j$。若
$$p\ge\max\{0,\lambda_{\max}(H_1)T\},$$
则对每个 $j$ 都有 $p\ge\lambda_jT$，所有分量都落在“去绝对值”的一侧，于是
$$u(T)=e^{p}w(T,p).$$
**$e^p$ 的副作用**：它会放大误差。若 $w$ 有绝对误差 $\delta$，则 $u$ 的误差约为 $e^p\delta$。因此 $p$ 不能取得过大，刚好取到 $p_{\text{demand}}=\max\{0,\lambda_{\max}(H_1)T\}$ 即可。这一项也解释了复杂度里为什么会出现 $\|u(T)\|/\|u_0\|$ 的因子。

## 3. 算法 / 解题步骤

### 3.1 QPE 的五步流程

**输入**：酉算符 $U$ 的黑箱、特征向量 $|\psi\rangle$、精度位数 $d$（等价地 $T=2^d$）。
**输出**：整数 $k$，相位估计 $\tilde\varphi=k/T$。

1. **初始化**：第一寄存器置 $|0^d\rangle$，第二寄存器置 $|\psi\rangle$。
2. **均匀化**：对第一寄存器作用 $H^{\otimes d}$，得 $\frac{1}{\sqrt T}\sum_k|k\rangle|\psi\rangle$。
3. **受控演化**：对第 $j$ 位控制、目标为系统，作用受控 $U^{2^j}$（$j=0,\dots,d-1$）。等价于作用 $\sum_k|k\rangle\langle k|\otimes U^k$，得 $\frac{1}{\sqrt T}\sum_k e^{2\pi i\varphi k}|k\rangle|\psi\rangle$。
4. **逆 QFT**：对第一寄存器作用 $\mathrm{QFT}^\dagger$，把相位聚焦到 $|k_0\rangle$。
5. **测量**：读第一寄存器得 $k$，输出 $\tilde\varphi=k/2^d$。若需提高成功概率，重复 $O(\log(1/\delta))$ 次取多数。

**每一步为什么这样做**：第 2 步造出“所有整数”的均匀叠加，让受控演化能一次性处理全部 $k$；第 3 步把特征值写成相位，这是唯一用到“$|\psi\rangle$ 是特征向量”的地方；第 4 步是干涉，把线性相位变成 $\delta$ 峰；第 5 步把量子信息转成经典整数。

### 3.2 HHL 第一步：QPE 提取特征值

**目标**：把每个特征分量对应的特征值 $\lambda_j$ 写进相位寄存器 $R$。

**取 $U=e^{2\pi iA}$**：$A$ 厄米，特征值实数 $\lambda_j$，于是 $e^{2\pi iA}$ 是酉的，且
$$U|v_j\rangle=e^{2\pi i\lambda_j}|v_j\rangle.$$
这样 QPE 输出的相位 $\varphi_j$ 就恰好等于 $\lambda_j$（模 $1$）。这正是“因为 $A$ 是厄米的，才会有 $e^{2\pi iA}$ 是一个酉矩阵”的含义。

**初态与输出**：
$$|\Psi_0\rangle=|0^d\rangle\otimes|b\rangle=|0^d\rangle\otimes\sum_j\beta_j|v_j\rangle.$$
对第一寄存器做 QPE。由于 QPE 对叠加态是线性的，且每个 $|v_j\rangle$ 都是 $U$ 的特征向量、对应相位 $\lambda_j$，故
$$|\Psi_1\rangle=\sum_{j=1}^{N}\beta_j|\lambda_j\rangle_R\otimes|v_j\rangle_S.$$
下标 $R$ 表示寄存器（register，存特征值的 $d$ 个比特），$S$ 表示系统（system，存解）。注意这一步是**纠缠**的：$|\lambda_j\rangle$ 与 $|v_j\rangle$ 绑在一起，不同的 $j$ 对应不同的寄存器取值。

**复杂度记账的桥**：QPE 里“查询 $U$”在 HHL 里等价于“查询 $A$”，因为 $U=e^{2\pi iA}$ 的每次实现都要调用 $A$ 的模拟黑箱。老师强调：“$A$ 出现在 QPE 里面的那个 $U$ 里面……所以我们在算复杂度的时候，其实是要调用多少次 $A$。”

### 3.3 HHL 第二步：受控旋转实现取倒数

**目标**：把 $|\lambda_j\rangle$ 变成 $1/\lambda_j$ 的幅度。

添加一个辅助量子比特 $a$，初态 $|0\rangle_a$，选取常数 $C\le\lambda_{\min}$。在寄存器 $R$ 与辅助位 $a$ 之间施加受控旋转：当寄存器处于 $|\lambda_j\rangle$ 时，对辅助位作用角度为 $\theta_j$ 的 $R_y$ 旋转，其中
$$\cos\theta_j=\sqrt{1-\frac{C^2}{\lambda_j^2}},\qquad\sin\theta_j=\frac{C}{\lambda_j}.$$
即
$$|\lambda_j\rangle|0\rangle_a\longmapsto|\lambda_j\rangle\left(\sqrt{1-\frac{C^2}{\lambda_j^2}}|0\rangle_a+\frac{C}{\lambda_j}|1\rangle_a\right).$$
把这个作用线性地施加到 $|\Psi_1\rangle$ 的每一项：
$$|\Psi_2\rangle=\sum_{j=1}^{N}\beta_j|\lambda_j\rangle_R\left(\sqrt{1-\frac{C^2}{\lambda_j^2}}|0\rangle_a+\frac{C}{\lambda_j}|1\rangle_a\right)|v_j\rangle_S.$$
现在把 $|1\rangle_a$ 那一支单独拎出来看：
$$|1\rangle_a\text{-分支}:\quad\sum_j\beta_j\frac{C}{\lambda_j}|\lambda_j\rangle_R|v_j\rangle_S=C\sum_j\frac{\beta_j}{\lambda_j}|\lambda_j\rangle_R|v_j\rangle_S.$$
对照 2.7 的 $|x\rangle\propto\sum_j\frac{\beta_j}{\lambda_j}|v_j\rangle$，可以看到解已经出现，只差把 $|\lambda_j\rangle_R$ 这个“捣乱”的寄存器清掉。

### 3.4 HHL 第三步：逆 QPE 与反计算

对 $|\Psi_2\rangle$ 的第一个寄存器作用 $\mathrm{QPE}^\dagger$。因为 QPE 把 $|0^d\rangle|v_j\rangle\mapsto|\lambda_j\rangle|v_j\rangle$，其逆把 $|\lambda_j\rangle|v_j\rangle\mapsto|0^d\rangle|v_j\rangle$，所以
$$|\Psi_3\rangle=|0^d\rangle_R\otimes\sum_{j=1}^{N}\beta_j\left(\sqrt{1-\frac{C^2}{\lambda_j^2}}|0\rangle_a+\frac{C}{\lambda_j}|1\rangle_a\right)|v_j\rangle_S.$$
寄存器 $R$ 回到全零，与其余部分解除纠缠。这是反计算的唯一目的：把辅助信息从系统里“擦掉”，使系统成为一个纯态。

**最后一步**：测量辅助位 $a$。
- 以概率 $P(1)=C^2\|A^{-1}b\|^2\ge\kappa^{-2}$ 得到 $1$，此时系统寄存器处于 $|x\rangle=A^{-1}b/\|A^{-1}b\|$；
- 以概率 $1-P(1)$ 得到 $0$，此时实验作废，重来或进入振幅放大。

### 3.5 三个寄存器的分工

HHL 线路共三个位置（寄存器）：

1. **信号量/辅助量子比特（signal / ancilla）** $a$：初态 $|0\rangle_a$，最后被测量。
2. **相位寄存器** $R$：存特征值，因为特征值都被搬到相位 $e^{2\pi i\lambda_j}$ 里去了。
3. **系统寄存器** $S$：存解，初态 $|b\rangle$，末态 $|x\rangle$。

老师在黑板上补了一句：制备 $|b\rangle$ 的线路“按理来说也要高效制备，应该再加一个线路图，省略了”。

把三个寄存器在各步的态按阶段列出来最清楚：

- **初态** $|\Psi_0\rangle$：相位寄存器 $R$ 为 $|0^d\rangle$，辅助位 $a$ 为 $|0\rangle$，系统寄存器 $S$ 为 $\sum_j\beta_j|v_j\rangle$。
- **① QPE 后** $|\Psi_1\rangle$：$R$ 变为 $\sum_j\beta_j|\lambda_j\rangle$，$a$ 仍为 $|0\rangle$，$S$ 仍为 $\sum_j\beta_j|v_j\rangle$。
- **② 受控旋转后** $|\Psi_2\rangle$：$R$ 仍为 $\sum_j\beta_j|\lambda_j\rangle$，$a$ 变为 $\sqrt{1-C^2/\lambda_j^2}|0\rangle+(C/\lambda_j)|1\rangle$，$S$ 仍为 $\sum_j\beta_j|v_j\rangle$。
- **③ 逆 QPE 后** $|\Psi_3\rangle$：$R$ 复位为 $|0^d\rangle$，$a$ 保持上一步的旋转态，$S$ 仍为 $\sum_j\beta_j|v_j\rangle$。
- **④ 测到 1**：$R$ 为 $|0^d\rangle$，$a$ 为 $|1\rangle$，$S$ 为 $|x\rangle$。

第 ②、③ 阶段揭示了一个容易忽略的事实：$|\Psi_1\rangle$ 与 $|\Psi_2\rangle$ 都是纠缠态。在 ① 之后，$R$ 与 $S$ 已经绑定；② 之后辅助位也加入纠缠。只有当 ③ 把 $R$ 复位为 $|0^d\rangle$ 后，张量积才“分离”。

### 3.6 单次 QPE 与总账：直接测量、重复、振幅放大

**三本账要分清**：需要多少次独立运行、每次运行里有多少次 QPE、每次 QPE 又要多少代价。三本账乘起来，才是可以拿去和经典算法比较的数字。

**单次 HHL 的 QPE 代价**：由 2.12，单次 HHL 需要 $O(\kappa/\varepsilon)$ 次 $A$（等价地 $U=e^{2\pi iA}$）的查询。这是**查询次数**，不是相位估计线路被运行的次数：一次 HHL 的相位估计阶段只跑 1 次正向 QPE 加 1 次逆 QPE，共 2 次相位估计调用。本节统一按「正向 QPE 与逆 QPE 各计一次」记 QPE 调用数。

**直接测量**：一次成功概率 $P=\Theta(\kappa^{-2})$，平均需要独立运行
$$O\!\left(\frac1P\right)=O(\kappa^2)$$
次。故总复杂度
$$O(\kappa^2)\cdot O\!\left(\frac{\kappa}{\varepsilon}\right)=O\!\left(\frac{\kappa^3}{\varepsilon}\right).$$
这里 $\kappa^2$ 来自稀有事件的重复，$\kappa$ 来自相位估计的精度（求逆放大误差），乘起来是 $\kappa^3$。

**振幅放大**：迭代 $k=O(1/\sqrt P)=O(\kappa)$ 次即可把成功概率抬到常数。每一次迭代内部包含：一次 $R_{\text{good}}$（一个 $Z$ 门，忽略）；一次 $R_f$，其中含一次正向 HHL 与一次逆向 HHL，共两次 HHL；每次 HHL 含正向 QPE 与逆 QPE 各一次、即 2 次相位估计调用，两次 HHL 合计 4 次，故一次迭代共**四次 QPE 调用**。所以 QPE 的总调用次数是
$$4k=O(\kappa).$$
再乘上每次 QPE 的 $O(\kappa/\varepsilon)$，得到
$$O(\kappa)\cdot O\!\left(\frac{\kappa}{\varepsilon}\right)=O\!\left(\frac{\kappa^2}{\varepsilon}\right).$$
与直接测量的 $O(\kappa^3/\varepsilon)$ 相比，恰好少了一个 $\kappa$。老师说得很直白：“它并不是说你重复实验的次数减小了，而是说你通过振幅放大技巧，把成功分支的概率变大之后，你去调用 QPE 的次数变少了……一下就掉了一个条件数。”

**加上态制备**：把 $|b\rangle$ 装进量子计算机需要 $\operatorname{poly}(\log N)$ 个门，这一项在复杂度里写成乘性的 $\log N$。完整的量子复杂度为
$$O\!\left(\frac{\kappa^2}{\varepsilon}\log N\right).$$
【补充】若把 $A$ 的稀疏访问（稀疏度 $s$）与 Hamiltonian 模拟误差也计入，常见写法是 $O\!\left(\frac{\kappa^2s^2\log N}{\varepsilon}\right)$。不同教材对 $s$ 的记账位置不同，量级结论不变。

**三种口径对照**：

| 口径 | 运行/迭代次数 | 每次的 QPE 数 | 总复杂度 |
|---|---|---|---|
| 只看单次线路 | $1$ | $2$ | $O(\kappa/\varepsilon)$ |
| 直接测量 | $O(\kappa^2)$ | $2$ | $O(\kappa^3/\varepsilon)$ |
| 振幅放大 | $O(\kappa)$ | $4$ | $O(\kappa^2/\varepsilon)$ |

注：本表「每次的 QPE 数」按正向 QPE 与逆 QPE 各计一次；单次 HHL 即含 2 次相位估计调用。总复杂度里的常数 $2$ 被大 $O$ 吸收，故数值不变。

### 3.7 经典迭代与共轭梯度

求解 $Ax=b$ 的方法分两大类。**直接法**：高斯消去、LU 分解、求 $A^{-1}$，有限步得到精确解，但代价随规模立方增长，且会破坏矩阵的稀疏性。**迭代法**：最一般的形式是
$$x_{k+1}=x_k+B(Ax_k-b),$$
其中 $B$ 是预条件子（preconditioner），用来改善收敛速度。若 $A$ 对称正定，取 $B$ 与 $A$ 的适当组合就得到**共轭梯度法（CG）**；若 $A$ 非对称、特征值有正有负，则常用 GMRES。

**为什么迭代法便宜**：每一步只做一次矩阵向量乘 $Ax$，而不做分解。$A$ 是 $d$-稀疏的 $N\times N$ 矩阵，一次 $Ax$ 的乘法次数是 $O(Nd)$。

**CG 的收敛界**：记 $A$-范数误差为 $\|e_k\|_A$，标准收敛界是
$$\|e_k\|_A\le2\left(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\right)^k\|e_0\|_A.$$
令右端小于 $\varepsilon$：
$$2\left(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\right)^k\le\varepsilon\iff k\ge\frac{\ln(2/\varepsilon)}{\ln\left(\frac{\sqrt\kappa+1}{\sqrt\kappa-1}\right)}.$$
当 $\kappa$ 很大时
$$\frac{\sqrt\kappa+1}{\sqrt\kappa-1}=\frac{1+1/\sqrt\kappa}{1-1/\sqrt\kappa}\approx1+\frac2{\sqrt\kappa},\qquad\ln\left(1+\frac2{\sqrt\kappa}\right)\approx\frac2{\sqrt\kappa}.$$
代回即得
$$k=O\!\left(\sqrt\kappa\log\frac1\varepsilon\right).$$
于是经典 CG 的总复杂度为
$$O\!\left(Nd\sqrt\kappa\log\frac1\varepsilon\right).$$

**两端的账并排**：

| 方法 | 复杂度 | 条件数依赖 | 规模依赖 |
|---|---|---|---|
| 经典 CG | $O(Nd\sqrt\kappa\log(1/\varepsilon))$ | $\sqrt\kappa$ | $N$（线性） |
| 量子 HHL+AA | $O(\kappa^2\varepsilon^{-1}\log N)$ | $\kappa^2$ | $\log N$（对数） |

在 $\kappa$ 这一侧，量子吃亏 $\kappa^{3/2}$ 倍；在 $N$ 这一侧，量子占便宜 $N/\log N$ 倍。量子要赢，必须让 $N$ 大到足以补偿 $\kappa$。这就是后面泊松方程分析的总纲：**量子线性求解器的优势不在条件数，而在规模**。

### 3.8 一维泊松：中心差分与三对角系统

**连续问题**：
$$-u''(x)=b(x),\quad x\in\Omega=[0,1],\qquad u(0)=u(1)=0.$$
这是狄利克雷（Dirichlet）边界条件。做数值计算的第一步是看方程是否**适定（well-posed）**：对 $-u''=b$ 乘以 $u$ 积分，分部积分得
$$\int_0^1(u')^2\,dx=\int_0^1bu\,dx\le\|b\|_2\|u\|_2\le\frac1\pi\|b\|_2\|u'\|_2,$$
最后一步用了 Poincaré 不等式 $\|u\|_2\le\pi^{-1}\|u'\|_2$（区间长度为 $1$）。于是 $\|u'\|_2\le\pi^{-1}\|b\|_2$，解被右端项控制，存在唯一。

**网格与中心差分**：把 $[0,1]$ 剖分成 $N+1$ 等份，节点 $x_i=ih$，$i=0,1,\dots,N+1$，$h=1/(N+1)$，$x_0=0$，$x_{N+1}=1$，未知量是内部节点上的值 $u_i\approx u(x_i)$。二阶差商写成“两个一阶差商再差一次”：
$$\frac{1}{h}\left(\frac{u_{i+1}-u_i}{h}-\frac{u_i-u_{i-1}}{h}\right)=\frac{u_{i+1}-2u_i+u_{i-1}}{h^2}.$$
这就是“三点格式”，只用到 $i-1,i,i+1$ 三个点，所以离散后的矩阵每行最多三个非零元。

**Taylor 验证**：把 $u_{i\pm1}$ 在 $x_i$ 处展开：
$$u_{i+1}=u_i+hu_i'+\frac{h^2}{2}u_i''+\frac{h^3}{6}u_i'''+\frac{h^4}{24}u_i''''+\cdots,$$
$$u_{i-1}=u_i-hu_i'+\frac{h^2}{2}u_i''-\frac{h^3}{6}u_i'''+\frac{h^4}{24}u_i''''-\cdots.$$
两式相加，一阶项与三阶项成对消去：
$$u_{i+1}+u_{i-1}=2u_i+h^2u_i''+\frac{h^4}{12}u_i''''+O(h^6).$$
移项并除以 $h^2$：
$$\frac{u_{i+1}-2u_i+u_{i-1}}{h^2}=u_i''+\frac{h^2}{12}u_i''''+O(h^4)=u_i''+O(h^2).$$
误差主项是 $\frac{h^2}{12}u''''$，所以格式是**二阶精度**的。

**组装线性系统**：把 $-u''(x_i)=b(x_i)$ 中的 $u''$ 换成差商：
$$-\frac{u_{i+1}-2u_i+u_{i-1}}{h^2}=b_i,\qquad i=1,\dots,N,\quad b_i=b(x_i),$$
即
$$\frac{1}{h^2}(2u_i-u_{i-1}-u_{i+1})=b_i.$$
边界条件直接代入：$i=1$ 时 $u_0=0$，$i=N$ 时 $u_{N+1}=0$。于是得到 $N$ 个方程、$N$ 个未知量：
$$A=\frac{1}{h^2}\begin{pmatrix}2&-1&&\\ -1&2&-1&\\ &\ddots&\ddots&\ddots\\ &&-1&2\end{pmatrix},\qquad Au=b.$$
**三个特点**：对称、正定、三对角。对称正定保证 CG 可用；三对角保证 $d=3$，一次 $Au$ 只要 $O(N)$ 次乘法；$1/h^2$ 这个因子会直接进入条件数，成为 $\kappa=O(N^2)$ 的来源。

### 3.9 高维张量积、维数灾难与量子优势

**一维条件数**：3.8 节的三对角矩阵 $A$ 的特征值可显式求出。取 $u_i=\sin(k\pi ih)$，$i=1,\dots,N$，$u_0=u_{N+1}=0$ 满足边界条件。记 $\theta_i=k\pi ih$，有
$$(Au)_i=\frac{1}{h^2}(2\sin\theta_i-\sin\theta_{i-1}-\sin\theta_{i+1}).$$
用和差化积 $\sin\theta_{i-1}+\sin\theta_{i+1}=2\sin\theta_i\cos(k\pi h)$，得
$$\lambda_k=\frac{4}{h^2}\sin^2\frac{k\pi h}{2},\qquad k=1,\dots,N.$$
最大特征值在 $k=N$ 取到，$\lambda_{\max}\approx4/h^2$；最小特征值在 $k=1$，当 $h$ 很小时 $\sin(\pi h/2)\approx\pi h/2$，故 $\lambda_{\min}\approx\pi^2$。于是
$$\kappa(A)=\frac{\lambda_{\max}}{\lambda_{\min}}\approx\frac{4/h^2}{\pi^2}=\frac{4}{\pi^2}\cdot\frac1{h^2}=O(N^2).$$
老师课上直接写 $\kappa=1/h^2$，把 $4/\pi^2$ 这个常数略去了。做量级估计时可以这样写；做具体数值比较时不能丢。

**一维对比**：$d=3$ 是常数，故经典 CG 为 $O(N^2\log N)$，量子为 $O(N^4\log N/\varepsilon)$。量子不仅没有加速，还慢了 $N^2$ 倍。原因是“规模不够大”：量子省的是 $\log N$ 对 $N$，而一维的 $N$ 本来就不大。

**高维张量积**：把方程升到 $D$ 维：
$$-\sum_{i=1}^{D}\frac{\partial^2u}{\partial x_i^2}=b(x),\qquad x=(x_1,\dots,x_D)\in[0,1]^D,$$
仍取齐次 Dirichlet 边界。若每一维都打 $N$ 个内部网格点，则总未知量是 $N^D$。离散后的矩阵写成张量积之和：
$$A=A\otimes I\otimes\cdots\otimes I+I\otimes A\otimes\cdots\otimes I+\cdots+I\otimes\cdots\otimes I\otimes A,$$
其中 $I$ 是 $N$ 维单位阵，$A\in\mathbb{R}^{N^D\times N^D}$。理由很朴素：$\partial^2/\partial x_i^2$ 只在第 $i$ 维上作用，其余维度放单位阵；每一项对应一个方向，最后把 $D$ 个方向加起来。

**规模为什么是 $N^D$**：两个 $N\times N$ 矩阵做张量积，得到 $N^2\times N^2$；再做一次得 $N^3\times N^3$；做 $D$ 次就是 $N^D\times N^D$。每升一维，计算规模指数级增长，这就是**维数灾难（curse of dimensionality）**。

**条件数不变**：设 $\lambda$ 是 $A$ 的特征值，则 $A\otimes I\otimes\cdots$ 的特征值是 $\lambda$，$D$ 项相加给 $D\lambda$。最小特征值放大约 $D\pi^2$，最大放大约 $4D/h^2$，比值不变：
$$\kappa(A)=\frac{4D/h^2}{D\pi^2}=\frac{4}{\pi^2h^2}=O(N^2).$$
维数 $D$ 在比值里消掉了：升维让规模指数增长，却不改变条件数。代价全部体现在 $N^D$ 上。

**复杂度比较**：经典 CG 的每步 $O(N^Dd)$，迭代 $O(\sqrt\kappa\log)=O(N\log)$，故
$$\text{经典： }O(N^D\cdot N\log)=O(N^{D+1}\log).$$
量子则是
$$\text{量子： }O\!\left(\frac{\kappa^2}{\varepsilon}\log N^D\right)=O\!\left(\frac{N^4}{\varepsilon}D\log N\right).$$
比较幂次：量子赢当且仅当 $D+1>4$，即 $D>3$。换句话说，一维、二维、三维都没有优势（三维最多打平），**四维及以上才有**。

### 3.10 薛定谔化的算法流程

把 2.14–2.15 的步骤串起来，得到一个完整的量子算法：

1. **初态制备**：制备 $|w(0)\rangle\propto\sum_j e^{-|p_j|}|u_0\rangle|p_j\rangle$，即把 $u_0$ 与辅助维度上的衰减包络张量起来。
2. **傅里叶变换**：对辅助寄存器做 QFT，把 $\partial_p$ 变成对角的 $D_p$。
3. **哈密顿量模拟**：对每个频率模态，模拟 $e^{-i(\nu_kH_1-H_2)T}$。这一步用块编码（block encoding）加 QSVT/QSP 完成，代价是 $\alpha AT+\log(1/\varepsilon)$，其中 $\alpha$ 是 $A$ 的范数（编码系数）。
4. **逆傅里叶变换**：回到 $p$ 表象。
5. **投影与振幅放大**：测量辅助寄存器，把 $p\ge p_{\text{demand}}$ 的分支标记为成功；再用一次 AA 把成功分支的振幅放大，最后乘以 $e^p$ 读出 $u(T)$。

第 5 步是前后两半的接缝：HHL 用 AA 放大“辅助比特为 $1$”的分支，薛定谔化用 AA 放大“$p$ 落在恢复区间”的分支。技巧是同一个，只是“好分支”的定义换了。

**复杂度**：
$$O\!\left(\frac{\|u(T)\|}{\|u_0\|}\cdot\frac{\alpha AT}{\Delta p}\right),$$
其中 $\Delta p$ 是辅助维度的网格间距。用傅里叶谱方法时，$\Delta p$ 只以 $\Delta p^{-1}\sim\log(1/\varepsilon)$ 的形式进入，于是得到
$$O\!\left(\frac{\|u(T)\|}{\|u_0\|}\alpha AT\log\frac1\varepsilon\right).$$
与 HHL 的 $O(\kappa^2\log N/\varepsilon)$ 相比，这里多了一个 $\alpha AT$（演化时间与矩阵范数），少了一个显式的 $\kappa$。两者不是同一类问题：HHL 解的是 $Ax=b$ 的定常态，薛定谔化解的是 $du/dt=Au$ 的时间演化。

### 3.11 源项齐次化与方程清单

考虑带源项的线性系统：
$$\frac{du}{dt}=Au+b.$$
源项 $b$ 可能来自方程本身的源（如热源），也可能来自非齐次边界条件的离散——狄利克雷边界若给的是一，它会以 source 的形式出现在边界那个位置。

**齐次化（homogenization）**：把常数源也当成一个随时间演化的变量。取 $r(t)=Tb\equiv r_0$，$B=\frac1T I$，其中 $T$ 是演化终点。定义增广向量 $z=(u,r)^T$，则
$$\frac{d}{dt}\begin{pmatrix}u\\ r\end{pmatrix}=\begin{pmatrix}A&B\\ 0&0\end{pmatrix}\begin{pmatrix}u\\ r\end{pmatrix},\qquad\begin{pmatrix}u(0)\\ r(0)\end{pmatrix}=\begin{pmatrix}u_0\\ Tb\end{pmatrix}.$$
验证：第一行给出 $du/dt=Au+Br=Au+\frac1T\cdot Tb=Au+b$；第二行给出 $dr/dt=0$，即 $r\equiv Tb$。于是非齐次方程变成了齐次方程，源项被“藏”进了初值。

**对增广矩阵再做分解**：记 $\tilde A=\begin{pmatrix}A&B\\0&0\end{pmatrix}$。由于 $B=B^\dagger=\frac1TI$，
$$\tilde H_1=\begin{pmatrix}H_1^A&B/2\\ B/2&0\end{pmatrix},\qquad\tilde H_2=\begin{pmatrix}H_2^A&B/(2i)\\ -B/(2i)&0\end{pmatrix},$$
且 $\tilde H_1+i\tilde H_2=\tilde A$。然后重复 2.14 节的嵌入步骤：
$$\tilde w=e^{-p}z,\qquad i\frac{\partial\tilde w}{\partial t}=-\tilde H_1\frac{\partial\tilde w}{\partial p}+i\tilde H_2\tilde w,\qquad\tilde w(0,p)=e^{-|p|}\begin{pmatrix}u_0\\ Tb\end{pmatrix}.$$
**恢复**：取
$$p>p^*=\lambda_{\max}(H_1^A)T+\frac12,\qquad u(T)=e^{p^*}\tilde w_u(T,p^*),$$
其中 $\tilde w_u$ 是增广解的前 $N$ 个分量。多出的 $1/2$ 来自增广矩阵的 $B$ 块：它把谱往正方向推了半个单位，恢复点要相应右移。

**可处理的方程清单**：热传导方程、对流方程、对流扩散方程、Fokker–Planck 方程、线性 Boltzmann 方程、Black–Scholes 方程、电磁场方程、biharmonic 方程，以及部分非线性情形。几个典型背景：

- **Black–Scholes**：金融里给期权定价的方程，本质是一个对流扩散方程；
- **Fokker–Planck**：描述概率密度在势场中的漂移与扩散；
- **逆热方程**：消防员根据温度反推火源位置，是“时间反演”的热方程；
- **电磁场**：手机通信信号的传播，可写成 Maxwell 方程的一阶形式。

这些方程的共性，是都能先在半离散后写成 $du/dt=Au$。只要 $A$ 是线性的、时间无关的（或可齐次化的），薛定谔化就能把它搬上量子计算机。

### 3.12 数值格式与非线性方程的处理

**三步桥**：
1. **经典空间离散**：用中心差分、有限元、有限体积等，把 PDE 变成 ODE 系统 $du/dt=Au$。
2. **薛定谔化与恢复**：升维、傅里叶离散、哈密顿量模拟，得到 $w$，再用 $u=e^pw$ 恢复。
3. **量子线路**：把哈密顿量模拟编译成单/双比特门，在真机上运行。

三步的分工很清楚：第一步是经典数值分析的地盘，第二步是薛定谔化的核心，第三步是量子编译。【课堂强调】第一步的误差不会被后两步“自动修好”。老师原话：“这些数值格式的性质并不是由量子计算引起来的……这是由经典的数值方法所引起来的。所以你想要做量子算法研究，依然要去学微分方程数值解。”

**四种经典格式**（以一维对流方程 $\partial_tu+a\partial_xu=0$、$a>0$、间断初值 $u_0=1\,(x\le0)$、$u_0=0\,(x>0)$ 为例）：

| 格式 | 阶数 | 主要误差机制 | 间断处的表现 |
|---|---|---|---|
| 迎风（Upwind） | 一阶 | 数值耗散 | 间断被抹平，无振荡 |
| Lax–Friedrichs | 一阶 | 强数值耗散 | 抹平更明显，无振荡 |
| Lax–Wendroff | 二阶 | 数值色散 | 间断一侧出现振荡 |
| Beam–Warming | 二阶 | 数值色散 | 间断另一侧出现振荡 |

一阶格式的耗散项会把间断抹平，所以看不到振荡；二阶格式的耗散更小，色散项占上风，于是在间断两侧出现波纹。这个现象与量子算法无关，纯粹是经典离散的性质。

**非线性为什么不能照搬**：经典做法是“冻结非线性”——在第 $n$ 步，用上一步的解 $u_n$ 组装矩阵，解线性系统
$$A(u_n)u_{n+1}=b(u_n).$$
这在经典计算机上可行，因为 $u_n$ 就存在内存里，随时可以读出来组装 $A(u_n)$。量子计算机上这一步走不通，原因有两条：

1. **读不出**：量子线性求解器只给一个量子态 $|u_n\rangle$，下一步需要它的分量 $u_n^j$ 来组装 $A(u_n)$。要读出全部分量需要做层析（tomography），代价 $\Omega(N_h)$。
2. **复制不了**：量子不可克隆定理（no-cloning）不允许免费复制多份 $|u_n\rangle$ 态来做多次测量。no free copies。

两者叠加，每一步都要付出 $\Omega(N_h)$ 的代价，反复迭代后，量子优势被抹掉。

**出路（选做）**：全局线性化（global linearization）。不做逐步冻结，而是用某种变换把整个非线性系统一次性嵌入一个更大的线性系统。Carleman 线性化是代表：把解按多项式阶数展开，截断到 $M$ 阶，得到一个维数更大的线性系统；再对这个线性系统做薛定谔化。代价是维数随阶数增长、条件数变差，但对某些问题仍能保留量子优势。老师把它总结成两步：“第一步叫线性化，第二步叫酉化……Carleman 截断的第一步就属于线性化，第二步用薛定谔化。”

## 4. 典型例题

### 4.1 单比特相位（d=2）

**题目**：设 $U=\begin{pmatrix}1&0\\0&e^{2\pi i/4}\end{pmatrix}$，$|\psi\rangle=|1\rangle$，取 $d=2$。求 QPE 的输出。

**解**：由 $U|1\rangle=e^{2\pi i\cdot1/4}|1\rangle$ 知 $\varphi=1/4$。取 $d=2$，$T=4$，则 $k_0=\varphi T=1$，二进制写作 $0.01$。

验证：初态 $|00\rangle|1\rangle$ 经 $H^{\otimes2}$ 得 $\frac12(|00\rangle+|01\rangle+|10\rangle+|11\rangle)|1\rangle$。受控 $U$ 作用后：
$$|\psi_2\rangle=\frac12\left(|00\rangle+e^{2\pi i/4}|01\rangle+e^{4\pi i/4}|10\rangle+e^{6\pi i/4}|11\rangle\right)|1\rangle.$$
逆 QFT（4 点）作用后，只有 $|01\rangle$ 的系数为 $1$，其余为 $0$。测量必得 $k=1$，即 $\varphi=1/4$。

**方法小结**：先由 $U$ 的特征值读出 $\varphi$，再用 $k=\varphi\cdot2^d$ 转成整数；最后用“几何和只在 $j=k_0$ 处非零”检验。

### 4.2 d 位数与精度的换算

**题目**：要求相位估计的加性误差 $\varepsilon=2^{-10}$，至少需要多少个量子比特？总查询次数是多少？

**解**：格点间距为 $2^{-d}$。要使 $|\tilde\varphi-\varphi|\le\varepsilon$ 在最好情况下成立，需
$$2^{-d}\le2^{-10}\implies d\ge10.$$
取 $d=10$，$T=2^{10}=1024$，查询次数 $N_U=T-1=1023=O(1/\varepsilon)=O(2^{10})$。

若要成功概率从 $2/3$ 提到 $1-10^{-6}$，需重复 $O(\log10^6)\approx20$ 次，总查询约 $2\times10^4$ 次。

**方法小结**：精度每提高一位，比特数加 $1$，查询次数翻倍——这是“指数代价换线性精度”，也正是 QPE 只能做到多项式精度、不能做到指数精度的原因。

### 4.3 2×2 厄米化与条件数

**题目**：设 $A=\begin{pmatrix}1&2\\0&3\end{pmatrix}$，求 $\tilde A$ 的特征值，并验证它们等于 $\pm\sigma_j(A)$。

**解**：先算
$$A^\dagger A=\begin{pmatrix}1&0\\2&3\end{pmatrix}\begin{pmatrix}1&2\\0&3\end{pmatrix}=\begin{pmatrix}1&2\\2&13\end{pmatrix}.$$
特征多项式
$$\det(A^\dagger A-\mu I)=(1-\mu)(13-\mu)-4=\mu^2-14\mu+9,$$
得
$$\mu=\frac{14\pm\sqrt{196-36}}{2}=7\pm2\sqrt{10}.$$
故奇异值 $\sigma_{1,2}=\sqrt{7\pm2\sqrt{10}}$，即 $\sigma_1\approx3.650$、$\sigma_2\approx0.822$。

另一方面
$$\tilde A=\begin{pmatrix}0&0&1&0\\0&0&2&3\\1&2&0&0\\0&3&0&0\end{pmatrix},\qquad\tilde A^2=\begin{pmatrix}A^\dagger A&0\\0&AA^\dagger\end{pmatrix}.$$
由 $\tilde A^2$ 的特征值为 $\mu$ 知 $\tilde A$ 的特征值为 $\pm\sqrt{\mu}=\pm\sqrt{7\pm2\sqrt{10}}$，与上面一致。

条件数
$$\operatorname{cond}(A)=\sqrt{\frac{7+2\sqrt{10}}{7-2\sqrt{10}}}\approx\frac{3.650}{0.822}\approx4.44.$$
（讲义转写在此处给出了另一个数值，与按定义算出的结果不符，标【原文不清】；本节按 $\sigma_{\max}/\sigma_{\min}$ 现算，以本节为准。）

**方法小结**：算 $\tilde A$ 的谱不必硬解 $4\times4$ 特征方程，用 $\tilde A^2=\operatorname{diag}(A^\dagger A,AA^\dagger)$ 把问题降到 $2\times2$。

### 4.4 归一化与误差

**题目**：设 $A=\operatorname{diag}(1,\frac12)$，$b=(1,1)^T$。求真解、归一化解，以及“用 $(1,0)^T$ 近似”时的 $\ell_2$ 误差。

**解**：$A^{-1}=\operatorname{diag}(1,2)$，故 $A^{-1}b=(1,2)^T$，$\|A^{-1}b\|=\sqrt5$，于是
$$|x\rangle=\frac{1}{\sqrt5}\begin{pmatrix}1\\2\end{pmatrix}\approx\begin{pmatrix}0.447\\0.894\end{pmatrix}.$$
若取近似 $|\hat x\rangle=(1,0)^T$，则
$$\big\||\hat x\rangle-|x\rangle\big\|_2=\sqrt{(1-0.447)^2+(0-0.894)^2}=\sqrt{0.306+0.799}\approx1.05.$$
这个误差远大于 $0$，说明“截断到第一个分量”是个很差的近似——因为真解的第二个分量占了约 $80\%$ 的概率幅。

**验算**：保真度 $|\langle\hat x|x\rangle|=0.447$，对应误差 $\sqrt{2(1-0.447)}\approx1.05$，与直接算的 $\ell_2$ 距离一致。

### 4.5 谱展开求逆

**题目**：设 $A=\begin{pmatrix}2&0\\0&1\end{pmatrix}$，$|b\rangle=\frac{1}{\sqrt2}(1,1)^T$。用谱展开求 $|x\rangle$，并指出条件数。

**解**：特征向量 $v_1=(1,0)^T$，$\lambda_1=2$；$v_2=(0,1)^T$，$\lambda_2=1$。展开系数
$$\beta_1=\langle v_1|b\rangle=\frac{1}{\sqrt2},\qquad\beta_2=\langle v_2|b\rangle=\frac{1}{\sqrt2}.$$
于是
$$A^{-1}|b\rangle=\frac{\beta_1}{\lambda_1}v_1+\frac{\beta_2}{\lambda_2}v_2=\frac{1}{2\sqrt2}\begin{pmatrix}1\\0\end{pmatrix}+\frac{1}{\sqrt2}\begin{pmatrix}0\\1\end{pmatrix}=\frac{1}{2\sqrt2}\begin{pmatrix}1\\2\end{pmatrix}.$$
归一化：$\|A^{-1}b\|=\frac{1}{2\sqrt2}\sqrt{1+4}=\frac{\sqrt5}{2\sqrt2}$，故
$$|x\rangle=\frac{1}{\sqrt5}\begin{pmatrix}1\\2\end{pmatrix}.$$
条件数 $\kappa=\lambda_{\max}/\lambda_{\min}=2$。

**方法小结**：谱展开的步骤是“求特征对 → 算 $\beta_j$ → 逐项除 $\lambda_j$ → 归一化”。其中第二步最容易被漏掉。

### 4.6 单比特 HHL 手算

**题目**：设 $A=\frac12I_2=\operatorname{diag}(\frac12,\frac12)$，$|b\rangle=\frac{1}{\sqrt2}(1,1)^T$，取 $C=1/2$。手算 HHL 三步的态与成功概率。

**解**：$A$ 的特征值 $\lambda_1=\lambda_2=\frac12$，特征向量取 $v_1=(1,0)^T$、$v_2=(0,1)^T$，则 $\beta_1=\beta_2=1/\sqrt2$。

**第一步**：$U=e^{2\pi iA}=e^{\pi i}I=-I$，相位 $\lambda_j=\frac12$。取 $d=1$（“$1/2$”即二进制 $0.1$），得
$$|\Psi_1\rangle=|1/2\rangle_R\otimes\frac{1}{\sqrt2}(|v_1\rangle+|v_2\rangle).$$

**第二步**：$C=1/2$，$C/\lambda_j=1$，故 $\cos\theta=\sqrt{1-1^2}=0$，$\sin\theta=1$，$\theta=\pi/2$。旋转把 $|0\rangle_a$ 完全翻到 $|1\rangle_a$：
$$|\Psi_2\rangle=|1/2\rangle_R|1\rangle_a\otimes\frac{1}{\sqrt2}(|v_1\rangle+|v_2\rangle).$$

**第三步**：逆 QPE 把 $|1/2\rangle_R\to|0\rangle_R$，得
$$|\Psi_3\rangle=|0\rangle_R|1\rangle_a\otimes\frac{1}{\sqrt2}(|v_1\rangle+|v_2\rangle).$$
测量辅助位必得 $1$，成功概率
$$P(1)=C^2\|A^{-1}b\|^2=\frac14\cdot\|2b\|^2=\frac14\cdot4=1.$$
系统态为 $\frac{1}{\sqrt2}(1,1)^T=\frac{A^{-1}b}{\|A^{-1}b\|}$，正确。

**方法小结**：当 $A$ 是数量矩阵时，旋转角退化为 $\pi/2$、成功概率为 $1$，这是检验公式是否写对的最好用的特例。

### 4.7 κ=100 时直接测量与 AA 的对比

**题目**：设 HHL 的条件数 $\kappa=100$，成功概率取最坏情形 $P=\kappa^{-2}=10^{-4}$。分别求直接重复测量所需次数与振幅放大所需迭代次数，并估计加速比。

**解**：直接测量：成功概率 $P=10^{-4}$，独立重复的期望次数为 $1/P=10^4$。

振幅放大：$\sin\theta=\sqrt P=10^{-2}$，$\theta=\arcsin(10^{-2})\approx0.01000017$。代入
$$k\approx\frac{\pi}{4\theta}-\frac12\approx\frac{3.14159}{0.0400007}-0.5\approx78.04,$$
取整数 $k=78$。验证：$(2k+1)\theta=157\times0.01000017\approx1.57003\approx\pi/2$，$\sin^2\approx1$，成功概率接近 $1$。

加速比约为 $10^4/78\approx128$。若把一次迭代内部的两次 HHL、四次 QPE 也算进去，QPE 调用约为 $4\times78=312$ 次，仍比 $10^4$ 少一个数量级以上。

**方法小结**：先由 $P$ 开方得 $\theta$，再用 $k\approx\pi/(4\theta)-1/2$ 估迭代次数；不要忘记 $P$ 是 $\kappa^{-2}$ 而不是 $\kappa^{-1}$。

### 4.8 一维泊松 N=3 的精确谱

**题目**：取 $N=3$，即 $h=1/4$，写出三对角矩阵 $A$，求其全部特征值与条件数，并与渐近公式 $\kappa\approx4/(\pi^2h^2)$ 比较。

**解**：$1/h^2=16$，故
$$A=16\begin{pmatrix}2&-1&0\\ -1&2&-1\\ 0&-1&2\end{pmatrix}.$$
用公式 $\lambda_k=4\sin^2(k\pi h/2)/h^2=64\sin^2(k\pi/8)$，$k=1,2,3$：
$$\lambda_1=64\sin^2\frac{\pi}{8}=64\cdot\frac{2-\sqrt2}{4}=16(2-\sqrt2)\approx9.373,$$
$$\lambda_2=64\sin^2\frac{\pi}{4}=32,$$
$$\lambda_3=64\sin^2\frac{3\pi}{8}=16(2+\sqrt2)\approx54.627.$$
条件数
$$\kappa=\frac{16(2+\sqrt2)}{16(2-\sqrt2)}=\frac{2+\sqrt2}{2-\sqrt2}=\frac{(2+\sqrt2)^2}{4-2}=\frac{6+4\sqrt2}{2}=3+2\sqrt2\approx5.828.$$
渐近公式给出 $4/(\pi^2h^2)=4/(\pi^2/16)=64/\pi^2\approx6.48$。两者同阶，相对误差约 $11\%$；$N$ 太小，渐近公式只能给量级。

**方法小结**：小 $N$ 时用精确特征值；大 $N$ 时用 $\kappa\approx4/(\pi^2h^2)$。不要把 $1/h^2$ 的 $16$ 当成 $\kappa$，常数项在小规模下很显著。

### 4.9 D=4、N=32 的复杂度比值

**题目**：取 $D=4$、每维内部网格 $N=32$，忽略对数与常数。分别写出经典 CG 与量子 HHL+AA 的复杂度幂次，并计算二者的比值。

**解**：经典 $N^{D+1}$。逐次算：$N^5=32^5=33\,554\,432$。量子 $N^4=32^4=1\,048\,576$。比值
$$\frac{32^5}{32^4}=32.$$
即在这个规模下量子比经典少 $32$ 倍。若 $N=64$，比值变为 $64$；维数固定时，比值随 $N$ 线性增长。

**方法小结**：先比较幂次 $D+1$ 与 $4$，再代具体数。不要忘记经典端还有一个 $d=2D+1$ 的常数因子，它不改变幂次，但会影响小规模下的实际数值。

### 4.10 复杂度数值估计

**题目**：设 $N=10^6$，$\kappa=10^4$，$\varepsilon=10^{-3}$，$s=10$，$T_B=O(\log N)$。比较 HHL（振幅放大口径）与经典 Gauss 消元的复杂度量级。

**解**：HHL：
$$\frac{\kappa^2s^2\log N}{\varepsilon}=\frac{10^8\cdot100\cdot20}{10^{-3}}=2\times10^{14}.$$
经典 Gauss 消元：$O(N^3)=10^{18}$。比值 $10^{18}/(2\times10^{14})=5\times10^3$，即约三个半数量级的加速。

但注意这只是“查询次数”口径，未计入态制备与读出；若要求输出全部分量，加速会被 $\Theta(N)$ 的层析代价吃掉。

**方法小结**：估算 HHL 复杂度时，先算 $\kappa^2/\varepsilon$，再乘 $\log N$；与 $N^3$（稠密）或 $N\sqrt\kappa$（共轭梯度）比较，看指数差。

### 4.11 共轭梯度法的两步收敛

**题目**：设 $A=\operatorname{diag}(2,1)$，$b=(2,1)^T$，从 $x_0=0$ 出发用 CG 求解 $Ax=b$，验证两步收敛到真解。

**解**：真解 $x=(1,1)^T$。初残量 $r_0=b-Ax_0=(2,1)^T$，取 $p_0=r_0$。

第一步：
$$\alpha_0=\frac{r_0^Tr_0}{p_0^TAp_0}=\frac{5}{9},\qquad x_1=x_0+\alpha_0p_0=\begin{pmatrix}10/9\\5/9\end{pmatrix}.$$
新残量 $r_1=b-Ax_1=(-2/9,4/9)^T$，$r_1^Tr_1=20/81$。共轭方向
$$\beta_0=\frac{r_1^Tr_1}{r_0^Tr_0}=\frac{4}{81},\qquad p_1=r_1+\beta_0p_0=\begin{pmatrix}-10/81\\40/81\end{pmatrix}.$$
第二步：
$$\alpha_1=\frac{r_1^Tr_1}{p_1^TAp_1}=\frac{20/81}{1800/6561}=\frac{9}{10},\qquad x_2=x_1+\alpha_1p_1=\begin{pmatrix}1\\1\end{pmatrix}.$$
恰好等于真解。

**方法小结**：$n$ 维对称正定系统在精确算术下至多 $n$ 步收敛；本例 $n=2$，两步到位。条件数只影响“需要多少步才能把误差压到 $\varepsilon$”，不影响这个有限步上界。

## 5. 易错点与反例

### 5.1 相位与整数混写

**错**：$U|\psi\rangle=e^{2\pi ik}|\psi\rangle$。
**为什么错**：$e^{2\pi ik}=1$，这个式子等于说 $U|\psi\rangle=|\psi\rangle$，把相位信息全丢了。
**对**：$U|\psi\rangle=e^{2\pi i k/T}|\psi\rangle$，其中 $T=2^d$，$\varphi=k/T$。$k$ 是整数计数，$\varphi$ 是实数相位。

### 5.2 特征值当奇异值

**错**：对厄米矩阵写 $\lambda_j=\sigma_j$，或对一般矩阵写“特征值非负”。
**为什么错**：厄米矩阵的特征值可取负（如 $Z$ 的特征值 $\pm1$），奇异值一定非负；只有半正定时二者相等。
**对**：厄米时 $\sigma_j=|\lambda_j|$；一般矩阵的奇异值是 $A^\dagger A$ 特征值的算术平方根。

### 5.3 忘记归一化

**错**：说 HHL 输出 $A^{-1}b$。
**为什么错**：量子态必须单位化，且模长不可观测（命题：$c|x\rangle$ 与 $|x\rangle$ 是同一物理态）。
**对**：输出 $|x\rangle=A^{-1}b/\|A^{-1}b\|$；模长只能靠额外的幅度估计做后处理。

### 5.4 C 取大了 / 省略反计算

**错 1**：取 $C>\lambda_{\min}$。后果：$\sqrt{1-C^2/\lambda_j^2}$ 变成虚数，旋转不可实现。
**错 2**：省略 $\mathrm{QPE}^\dagger$。后果：相位寄存器与系统纠缠，系统约化密度矩阵是混合态，测辅助位后得不到纯态 $|x\rangle$。
**对**：$C\le\lambda_{\min}$，通常取等号以最大化成功概率；反计算一步不能省。

### 5.5 漏掉 κ

**错**：把单次 HHL 的复杂度写成 $O(1/\varepsilon)$。
**为什么错**：求逆把特征值误差放大 $1/\lambda_j$ 倍，最坏放大 $\kappa$ 倍（引理 2.12）。
**对**：单次 $O(\kappa/\varepsilon)$；直接测量 $O(\kappa^3/\varepsilon)$；AA 后 $O(\kappa^2/\varepsilon)$。

### 5.6 认为 HHL 能读出全部分量

**错**：“HHL 解出 $x$，所以能读出 $x_1,\dots,x_N$”。
**为什么错**：读出 $N$ 个分量需层析，代价 $\Theta(N)$，加速立刻消失。
**对**：HHL 适合后续还要对 $|x\rangle$ 做整体运算（如估计 $\langle x|M|x\rangle$）的场景，此时一次测量就能给出一个数。

### 5.7 AA 的常数 4 与 κ² 写成 κ

**错 1**：把 AA 迭代次数 $k=O(\kappa)$ 直接当成 QPE 次数，漏掉每次迭代的 4 次 QPE。
**错 2**：把成功概率写成 $P=\Theta(\kappa^{-1})$，从而把 AA 复杂度写成 $O(\kappa/\varepsilon)$。
**对**：$P=\Theta(\kappa^{-2})$，$k=O(\kappa)$，QPE 次数 $4k=O(\kappa)$，总复杂度 $O(\kappa^2/\varepsilon)$。

### 5.8 张量积规模算错

**错**：$D$ 维、每维 $N$ 个点，总规模算成 $ND$。
**为什么错**：两个 $N\times N$ 矩阵张量积得到 $N^2\times N^2$；$D$ 个张量积是 $N^D\times N^D$。规模是乘方，不是乘法。
**对**：规模 $N^D$，量子端只以 $\log N^D=D\log N$ 进入复杂度。

### 5.9 恢复公式符号写反

**错**：$u=e^{-p}w$。
**为什么错**：在标量情形 $a<0$、$w=e^{-p}u$，故 $u=e^{p}w$；写成 $e^{-p}$ 会把解压小，数值上“更稳定”，物理上完全错。
**对**：$u(T)=e^{p}w(T,p)$，$p\ge\max(0,\lambda_{\max}(H_1)T)$。判断符号的办法：$a<0$ 时 $w=e^{-p}e^{at}$，指数必须为正才能还原 $e^{at}$。

### 5.10 一维泊松误判有量子优势

**错**：看到 HHL 是“指数加速”，就认为一维泊松也有优势。
**为什么错**：一维 $\kappa=N^2$，经典 CG 为 $O(N^2\log N)$，量子为 $O(N^4\log N/\varepsilon)$，量子慢了 $N^2$ 倍。
**对**：量子优势要求 $D\ge4$；一维、二维没有优势，三维最多打平。

### 5.11 一阶与二阶格式的误差机制混淆

**错**：认为二阶格式一定“更准所以没有振荡”。
**为什么错**：二阶格式耗散小、色散占上风，间断两侧反而出现波纹；一阶格式耗散大，把间断抹平所以看不到振荡。“抹平”与“振荡”是两种不同的误差机制，不是精度高低的直接推论。

## 6. 考点清单

### 6.1 老师明示的考点

【课堂强调】下列条目老师当场推完，或明确说“重点”“必须会”：

1. **QPE 三步态演化与几何和求值**：写出 $|\psi_1\rangle,|\psi_2\rangle,|\psi_3\rangle$，并证明 $\sum_{k=0}^{T-1}e^{2\pi ik(\varphi-j/T)}=T\delta_{j,k_0}$。这是“必须能独立写出证明”的第一条。
2. **受控 $U$ 的块对角形式**：$U_c=\sum_k|k\rangle\langle k|\otimes U^k$，并能解释 $U^k=\prod_jU^{b_j2^j}$。
3. **厄米化构造** $\tilde A=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}$ 及“不失一般性”的论证。
4. **$\operatorname{spec}(\tilde A)=\{\pm\sigma_j(A)\}$ 的三行证明**。
5. **条件数 $\kappa=\sigma_{\max}/\sigma_{\min}$ 与厄米化不改变 $\kappa$**。
6. **为什么可以假设 $0<\lambda_j\le1$**：整体缩放只改变右端项的已知倍数，解方向不变。
7. **$|x\rangle=\sum_j(\beta_j/\lambda_j)|v_j\rangle$ 的谱展开**，指出“取倒数”发生在 $A^{-1}|v_j\rangle=\lambda_j^{-1}|v_j\rangle$。
8. **受控旋转**：$\sqrt{1-C^2/\lambda_j^2}|0\rangle+(C/\lambda_j)|1\rangle$ 的推导。
9. **为什么 $C\le\lambda_{\min}$**：开根号可行性 + 成功概率最优性两层。
10. **为什么必须做反计算**：解除纠缠、纯化解。
11. **复杂度 $O(\kappa^3/\varepsilon)$（重复）与 $O(\kappa^2/\varepsilon)$（振幅放大）**，以及少的是哪一个 $\kappa$。
12. **一维泊松离散**：三点格式、二阶精度、三对角 $A$、$\kappa\approx4/(\pi^2h^2)$。
13. **高维张量积**：$A=\sum_iI\otimes\cdots\otimes A\otimes\cdots\otimes I$，规模 $N^D$，$\kappa$ 与 $D$ 无关。
14. **薛定谔化**：由 $A=H_1+iH_2$、$w=e^{-p}u$ 推出 $i\partial_tw=(-iH_1\partial_p-H_2)w$，并说明 $H$ 厄米。
15. **恢复定理**：$p\ge\max(0,\lambda_{\max}(H_1)T)$ 时 $u(T)=e^{p}w(T,p)$，并解释 $e^p$ 的误差放大。

### 6.2 推断考点

【复习推断】以下内容老师用追问方式带过，属于“必须能口头解释为什么”的类型：

- QPE 的加性误差与查询次数 $O(1/\varepsilon)$ 的换算（例 4.2 的题型）。
- 成功概率 $P(1)=C^2\|A^{-1}b\|^2\ge\kappa^{-2}$ 的推导。
- 特征值误差到解向量误差的传播 $\|| \hat x\rangle-|x\rangle\|\le2\kappa\delta$。
- 二维不变子空间与 $\sin\theta=\sqrt P$ 的几何表示。
- Grover 算子的闭合形式 $G^k|\psi\rangle=(-1)^k[\sin((2k+1)\theta)|g\rangle+\cos((2k+1)\theta)|f\rangle]$。
- CG 收敛界推出 $k=O(\sqrt\kappa\log(1/\varepsilon))$。
- 源项齐次化的增广矩阵构造。

### 6.3 题型标签与答题模板

- **【证明题】**：QPE 几何和；$\operatorname{spec}(\tilde A)=\{\pm\sigma_j\}$；受控旋转可实现；恢复定理标量情形。模板：写清条件 → 写出关键恒等式 → 分情况讨论 → 收尾。
- **【计算题】**：给定 $d$ 与 $\varepsilon$ 求比特数/查询次数；给定 $2\times2$ 矩阵求 $\tilde A$ 的谱与 $\kappa$；给定 $\kappa$、$P$ 求 AA 迭代次数。
- **【复杂度题】**：先写单次 QPE 单价，再写重复/放大次数，最后相乘；比较时先比幂次再代数值。
- **【概念题】**：HHL 的三条输入假设；为什么模长不可观测；为什么一维泊松没有量子优势；为什么非线性不能照搬。

## 7. 三分钟自测

**1. 写出 QPE 的三步态，并指出哪一步用到了“$|\psi\rangle$ 是特征向量”。**

答：$|\psi_1\rangle=\frac{1}{\sqrt T}\sum_k|k\rangle|\psi\rangle$；$|\psi_2\rangle=\frac{1}{\sqrt T}\sum_ke^{2\pi i\varphi k}|k\rangle|\psi\rangle$；$|\psi_3\rangle=|k_0\rangle|\psi\rangle$。第二步用到，因为只有特征向量才满足 $U^k|\psi\rangle=e^{2\pi i\varphi k}|\psi\rangle$。

**2. 证明 $\sum_{k=0}^{T-1}e^{2\pi ik(\varphi-j/T)}=T\delta_{j,k_0}$（$\varphi=k_0/T$）。**

答：公比 $q=e^{2\pi i(\varphi-j/T)}$。$j=k_0$ 时 $q=1$，每项为 $1$，和为 $T$；$j\ne k_0$ 时 $q\ne1$，且 $q^T=e^{2\pi i(k_0-j)}=1$，故分子 $1-q^T=0$，和为 $0$。

**3. 为什么要假设 $A$ 厄米？给出 $\tilde A$ 的构造，并证明 $\operatorname{spec}(\tilde A)=\{\pm\sigma_j(A)\}$。**

答：酉算符特征值模为 $1$，而 $A$ 的特征值一般不是；厄米化后 $e^{2\pi i\tilde A}$ 才是酉的。$\tilde A=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix}$，分块转置得 $\tilde A^\dagger=\tilde A$。谱的证明：由 SVD，$Av_j=\sigma_ju_j$，$A^\dagger u_j=\sigma_jv_j$；作用在 $(v_j;\pm u_j)^T$ 上得 $(\pm\sigma_jv_j;\sigma_ju_j)=\pm\sigma_j(v_j;\pm u_j)^T$，故 $\pm\sigma_j$ 都是特征值，共 $2N$ 个。

**4. 受控旋转把 $|\lambda_j\rangle|0\rangle$ 变成什么？为什么要求 $C\le\lambda_{\min}$？**

答：变成 $|\lambda_j\rangle(\sqrt{1-C^2/\lambda_j^2}|0\rangle+(C/\lambda_j)|1\rangle)$。要求 $C\le\lambda_j$ 对所有 $j$ 成立，否则根号内为负、角度为虚数；同时成功概率 $P=C^2\|A^{-1}b\|^2$ 随 $C$ 增大，故取上界 $C=\lambda_{\min}$。

**5. 为什么第三步必须做 $\mathrm{QPE}^\dagger$？不做会怎样？**

答：不做则相位寄存器与系统、辅助位纠缠，系统的约化密度矩阵是混合态；测辅助位后系统不是纯态，得不到 $|x\rangle$。反计算把寄存器复位为 $|0^d\rangle$，使张量积分离。

**6. 推导直接测量与振幅放大的复杂度，说明少的是哪一个 $\kappa$。**

答：$P=\Theta(\kappa^{-2})$。直接测量需 $O(1/P)=O(\kappa^2)$ 次运行，每次 QPE $O(\kappa/\varepsilon)$，总 $O(\kappa^3/\varepsilon)$。AA 需 $k=O(1/\sqrt P)=O(\kappa)$ 次迭代，每次 4 次 QPE，总 $O(\kappa)\cdot O(\kappa/\varepsilon)=O(\kappa^2/\varepsilon)$。少的是“重复次数”里的一个 $\kappa$：从 $\kappa^2$ 降到 $\kappa$。

**7. 一维泊松的条件数是多少？为什么没有量子优势？高维呢？**

答：$\lambda_k=\frac{4}{h^2}\sin^2\frac{k\pi h}{2}$，$\lambda_{\max}\approx4/h^2$，$\lambda_{\min}\approx\pi^2$，故 $\kappa\approx4/(\pi^2h^2)=O(N^2)$。经典 CG 为 $O(N^2\log N)$，量子为 $O(N^4\log N/\varepsilon)$，量子在 $N$ 上多出 $N^2$，故没有优势。$D$ 维规模 $N^D$、$\kappa$ 仍为 $O(N^2)$，经典 $O(N^{D+1}\log N)$，量子 $O(N^4\log N/\varepsilon)$，只有 $D\ge4$ 量子才赢。

**8. 由 $A=H_1+iH_2$、$w=e^{-p}u$ 推导薛定谔化方程；恢复定理为什么取 $p\ge\max(0,\lambda_{\max}(H_1)T)$？$e^p$ 有什么副作用？**

答：$\partial_tw=e^{-p}Au=Aw$，$\partial_pw=-w$，故 $w=-\partial_pw$，代入 $Aw=(H_1+iH_2)w$ 得 $\partial_tw=-H_1\partial_pw+iH_2w$；乘以 $i$ 得 $i\partial_tw=(-iH_1\partial_p-H_2)w$。算子 $-iH_1\partial_p-H_2$ 厄米（$H_1,H_2$ 厄米，$\partial_p$ 反厄米），故为薛定谔型。每个特征分量的波包以速度 $\lambda_j$ 在 $p$ 方向平移；取 $p$ 大于所有分量在时间 $T$ 内的位移，才能保证 $|p-\lambda_jT|=p-\lambda_jT$，从而 $u=e^pw$。副作用是 $e^p$ 会放大 $w$ 的误差，故 $p$ 取到刚够即可。

<!-- 关键词：量子相位估计 QPE quantum phase estimation、量子傅里叶变换 QFT、HHL 算法 Harrow-Hassidim-Lloyd、厄米化 Hermitianization、条件数 condition number kappa、奇异值分解 SVD、受控旋转 controlled rotation、反计算 uncompute、成功概率 success probability、振幅放大 amplitude amplification、Grover 迭代 Grover iteration、共轭梯度法 CG、泊松方程 Poisson equation、中心差分 central difference、三对角矩阵 tridiagonal matrix、维数灾难 curse of dimensionality、张量积 tensor product、薛定谔方程 Schrödinger equation、薛定谔化 Schrödingerisation、酉演化 unitary evolution、恢复定理 recovery theorem、源项齐次化 homogenization、Carleman 线性化、量子优势 quantum advantage、稀疏矩阵 sparse matrix、态制备 state preparation、ℓ2 范数、加性误差 additive error -->
