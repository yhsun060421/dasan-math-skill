# 第11章 三层格式与 Du Fort–Frankel 格式

> 适用课程：微分方程数值解 ｜ 对应：第14次课（第11周·周四第6–7节）｜ 关键词：三层显式格式、Richardson 格式、局部截断误差、实心十字架、辅助变量、放大矩阵、谱半径、von Neumann 必要条件、Du Fort–Frankel 格式、空心十字架、条件相容、无条件稳定

## 0. 本章地图

本讲把时间离散从「两层」推进到「三层」。两层格式里，一个标量放大因子就能判定稳定性；三层格式里，$u_j^{n+1}$ 同时依赖 $u_j^{n}$ 与 $u_j^{n-1}$，当前状态不再是一个网格函数，而是「相邻两层」组成的一对，于是放大因子（amplification factor）升级成 $2\times2$ 的放大矩阵（amplification matrix），判据「$|G|\le 1$」升级成「谱半径（spectral radius）$\rho(G)\le 1$」。

整条知识链是：先用**时间中心差商**造出 Richardson 格式（三层显式、实心十字架模板）→ 用三步法算出它的局部截断误差，发现时间、空间都是二阶 → 引入**辅助变量**把三层标量格式升维成两层向量格式，写出三个 $2\times2$ 系数矩阵 → 代入 Fourier 模态得到放大矩阵 → 算特征值，发现两根之积恒为 $-1$，必有一根跑出单位圆，从而判定 Richardson **无条件不稳定** → 用「挖去中心点」的办法把它改成 Du Fort–Frankel 格式，换来**无条件稳定**，代价是**条件相容**。

本讲的三个「无条件」必须分清：Richardson 是「无条件二阶」（只讲精度，不讲稳定）；DF 是「无条件稳定」（对任意网格比都稳定，但**不**无条件相容）；而两者的收敛性都要靠 Lax 等价定理（相容 + 稳定 $\Leftrightarrow$ 收敛）来兜底。

**符号约定**

| 记号 | 含义 |
|---|---|
| $u_t=a u_{xx},\ a>0$ | 常系数扩散方程，$x\in\mathbb{R}$，$t>0$ |
| $x_j=j\Delta x,\ t_n=n\Delta t$ | 均匀网格 |
| $u_j^n$ | $u(x_j,t_n)$ 的数值近似 |
| $\mu=\Delta t/\Delta x^2$ | 网比（mesh ratio），本章核心压缩记号 |
| $\theta=\omega\Delta x$ | 无量纲波数，$\omega$ 为波数 |
| $S=\sin^2(\theta/2)$ | 出现在 Richardson 特征值中的非负参数 |
| $v_j^n,\ \vec P_j^n=(u_j^n,v_j^n)^T$ | 辅助变量与向量型网格函数 |
| $G(\theta)$ | 放大矩阵 |
| $\rho(G)$ | 谱半径（特征值模的最大值） |
| $T_j^n$ | 局部截断误差（local truncation error） |

【覆盖说明】本讲义覆盖第14次课全部 27 页、10 章的内容。课堂在第 8.2 节算出 DF 的放大矩阵后下课（录音 105:06），谱半径估计与无条件稳定的严格证明由讲义补证，文中标注「讲义补证」。

## 1. 核心概念

### 1.1 两层格式的回顾与三层时间中心差

**人话**：两层格式只用「现在」和「下一步」两层信息；三层格式额外借用「上一步」，用对称差商把时间一阶导逼近到二阶，代价是手里必须同时握住两个旧层。

**严格设定**：考虑常系数扩散方程
$$u_t=a u_{xx},\qquad a>0,\quad x\in\mathbb{R},\quad t>0,$$
取均匀网格 $x_j=j\Delta x$，$t_n=n\Delta t$，记 $u_j^n\approx u(x_j,t_n)$。

同一个差商
$$\frac{u_j^{n+1}-u_j^n}{\Delta t}$$
可以有两种解释：把它看成对 $u_t(x_j,t_n)$ 的逼近，就是显式 Euler（一阶）；看成对 $u_t(x_j,t_{n+1})$ 的逼近，就是隐式 Euler（一阶）。分子相同、分母相同，区别只在「站在哪一层解释它」。老师把两行并排写在投影上，特意说明「只看左边这一部分，实际上是一模一样的」（录音 05:36）。

**第三个差商**就是本讲的起点——时间中心差商：
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}.$$
它跳过 $n$ 层，直接拿 $n+1$ 与 $n-1$ 两层相减。把真解在 $t_n$ 处展开：
$$u(x_j,t_{n+1})=u+\Delta t\,u_t+\frac{\Delta t^2}{2}u_{tt}+\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}+O(\Delta t^5),$$
$$u(x_j,t_{n-1})=u-\Delta t\,u_t+\frac{\Delta t^2}{2}u_{tt}-\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}+O(\Delta t^5),$$
其中所有导数都取在 $(x_j,t_n)$。两式相减，偶次项 $u,\ u_{tt},\ u_{tttt}$ 全部抵消，奇次项加倍：
$$u(x_j,t_{n+1})-u(x_j,t_{n-1})=2\Delta t\,u_t+\frac{\Delta t^3}{3}u_{ttt}+O(\Delta t^5).$$
两边除以 $2\Delta t$：
$$\frac{u(x_j,t_{n+1})-u(x_j,t_{n-1})}{2\Delta t}=u_t+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^4).$$

这就是「二阶」的来源：一阶导数被对称差商逼近，误差首项是 $\dfrac{\Delta t^2}{6}$ 乘三阶导 $u_{ttt}$。老师概括为「时间上的一个中心差商，它是对时间一阶导的二阶逼近」（录音 14:37）。

**最小例子**：若 $u(x,t)=e^{-at}\sin x$（它是 $u_t=au_{xx}$ 的解），则 $u_{ttt}=-a^3e^{-at}\sin x$，时间中心差商的误差首项为 $-\dfrac{a^3\Delta t^2}{6}e^{-at}\sin x$，只要 $\Delta t$ 减半，误差降到四分之一。

**常见误解**：以为「层数越多精度越高」。层数本身不给精度，精度由 Taylor 展开中首个未被抵消的项决定；层数多只意味着**起步数据多一个**。另一个误解是把 $\mu=\Delta t/\Delta x^2$ 与 $\Delta t/\Delta x$ 混为一谈——前者量纲是「长度的负二次方」，后者无量纲，本章的相容性讨论恰恰卡在这两个比值的阶上。

### 1.2 Richardson 格式与实心十字架模板

空间方向仍站在 $t_n$，用最熟悉的三点中心差：
$$u_{xx}(x_j,t_n)\approx\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}.$$

把时间中心差与空间中心差拼在同一个方程 $u_t=au_{xx}$ 上，得到 **Richardson 格式（Richardson scheme）**：
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\,\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}.$$

把分母乘过去，解出 $u_j^{n+1}$：
$$u_j^{n+1}=u_j^{n-1}+2a\mu\left(u_{j+1}^n-2u_j^n+u_{j-1}^n\right),\qquad \mu=\frac{\Delta t}{\Delta x^2}.$$

**为什么叫「三层显式格式」**：时间指标出现 $n-1,\ n,\ n+1$ 三层；解出 $u_j^{n+1}$ 后，右端只含 $n$ 层与 $n-1$ 层的已知值，不需要解线性方程组，所以是显式的。

**模板**：时间取 $n+1$、$n$、$n-1$ 三行，空间取 $j-1,\ j,\ j+1$ 三列，共五个节点 $(j,n+1)$、$(j-1,n)$、$(j,n)$、$(j+1,n)$、$(j,n-1)$，横纵虚线连成十字，中心 $(j,n)$ 被真正用到（$-2u_j^n$ 这一项），所以叫**实心十字架**。老师一边画一边解释：中心点是实的，不是空的（录音 08:43）。这个叫法不是装饰——Du Fort–Frankel 格式恰好把中心点挖掉，那时它就变成「空心十字架」，两个格式的区别一眼就能从模板上看出来。

【课堂强调】三层格式需要**两个起步层** $u^0$ 与 $u^1$。$u^0$ 由初值给出；$u^1$ 必须另用一个两层格式（例如显式 Euler 或 Crank–Nicolson）单独算出来，不能把 $n=0$ 直接代进三层公式——那会出现 $u^{-1}$，而 $u^{-1}$ 没有定义。

【补充】术语正名：是 **Richardson（理查森）**，不是转写稿里的 reaction、recharge、retraction；是 **Du Fort–Frankel**，不是 do falt franco、two ford Frank；稳定性判据叫 **von Neumann 条件**，不是「公纽曼／工程化条件」。检索时以规范拼写为准。

### 1.3 三层格式为什么需要辅助变量

先看最一般的线性常系数标量三层格式：
$$\sum_{s=-1}^{1}A_s^{(1)}u_{j+s}^{n+1}=\sum_{s=-1}^{1}A_s^{(0)}u_{j+s}^{n}+\sum_{s=-1}^{1}A_s^{(-1)}u_{j+s}^{n-1},\qquad \forall j,\ \forall n,$$
其中 $A_s^{(k)}$ 为常数。这个写法把「第 $n+1$ 层」「第 $n$ 层」「第 $n-1$ 层」各自的系数分开列。Richardson 格式就是它的一个具体实例：
$$A_0^{(1)}=1,\quad A_{\pm1}^{(1)}=0;\qquad A_0^{(0)}=-4a\mu,\quad A_{\pm1}^{(0)}=2a\mu;\qquad A_0^{(-1)}=-1,\quad A_{\pm1}^{(-1)}=0.$$

**问题**：给定 $u^n$ 与 $u^{n-1}$，格式能算出 $u^{n+1}$，但算完之后「当前状态」变成 $u^{n+1}$ 与 $u^n$——旧的那一层 $u^{n-1}$ 必须被记住。如果只盯着单个 $u^n$，映射 $u^n\mapsto u^{n+1}$ 根本不封闭，因为右端还挂着 $u^{n-1}$。

**定义 3.1（辅助变量与向量网格函数）**：令
$$v_j^n:=u_j^{n-1},\qquad \vec P_j^n:=\begin{pmatrix}u_j^n\\ v_j^n\end{pmatrix}=\begin{pmatrix}u_j^n\\ u_j^{n-1}\end{pmatrix}.$$
称 $v_j^n$ 为**辅助变量**（auxiliary variable），$\vec P_j^n$ 为**向量型网格函数**。它的第一个分量是「现在」，第二个分量是「刚才」；两层历史被压进一个向量。

这个定义的巧妙之处在于「挪一层」：本来 $v_j^n$ 是第 $n$ 层的量，但它装的是第 $n-1$ 层的 $u$。形式上看，所有信息都挂在第 $n$ 层，三层格式就被伪装成了两层。老师提醒这是「虚拟的变量」（录音 23:52）：$v$ 不是新的物理量，只是把旧时间层改了个名字。

### 1.4 从标量三层到向量两层

把 $v_j^n=u_j^{n-1}$ 代回 Richardson 格式。原式右端的 $u_j^{n-1}$ 正好是 $v_j^n$，于是
$$u_j^{n+1}=v_j^n+2a\mu\left(u_{j+1}^n-2u_j^n+u_{j-1}^n\right).\tag{3.2}$$
但只有这一个方程还不够：右端出现了 $v_j^n$，而 $v$ 自己也要往前走一层。按定义 $v_j^{n+1}=u_j^n$，这就是第二个方程：
$$v_j^{n+1}=u_j^n.\tag{3.3}$$
(3.2) 是「原来的格式」，(3.3) 是「辅助变量的定义往后挪一层」。两式联立，就是一个关于向量 $\vec P_j^n$ 的两层格式。老师把这一步称为「把三层本身标量的三层写成向量型的双层格式」（录音 25:15）。

**两条稳定性定义的等价**：三层格式的稳定性写作
$$\|u^n\|_2^2\le K_1\left(\|u^0\|_2^2+\|u^1\|_2^2\right),\qquad \forall n,$$
向量两层格式的稳定性写作
$$\|\vec P^n\|_2^2\le K_2\|\vec P^0\|_2^2,\qquad \forall n,$$
其中
$$\|\vec P^n\|_2^2=\|u^n\|_2^2+\|v^n\|_2^2=\|u^n\|_2^2+\|u^{n-1}\|_2^2.$$
两者的右端只差一个常数因子，而 $\|\vec P^0\|_2^2=\|u^0\|_2^2+\|u^{-1}\|_2^2$，$u^{-1}$ 与 $u^1$ 由同一个起步格式产生，模长可比。所以「三层标量稳定」与「两层向量稳定」是同一件事（录音 32:21）。

【课堂强调】这一步是整个三层理论的支点：从此可以彻底忘掉三层，只研究一个两层向量格式。

### 1.5 向量模态解与放大矩阵

仿照标量情形，设
$$\vec P_j^n=\hat{\vec P}^n e^{i\omega x_j},\qquad \omega\in\mathbb{R},\quad \hat{\vec P}^n\in\mathbb{C}^2,$$
其中 $\hat{\vec P}^n$ 是第 $n$ 层的向量振幅，$e^{i\omega x_j}$ 是波数为 $\omega$ 的简谐波。标量时前面的常数因子 $1/\sqrt{2\pi}$ 可以省略，因为它在稳定性比值里会约掉；向量情形同样省略。

代入 $\vec P_j^{n+1}=A_0\vec P_j^n+A_1\vec P_{j+1}^n+A_{-1}\vec P_{j-1}^n$。注意
$$x_{j+1}=x_j+\Delta x,\quad x_{j-1}=x_j-\Delta x,\qquad e^{i\omega x_{j+1}}=e^{i\theta}e^{i\omega x_j},\quad e^{i\omega x_{j-1}}=e^{-i\theta}e^{i\omega x_j},$$
其中 $\theta:=\omega\Delta x$。每个节点都含公因子 $e^{i\omega x_j}$，约去后
$$\hat{\vec P}^{n+1}=\left(A_0+e^{i\theta}A_1+e^{-i\theta}A_{-1}\right)\hat{\vec P}^n.$$
括号里的矩阵就是**放大矩阵**（amplification matrix，也叫增长矩阵）：
$$G(\theta)=A_0+e^{i\theta}A_1+e^{-i\theta}A_{-1}.$$

标量时 $G$ 是一个数，$|\hat u^{n+1}|=|G|\,|\hat u^n|$，$|G|\le1$ 就是稳定；现在 $G$ 是 $2\times2$ 矩阵，$\hat{\vec P}^n=G^n\hat{\vec P}^0$，要控制的是矩阵幂的范数 $\|G^n\|$，而不是单个特征值。

### 1.6 谱半径、谱范数与 von Neumann 必要条件

这里有两个概念必须分清：

- $\|G\|_2$ 是**谱范数**（spectral norm，最大奇异值），它控制「一次乘法的最大拉伸」；
- $\rho(G)$ 是**谱半径**（spectral radius，特征值模的最大值），它控制「长期增长的底率」。

对一般矩阵 $\rho(G)\le\|G\|_2$，但两者可以差得很远。

**稳定性的准确定义**：向量型两层格式具有 $L^2$ 模稳定性，当且仅当存在 $K>0$（可能与 $T$ 有关），使得当 $\Delta t$ 充分小时
$$\|G^n\|_{2,M}\le K,\qquad \forall n\ (n\Delta t\le T),\ \forall\omega,$$
其中 $\|G\|_{2,M}=\max_{x\ne0}\dfrac{\|Gx\|_{2,M}}{\|x\|_{2,M}}=\sqrt{\rho(G^HG)}$。

**von Neumann 必要条件**：当 $\Delta t$ 适当小时，
$$\rho(G)\le 1+C\Delta t,\qquad \forall\omega,$$
$C>0$ 与 $\Delta t$、$K$ 无关。若 $G$ 中没有显式出现 $\Delta t$，则取 $C=0$，化为严格条件 $\rho(G)\le1$。

**逻辑方向**（这是本章最要紧的一句话）：
$$\rho(G)>1\ \Longrightarrow\ \text{一定不稳定};\qquad \rho(G)\le1\ \not\Longrightarrow\ \text{稳定}.$$
前一个方向是充分的（能判死），后一个方向只是必要条件（不能判活）。两层标量格式里 von Neumann 条件是充要的；三层格式化成向量两层后，它只是必要条件。老师原话：「第二步我只是判断稳定性的必要条件，就不像我们以前标量的形式……但现在就没那么简单了」（录音 34:03）。充分性需要额外条件，例如 $G$ 可对角化且特征向量矩阵条件数有界（Kreiss 定理那一类结论），本讲不展开。

**为什么谱半径不是「最大元素」**：以 Richardson 的 $G=\begin{pmatrix}-8a\mu S&1\\1&0\end{pmatrix}$ 为例，元素最大是 $1$，若把它当增长因子会误判「最多等于一」。实际长期增长率由特征值决定：若 $G$ 可对角化，$G^n=V\Lambda^nV^{-1}$，增长由 $|\lambda_{\max}|$ 即 $\rho(G)$ 控制；元素大小只影响「一步之内的瞬态」，不影响渐近增长率。

### 1.7 Du Fort–Frankel 的修正思路与空心十字架

**病根**：Richardson 的放大矩阵行列式为 $-1$，因为 $G$ 的右下角是 $0$、左下角是 $1$，而左上角的 $-8a\mu S$ 改变不了行列式。行列式为 $-1$ 意味着两个特征值之积为 $-1$：一个进去，另一个必然出来。

**修正**：把空间差分里的中心项 $-2u_j^n$ 替换成 $-(u_j^{n+1}+u_j^{n-1})$。老师原话：「我把 $2u_j^n$ 去替换我蓝色 $2u_j^n$ 的部分」（录音 66:37）。替换后
$$u_{j+1}^n-(u_j^{n+1}+u_j^{n-1})+u_{j-1}^n,$$
中心节点 $(j,n)$ 从模板里消失，模板只剩四个臂：上 $(j,n+1)$、下 $(j,n-1)$、左 $(j+1,n)$、右 $(j-1,n)$，称为**空心十字架**。老师在黑板上把中心点打了一个叉，说「中间这个人被我挖掉了，就根本就没用了」（录音 69:17）。

**效果**：$u_j^{n+1}$ 在方程左右两边都出现，移项后左端产生 $(1+2a\mu)$ 因子；正是这个因子把行列式从 $-1$ 拉回 $(-1,1)$ 内。

### 1.8 两层与三层格式的三点对照

【补充】把两层格式与三层格式放在一起对照，能看清「升维」到底改变了什么：

| 对照项 | 两层格式（显式/隐式 Euler、Crank–Nicolson） | 三层格式（Richardson、Du Fort–Frankel） |
|---|---|---|
| 起步数据 | 只需 $u^0$ | 需 $u^0$ 与 $u^1$，$u^1$ 另外算 |
| 稳定性工具 | 标量放大因子 $G$，判据 $\lvert G\rvert\le1$ | 放大矩阵 $G(\theta)$，判据 $\rho(G)\le1$（且需补范数估计） |
| von Neumann 条件 | 充要 | 只是必要条件 |

第一行是「实现成本」，第二行是「分析成本」，第三行是「结论强度」。三层格式多出来的那一层，同时在这三处加了成本；而它换来的好处是时间方向可以做到二阶且保持显式——这正是 Richardson 格式当初诱人的地方，也是它最终失败的地方。


## 2. 定理、公式与适用条件

### 2.1 局部截断误差的定义与三步法

**定义 2.1（局部截断误差与阶）**：设 $u(x,t)$ 是原方程的光滑真解。把真解代进数值格式，等式一般不再成立，差出来的量就是局部截断误差。若存在常数 $C>0$ 与 $p>0,\ q>0$，使得当 $\Delta t,\Delta x\to0$ 时
$$\max_{j,n}\left|T_j^n\right|\le C\left(\Delta t^p+\Delta x^q\right),$$
则称格式在时间方向有 $p$ 阶精度、空间方向有 $q$ 阶精度；若 $p=q$，统称 $p$ 阶格式。若进一步 $T_j^n\to0$，称格式与方程**相容**（consistent）。

对 Richardson 格式，
$$T_j^n=\frac{u(x_j,t_{n+1})-u(x_j,t_{n-1})}{2\Delta t}-a\,\frac{u(x_{j+1},t_n)-2u(x_j,t_n)+u(x_{j-1},t_n)}{\Delta x^2}.$$

**三步法**（老师把做法压成三句话，录音 10:28）：

1. **必须把格式写成「差商逼近导数」的形式**，即保留 $\dfrac{1}{2\Delta t}$ 与 $\dfrac{1}{\Delta x^2}$ 的归一化；
2. **把所有项移到等号同一边**；
3. **用真解替换数值解，并在同一个点 $(x_j,t_n)$ 做 Taylor 展开**。

三步的顺序不能颠倒，尤其是第一步。

**为什么不能先做等价变形**：如果先把 $2\Delta t$ 乘到右边，得到 $u_j^{n+1}=u_j^{n-1}+2a\mu(\cdots)$，再去算截断误差，「最后的阶就不太对」（录音 10:28）。原因不在数学而在归一化：截断误差是「每单位时间」的残差，必须除以 $2\Delta t$ 才是 $u_t$ 的量纲。乘过 $2\Delta t$ 之后残差带了一个 $\Delta t$ 因子，Taylor 展开的首项阶数会整体漂移，得到的不是原来那个 $T_j^n$。

### 2.2 时间与空间的二阶展开

先把时间方向算完。在 $(x_j,t_n)$ 处展开，取到四阶：
$$u(x_j,t_{n+1})=u+\Delta t\,u_t+\frac{\Delta t^2}{2}u_{tt}+\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}+O(\Delta t^5),$$
$$u(x_j,t_{n-1})=u-\Delta t\,u_t+\frac{\Delta t^2}{2}u_{tt}-\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}+O(\Delta t^5).$$
相减、除以 $2\Delta t$：
$$\frac{u(x_j,t_{n+1})-u(x_j,t_{n-1})}{2\Delta t}=u_t+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^4).\tag{①}$$
老师在黑板上把 $\dfrac{\Delta t^3}{6}u_{ttt}$ 这一项圈了出来，因为它是「除完 $2\Delta t$ 之后仍然留下」的唯一三阶项，也是后面主项的来源（录音 12:20）。

空间方向是同构的计算，只是把 $\Delta t$ 换成 $\Delta x$、把 $t$ 换成 $x$：
$$u(x_{j+1},t_n)=u+\Delta x\,u_x+\frac{\Delta x^2}{2}u_{xx}+\frac{\Delta x^3}{6}u_{xxx}+\frac{\Delta x^4}{24}u_{xxxx}+O(\Delta x^5),$$
$$u(x_{j-1},t_n)=u-\Delta x\,u_x+\frac{\Delta x^2}{2}u_{xx}-\frac{\Delta x^3}{6}u_{xxx}+\frac{\Delta x^4}{24}u_{xxxx}+O(\Delta x^5).$$
相加，一阶与三阶项抵消：
$$u_{j+1}-2u_j+u_{j-1}=\Delta x^2\,u_{xx}+\frac{\Delta x^4}{12}u_{xxxx}+O(\Delta x^6).$$
除以 $\Delta x^2$：
$$\frac{u(x_{j+1},t_n)-2u(x_j,t_n)+u(x_{j-1},t_n)}{\Delta x^2}=u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta x^4).\tag{②}$$

老师在课上没有重推这一步，只说「空间上的我们讲过很多次了，具体过程略过……这个应该布置过作业的」（录音 15:40）。但推导逻辑与时间方向逐字对应：对称、偶次项保留、误差首项是 $\dfrac{\Delta x^2}{12}$ 乘四阶导。

### 2.3 用方程约去主项

把 ① 减去 $a$ 乘 ②，得到
$$T_j^n=\left(u_t+\frac{\Delta t^2}{6}u_{ttt}\right)-a\left(u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}\right)+O(\Delta t^4+\Delta x^4).$$
关键的一步：原方程 $u_t=au_{xx}$ 告诉我们括号里那一项恒等于零。这不是「忽略」，而是「用方程消去」。老师强调：「PDE 告诉你 $u_t$ 等于 $au_{xx}$，所以这两项就约掉了」（录音 17:38）。于是
$$T_j^n=\frac{\Delta t^2}{6}u_{ttt}-a\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4).$$
时间主项是 $\Delta t^2$ 阶，空间主项是 $\Delta x^2$ 阶，所以 Richardson 格式在时间、空间都是**二阶**。

**「无条件二阶」的确切含义**：老师用了一个很容易被误解的说法：「它是一个无条件的时空的二阶」（录音 18:35）。这里的「无条件」指的是**精度阶数**——不管 $\Delta t/\Delta x$ 取什么比值，只要 Taylor 展开成立，主项就是这两个；它**不是**说格式无条件稳定。恰恰相反，后文会证明它无条件不稳定。这两个「无条件」必须在脑子里分开。

**把主项统一为同一个导数**：由 $u_t=au_{xx}$，对 $x$ 求两次导：
$$u_{tt}=a\,u_{xxt}=a\,(u_t)_{xx}=a\,(au_{xx})_{xx}=a^2u_{xxxx},$$
同理
$$u_{ttt}=a^3u_{6x}.$$
代回 $T_j^n$，前两项都变成 $u_{xxxx}$ 的倍数：
$$T_j^n=a^2\frac{\Delta t^2}{6}u_{xxxx}-a\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4)=a\left(\frac{a\Delta t^2}{6}-\frac{\Delta x^2}{12}\right)u_{xxxx}+O(\Delta t^4+\Delta x^4).$$

**注（主项可以相消吗）**：上式说明，若特意取 $\dfrac{a\Delta t^2}{6}=\dfrac{\Delta x^2}{12}$，即 $\Delta t^2=\dfrac{\Delta x^2}{2a}$，则 $u_{xxxx}$ 主项相消，格式会「多出一阶」。但这只是精度上的巧合：后文的谱半径计算与 $\Delta t,\Delta x$ 的具体取值无关，只要 $\theta\ne0$ 就有一根特征值模大于一，格式照样不稳定。精度再高，算几步就发散，仍然不能用。这是本讲最值得记住的一句话：**精度不能救稳定性**。

把 2.1 节的定义式、2.2 节的 ①② 与本节结果连起来看，Richardson 格式的「性价比」似乎很高：显式、时空都二阶、模板对称。正因为看起来太漂亮，老师才在下一段立刻泼冷水：「接下来就说对它进行理论分析了，是局部截断误差还有稳定性」（录音 09:59）。局部截断误差已经过关，真正的考验是稳定性。

### 2.4 系数矩阵的逐行组装

把 (3.2)、(3.3) 写成矩阵。左边是
$$\vec P_j^{n+1}=\begin{pmatrix}u_j^{n+1}\\ v_j^{n+1}\end{pmatrix}.$$
右边按邻居分成三块——$j$、$j+1$、$j-1$，每块乘一个 $2\times2$ 矩阵。

**先填 $A_0$（$j$ 块）**：第一行来自 (3.2)。右端含 $v_j^n$（系数 $1$）、$u_j^n$（系数 $-4a\mu$），不含 $u_{j+1}^n$ 与 $u_{j-1}^n$（它们在别的块里）。所以 $A_0$ 的第一行是 $(-4a\mu,\ 1)$：第一列配 $u_j^n$，第二列配 $v_j^n$。第二行来自 (3.3)：$v_j^{n+1}=u_j^n$，对 $u_j^n$ 的系数是 $1$，对 $v_j^n$ 的系数是 $0$。所以第二行是 $(1,\ 0)$。合起来
$$A_0=\begin{pmatrix}-4a\mu&1\\ 1&0\end{pmatrix}.$$

**再填 $A_1$（$j+1$ 块）**：第一行只有 $u_{j+1}^n$ 的系数 $2a\mu$，没有 $v_{j+1}^n$，所以第一行是 $(2a\mu,\ 0)$；第二行完全不涉及 $j+1$，是 $(0,\ 0)$。因此
$$A_1=\begin{pmatrix}2a\mu&0\\ 0&0\end{pmatrix}.$$
同理 $A_{-1}=A_1$。

最终
$$\vec P_j^{n+1}=\begin{pmatrix}-4a\mu&1\\ 1&0\end{pmatrix}\begin{pmatrix}u_j^n\\ v_j^n\end{pmatrix}+\begin{pmatrix}2a\mu&0\\ 0&0\end{pmatrix}\begin{pmatrix}u_{j+1}^n\\ v_{j+1}^n\end{pmatrix}+\begin{pmatrix}2a\mu&0\\ 0&0\end{pmatrix}\begin{pmatrix}u_{j-1}^n\\ v_{j-1}^n\end{pmatrix}.$$

老师在黑板上一路点着系数填：「第一个方程就把矩阵第一行的系数全部填出来……第二个方程本质上是 $v$ 的定义，只有 $u$ 点有一个系数一」（录音 28:28）。

**结构要点**：$A_0$ 的第二行是 $(1,\ 0)$，它把「上一层」原封不动地搬到「这一层」；$A_1$、$A_{-1}$ 的第二行全零，因为空间邻居只影响 $u$，不影响辅助变量 $v$。记住这个结构，后面写 Du Fort–Frankel 的矩阵时就能直接对照：那里只有 $A_0$ 的第一行与 $B$ 阵变了，骨架完全一样。

### 2.5 放大矩阵的显式计算

把 $\vec P_j^n=\hat{\vec P}^ne^{i\omega x_j}$ 代进矩阵形式的格式。先算 $e^{i\theta}A_1+e^{-i\theta}A_{-1}$。因为 $A_{-1}=A_1$，两个指数可以合并：
$$e^{i\theta}A_1+e^{-i\theta}A_1=\left(e^{i\theta}+e^{-i\theta}\right)A_1=2\cos\theta\,A_1.$$
于是
$$G=A_0+2\cos\theta\,A_1=\begin{pmatrix}-4a\mu+4a\mu\cos\theta&1\\ 1&0\end{pmatrix}.$$
第二行没有变，因为 $A_0$ 与 $A_1$ 的第二行分别是 $(1,0)$ 与 $(0,0)$；这也解释了为什么 $G$ 的右下角恒为 $0$、左下角恒为 $1$——它们是辅助变量定义留下的「记忆线」。

用欧拉公式把指数拆成实部与虚部：
$$e^{i\theta}=\cos\theta+i\sin\theta,\qquad e^{-i\theta}=\cos\theta-i\sin\theta,$$
相加时虚部符号相反、正好抵消，实部加倍，得到 $2\cos\theta$——这正是上面已经用过的合并。这一步没有技巧，但必须写全，否则容易把 $e^{i\theta}A_1+e^{-i\theta}A_{-1}$ 误当成 $2A_1$（只有当 $\theta=0$ 时才成立）。

再用半角公式把 $\cos\theta$ 换成 $\sin^2(\theta/2)$：
$$-4a\mu+4a\mu\cos\theta=-4a\mu(1-\cos\theta)=-8a\mu\sin^2\frac{\theta}{2}.$$
记
$$S:=\sin^2\frac{\theta}{2}\in[0,1],$$
则放大矩阵化简为
$$G(\theta)=\begin{pmatrix}-8a\mu S&1\\ 1&0\end{pmatrix}.$$
这个形式干净得有点危险：整张矩阵只通过一个非负参数 $S$ 依赖频率。也就是说，所有波数的稳定性问题，被压缩成「$S$ 从 $0$ 变到 $1$」这一条线段上的问题。后面只要盯住这条线段就够了。

### 2.6 谱半径必要条件与它的限度

按判据，先看 $G$ 中是否显式含 $\Delta t$。这里 $G$ 的元素是 $-8a\mu S$，而 $\mu$ 含 $\Delta t$；但 $\mu$ 是网比，网格加密时 $\Delta t$ 与 $\Delta x^2$ 同步缩，$\mu$ 可以保持常数。真正决定稳定性的是 $\mu$ 的取值，不是 $\Delta t$ 本身。所以按课上的处理，取 $C=0$，检验严格条件
$$\rho(G)=\max\{|\lambda_1|,|\lambda_2|\}\le1.$$

这一步的逻辑要说明白：如果连 $\rho(G)\le1$ 都不成立，那么 $\|G^n\|$ 必然无界（因为 $\|G^n\|\ge\rho(G)^n$），格式一定不稳定；如果成立，也不能立刻宣布稳定，还要看 $G$ 是否可对角化、特征向量是否「几乎平行」。对 $2\times2$ 矩阵，后一个隐患可以用相似变换排除——后文证明 Du Fort–Frankel 稳定时用的正是这一点。

### 2.7 Richardson 的特征方程与特征值

特征多项式是
$$\det(\lambda I-G)=\begin{vmatrix}\lambda+8a\mu S&-1\\ -1&\lambda\end{vmatrix}=\lambda(\lambda+8a\mu S)-1.$$
展开：
$$\lambda^2+8a\mu S\,\lambda-1=0.\tag{5.1}$$
这是一个二次方程，求根公式直接给
$$\lambda_{1,2}=\frac{-8a\mu S\pm\sqrt{(8a\mu S)^2+4}}{2}=-4a\mu S\pm\sqrt{16a^2\mu^2S^2+1}.\tag{5.2}$$
老师在黑板上先写 $\dfrac{1}{2}\left(-8a\mu S\pm\sqrt{(8a\mu S)^2+4}\right)$，再把 $\dfrac{1}{2}$ 开进根号、把 $4$ 提出来，得到 (5.2)（录音 61:12）。这一步只是代数整理，但它让后面的估值变得非常容易：根号里是「$4a\mu S$ 的非负数平方加一」，所以根号本身大于等于 $1$。

### 2.8 两根之积为负一

由韦达定理，(5.1) 的两根满足
$$\lambda_1\lambda_2=-1,\qquad \lambda_1+\lambda_2=-8a\mu S.$$
乘积为 $-1$ 是一个极强的约束。若 $|\lambda_1|\le1$ 且 $|\lambda_2|\le1$，则 $|\lambda_1\lambda_2|\le1$；现在乘积的绝对值等于 $1$，所以只能两根模都等于 $1$。但两根之和是实数 $-8a\mu S$，若两根都在单位圆上且乘积为 $-1$，它们只能是 $+1$ 与 $-1$（共轭对的乘积为 $1$，不满足）。于是 $-8a\mu S=\pm2$，即 $S=0$。换句话说：
$$S>0\ \Longrightarrow\ \max\{|\lambda_1|,|\lambda_2|\}>1.$$

老师没有用反证，而是用更直观的「数轴法」：把两个根看成从中心 $-4a\mu S$ 向左右各走 $\sqrt{16a^2\mu^2S^2+1}$ 步。左根是
$$\lambda_2=-4a\mu S-\sqrt{16a^2\mu^2S^2+1},$$
它离原点的距离是「$4a\mu S$ 加上一个大于 $1$ 的数」，显然大于 $1$。右根是
$$\lambda_1=-4a\mu S+\sqrt{16a^2\mu^2S^2+1}=\frac{1}{4a\mu S+\sqrt{16a^2\mu^2S^2+1}}=\frac{1}{|\lambda_2|}\in(0,1),$$
所以右根落在单位圆内。老师在黑板上画了一条数轴，标出 $-4a\mu S$ 与两侧的 $\pm\sqrt{\cdots}$，然后指着左根说「从绝对值角度肯定是它大」（录音 63:16）。

把 $S=\sin^2(\theta/2)$ 代回去，就得到频率版的结论：
$$\rho(G(\theta))=4a\mu\sin^2\frac{\theta}{2}+\sqrt{16a^2\mu^2\sin^4\frac{\theta}{2}+1}.$$
只要 $\theta\ne0$（且 $\theta\ne2k\pi$），$S>0$，$\rho(G)>1$。$\theta=0$ 对应常值模态，两根为 $\pm1$，模正好等于 $1$——这是唯一不增长的模态，但它不能救整个格式，因为数值误差里总含有非零波数的分量。

### 2.9 结论：一个不能用的格式

把上面的结果代进 von Neumann 必要条件：
$$\rho(G)>1,$$
所以必要条件不成立；必要条件都不成立，格式一定不稳定。老师在课上把结论说得很重：「搞了半天是一个不稳定的格式……必要条件都不成立，肯定不稳定」（录音 64:00）。他还补了一句程序作业的实测：「你应该看到根本不能算，算一算都爆掉」（录音 64:26）。

**失效机制**：初值或舍入误差中的高频分量每步被放大 $|\lambda_2|$ 倍（$\theta=\pi$ 时 $|\lambda_2|=4a\mu+\sqrt{16a^2\mu^2+1}\approx1+4a\mu$），若干步后指数增长、淹没真解。

### 2.10 DF 格式与空心十字架

把替换 $-\,2u_j^n\ \longrightarrow\ -(u_j^{n+1}+u_j^{n-1})$ 代进去，得到 **Du Fort–Frankel 格式**（简称 DF 格式，Du Fort–Frankel scheme）：
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\,\frac{u_{j+1}^n-\left(u_j^{n+1}+u_j^{n-1}\right)+u_{j-1}^n}{\Delta x^2}.$$
整理成「未知量 $u^{n+1}$ 在左」的形式。两边乘 $2\Delta t$：
$$u_j^{n+1}-u_j^{n-1}=2a\mu\left(u_{j+1}^n+u_{j-1}^n-u_j^{n+1}-u_j^{n-1}\right).$$
把含 $u^{n+1}$ 的项移到左边，含 $u^{n-1}$ 的项留在右边：
$$\left(1+2a\mu\right)u_j^{n+1}=\left(1-2a\mu\right)u_j^{n-1}+2a\mu\left(u_{j+1}^n+u_{j-1}^n\right).\tag{6.1}$$
两边除以 $1+2a\mu$：
$$u_j^{n+1}=\frac{1-2a\mu}{1+2a\mu}\,u_j^{n-1}+\frac{2a\mu}{1+2a\mu}\left(u_{j+1}^n+u_{j-1}^n\right).$$

注意右端只含 $n$ 层与 $n-1$ 层的值，不含 $u^{n+1}$，所以 **DF 仍然是逐点显式格式**，不需要解三对角方程组。它看起来「隐」，只是因为 $u_j^{n+1}$ 在推导过程中同时出现在两边；移项之后就露馅了。

**模板**：原来 Richardson 用五个点，中心 $(j,n)$ 是实的；现在中心项被 $-(u_j^{n+1}+u_j^{n-1})$ 取代，$(j,n)$ 这个点根本不出现。新模板的四个臂分别指向 $(j,n+1)$、$(j,n-1)$、$(j+1,n)$、$(j-1,n)$，称**空心十字架**。图形上的差别只有一个小叉，代数上的差别却是决定性的：Richardson 的中心系数是 $-2$，DF 把它拆成 $-1$ 与 $-1$，分别压到 $n+1$ 与 $n-1$ 两层。这样 $u_j^{n+1}$ 自带一个 $-2a\mu$ 的系数，移项后变成 $1+2a\mu$，放大矩阵的行列式就不再是 $-1$。

**小例子（可手算）**：取 $a=1$、$\Delta x=0.1$、$\Delta t=0.001$，则 $\mu=\Delta t/\Delta x^2=0.001/0.01=0.1$，$2a\mu=0.2$。此时
$$u_j^{n+1}=\frac{0.8}{1.2}u_j^{n-1}+\frac{0.2}{1.2}\left(u_{j+1}^n+u_{j-1}^n\right)=\frac{2}{3}u_j^{n-1}+\frac{1}{6}\left(u_{j+1}^n+u_{j-1}^n\right).$$
系数全是简单分数，适合考场上手算两三步。

### 2.11 改写成原格式加修正项

为了算 DF 的截断误差，老师没有从零开始，而是把 DF 写成「Richardson 加上一个修正项」。这样 Richardson 的 ①② 可以直接复用，只需单独分析修正项。做法是「加一项、减一项」：
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\,\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}+\frac{a}{\Delta x^2}\left(2u_j^n-u_j^{n+1}-u_j^{n-1}\right).\tag{6.2}$$
验证：右端两项合并，$-2u_j^n+2u_j^n$ 抵消，剩下 $u_{j+1}^n-u_j^{n+1}-u_j^{n-1}+u_{j-1}^n$，正好回到 DF 的空间差分。老师在黑板上把「蓝色的 $2u_j^n$」先加回来、再减掉，说「一正一负抵消，相当于我把中间那个蓝色的一次性给挖去了」（录音 71:06）。

所以 DF 的右端 = Richardson 的右端 + 修正项
$$R^{DF}=R^{R}+\frac{a}{\Delta x^2}\left(2u_j^n-u_j^{n+1}-u_j^{n-1}\right).$$
注意修正项本身是负的：括号 $2u_j^n-u_j^{n+1}-u_j^{n-1}\approx-\Delta t^2u_{tt}$。代进真解后，它对截断误差的贡献是正的（因为 $T=\text{左端}-\text{右端}$，右端减掉一个负数，$T$ 就加上一个正数）。这个符号后面会反复出现，先在这里钉死。

这条「保持原格式、只加修正」的写法有一个额外好处：它把 DF 的全部新东西集中到一个显式的项上。Richardson 的 ①② 已经算过，修正项又只是一个时间二阶差商，所以后面的推导可以写得很短。

### 2.12 修正项就是时间二阶导的中心差

由 (6.2)，把真解代进去，DF 的截断误差是
$$T_j^{n,DF}=T_j^{n,R}+\frac{a}{\Delta x^2}\left[u(x_j,t_{n+1})-2u(x_j,t_n)+u(x_j,t_{n-1})\right].\tag{7.1}$$
方括号是时间方向的二阶中心差。把 $u(x_j,t_{n\pm1})$ 在 $t_n$ 展开：
$$u^{n+1}-2u^n+u^{n-1}=\left(u+\Delta t u_t+\frac{\Delta t^2}{2}u_{tt}+\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}\right)-2u+\left(u-\Delta t u_t+\frac{\Delta t^2}{2}u_{tt}-\frac{\Delta t^3}{6}u_{ttt}+\frac{\Delta t^4}{24}u_{tttt}\right).$$
逐项合并：$u-2u+u=0$，$\pm\Delta t u_t$ 抵消，$\pm\dfrac{\Delta t^3}{6}u_{ttt}$ 抵消，剩下
$$u^{n+1}-2u^n+u^{n-1}=\Delta t^2u_{tt}+\frac{\Delta t^4}{12}u_{tttt}+O(\Delta t^6).$$
所以方括号除以 $\Delta t^2$ 正是 $u_{tt}$ 的二阶中心差：
$$\frac{u^{n+1}-2u^n+u^{n-1}}{\Delta t^2}=u_{tt}+O(\Delta t^2).$$
老师在黑板上把这一块圈起来，说：「这个显然是个时间上的二阶导的中心差……上面这个人减去两倍的中间这个人加上一倍的下面这个人」（录音 77:00）。这与空间方向 $u_{xx}$ 的三点模板完全同构，只是把横轴换成纵轴。

把 (7.1) 的方括号写成 $\Delta t^2u_{tt}+O(\Delta t^4)$，再乘以前面的 $a/\Delta x^2$，代入 Richardson 的结果 $T^{R}=\dfrac{\Delta t^2}{6}u_{ttt}-a\dfrac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4)$：
$$T_j^{n,DF}=\frac{\Delta t^2}{6}u_{ttt}-a\frac{\Delta x^2}{12}u_{xxxx}+\frac{a\Delta t^2}{\Delta x^2}u_{tt}+O\!\left(\Delta t^4+\Delta x^4+\frac{\Delta t^4}{\Delta x^2}\right).$$
三项主项，量级分别是 $\Delta t^2$、$\Delta x^2$、$\Delta t^2/\Delta x^2$。前两项与 Richardson 一模一样，第三项是 DF 独有的「修正代价」。它不是高阶小量——它的阶取决于 $\Delta t$ 与 $\Delta x$ 的相对大小。

### 2.13 三种网格比下的相容性

相容性要求 $T_j^{n,DF}\to0$（当 $\Delta t,\Delta x\to0$）。看第三项：
$$\frac{a\Delta t^2}{\Delta x^2}=a\left(\frac{\Delta t}{\Delta x}\right)^2.$$
它趋于零与否，完全取决于 $\Delta t/\Delta x$ 是否趋于零。分三种情形：

**情形一：$\Delta t=c\Delta x$（同阶）**。此时
$$\frac{a\Delta t^2}{\Delta x^2}=ac^2=\text{常数}>0,$$
红框项是 $O(1)$，不趋于零。截断误差的主项是一个非零常数，格式不相容。老师原话：「假设如果 $\Delta t$ 和 $\Delta x$ 是同一个量级……这个就是个常数，所以他根本就不是不相容，就别说是二阶了，根本就不相容」（录音 79:33）。注意这里不是说「阶数低」，而是说残差根本不收敛到零——无论网格怎么加密，只要保持 $\Delta t=c\Delta x$，格式逼近的就是另一个方程。

**情形二：$\Delta t=c\Delta x^2$（平方阶）**。此时
$$\frac{a\Delta t^2}{\Delta x^2}=\frac{ac^2\Delta x^4}{\Delta x^2}=ac^2\Delta x^2=O(\Delta x^2).$$
另外两项：$\dfrac{\Delta t^2}{6}u_{ttt}=O(\Delta x^4)$，$\dfrac{a\Delta x^2}{12}u_{4x}=O(\Delta x^2)$。所以整体 $T^{DF}=O(\Delta x^2)$，格式相容，而且保持二阶。这是 DF 的「标准用法」：时间步长必须取得比空间步长小一个量级。老师明确说：「一般我们就取 $\Delta t$ 平方」（录音 82:03）。

**情形三：$\Delta t=c\Delta x^p,\ 1<p<2$**。红框项为 $O(\Delta x^{2p-2})$，趋于零但慢于 $\Delta x^2$；总误差为 $O(\Delta x^{2p-2})$，阶数在 $0$ 与 $2$ 之间。格式相容，但达不到二阶。

**表 7-1　DF 格式在不同网格比下的相容性与精度**

| 网格关系 | 红框项 $a\Delta t^2/\Delta x^2$ | 相容性 | 整体阶 |
|---|---|---|---|
| $\Delta t=c\Delta x$ | $ac^2=O(1)$ | 不相容 | 无 |
| $\Delta t=c\Delta x^p,\ 1<p<2$ | $O(\Delta x^{2p-2})\to0$ | 相容 | $2p-2$ |
| $\Delta t=c\Delta x^2$ | $O(\Delta x^2)$ | 相容 | 二阶 |

这张表值得背下来。它解释了一个反直觉的现象：DF 格式无条件稳定，却有条件收敛。稳定性管的是误差不被放大，相容性管的是格式逼近哪个方程；两者缺一不可。若为了「稳定」把 $\Delta t$ 取得和 $\Delta x$ 一样大，格式确实不爆，但它算的是另一个方程，结果同样不能用。

【课堂强调】「$\Delta t,\Delta x\to0$ 就相容」是两层格式的习惯，对 DF 不成立。DF 需要更强的条件 $\Delta t/\Delta x\to0$；考试里若只写「$\Delta t,\Delta x\to0$」，会被判为漏掉关键条件。另外，不要因为红框项带正号还是负号就改变结论——符号只影响误差的方向，不影响它是否趋于零；相容性看的是量级。

### 2.14 修正方程视角

把 (6.2) 看成一个新的偏微分方程（修正方程，modified equation），把主项移项：
$$u_t=a u_{xx}-\frac{a\Delta t^2}{\Delta x^2}u_{tt}+\frac{\Delta t^2}{6}u_{ttt}-\frac{a\Delta x^2}{12}u_{xxxx}+\cdots$$
在 $\Delta t=O(\Delta x^2)$ 的相容 regime 里，后三项都是高阶小量，主导修正就是第二项。老师在投影上把原方程 $u_t=au_{xx}$ 用蓝笔标出，把 $-\dfrac{a\Delta t^2}{\Delta x^2}u_{tt}$ 用红笔标出，说：「实际上我并不完全是在离散原始的 PDE 了，而是离散一个修正的 PDE」（录音 84:13）。

从修正方程看，三种情形一目了然：

- 若 $\Delta t=c\Delta x$，系数 $ac^2$ 是常数，修正项与原方程同阶。修正方程是
$$u_t=a u_{xx}-ac^2u_{tt},$$
这是一个**双曲型方程**（hyperbolic equation，含 $u_{tt}$），不是原来的抛物型方程。格式离散的是它，不是 $u_t=au_{xx}$，所以不相容。
- 若 $\Delta t=c\Delta x^2$，系数 $ac^2\Delta x^2\to0$，修正项消失，修正方程回到 $u_t=au_{xx}$。格式确实在逼近原方程。
- 若 $\Delta t=\Delta x^p,\ 1<p<2$，修正项以 $O(\Delta x^{2p-2})$ 的速率消失，主导修正仍在，阶数介于 $0$ 与 $2$ 之间。

老师把这一段的结论概括为「有条件相容」：「我的这个 DF 格式，它是有条件相容的，就是你的 $\Delta t$ 不能取太大……必须要 $\Delta t$ 取成平方量」（录音 82:54）。这句话是本讲最容易被漏掉的考点：**DF 的「无条件」只修饰稳定性，不修饰相容性**。

### 2.15 乘两倍时间步长与向量化

DF 的稳定性分析完全复用前三步：引辅助变量、写矩阵、代模态、算谱半径。唯一的区别是左端多了一个 $1+2a\mu$，所以放大矩阵要多乘一个 $B^{-1}$。这个 $B^{-1}$ 正是「无条件稳定」的来源。

从 (6.1) 出发。仍然取 $v_j^n=u_j^{n-1}$、$\vec P_j^n=(u_j^n,v_j^n)^T$。第一个方程里的 $u_j^{n-1}$ 换成 $v_j^n$：
$$\left(1+2a\mu\right)u_j^{n+1}=\left(1-2a\mu\right)v_j^n+2a\mu\left(u_{j+1}^n+u_{j-1}^n\right).$$
第二个方程还是 $v_j^{n+1}=u_j^n$。写成矩阵：
$$B\vec P_j^{n+1}=A_0\vec P_j^n+A_1\vec P_{j+1}^n+A_{-1}\vec P_{j-1}^n,$$
其中
$$B=\begin{pmatrix}1+2a\mu&0\\ 0&1\end{pmatrix},\quad A_0=\begin{pmatrix}0&1-2a\mu\\ 1&0\end{pmatrix},\quad A_1=A_{-1}=\begin{pmatrix}2a\mu&0\\ 0&0\end{pmatrix}.$$
逐行核对。第一行：左端 $(1+2a\mu)u_j^{n+1}+0\cdot v_j^{n+1}$；右端 $0\cdot u_j^n+(1-2a\mu)v_j^n+2a\mu u_{j+1}^n+2a\mu u_{j-1}^n$。第二行：左端 $0\cdot u_j^{n+1}+1\cdot v_j^{n+1}$；右端 $1\cdot u_j^n+0\cdot v_j^n$。与 (6.1) 完全一致。

**与 Richardson 的矩阵对照**：$A_0$ 的右上角从 $1$ 变成 $1-2a\mu$，$A_0$ 的左上角从 $-4a\mu$ 变成 $0$，左端多了 $B$。这三个改动合起来，把行列式从 $-1$ 拉回到 $\dfrac{b-1}{b+1}$ 内。

### 2.16 DF 的放大矩阵

代入模态 $\vec P_j^n=\hat{\vec P}^ne^{i\omega x_j}$。左端 $B$ 不含 $j$，直接提出来；右端与 Richardson 一样产生 $e^{\pm i\theta}$：
$$B\hat{\vec P}^{n+1}=\left(A_0+e^{i\theta}A_1+e^{-i\theta}A_{-1}\right)\hat{\vec P}^n=\left(A_0+2\cos\theta\,A_1\right)\hat{\vec P}^n.$$
所以
$$\hat{\vec P}^{n+1}=G\hat{\vec P}^n,\qquad G=B^{-1}\left(A_0+2\cos\theta\,A_1\right).$$
先算括号：
$$A_0+2\cos\theta\,A_1=\begin{pmatrix}0&1-2a\mu\\ 1&0\end{pmatrix}+\begin{pmatrix}4a\mu\cos\theta&0\\ 0&0\end{pmatrix}=\begin{pmatrix}4a\mu\cos\theta&1-2a\mu\\ 1&0\end{pmatrix}.$$
再左乘 $B^{-1}=\operatorname{diag}\left(\dfrac{1}{1+2a\mu},\ 1\right)$，只把第一行除以 $1+2a\mu$：
$$G(\theta)=\begin{pmatrix}\dfrac{4a\mu\cos\theta}{1+2a\mu}&\dfrac{1-2a\mu}{1+2a\mu}\\[6pt] 1&0\end{pmatrix}.$$
记 $b:=2a\mu>0$，则
$$G=\begin{pmatrix}\dfrac{2b\cos\theta}{1+b}&\dfrac{1-b}{1+b}\\[6pt] 1&0\end{pmatrix}.$$
课算到这一步就下课了：「下节课再继续推广」（录音 105:06）。但矩阵已经完整，剩下的只是谱半径，下面把这一步补完（讲义补证）。

### 2.17 谱半径的证明与范数论证（讲义补证）

**引理 8.1（二次方程根的模估计）**：设 $\tau,\delta\in\mathbb{R}$，$\lambda^2-\tau\lambda+\delta=0$ 的两根为 $\lambda_1,\lambda_2$。若 $|\delta|\le1$ 且 $|\tau|\le1+\delta$，则 $|\lambda_1|,|\lambda_2|\le1$。

**证明**（分两步板书）：

第一步，判别式 $\tau^2-4\delta<0$ 时，两根共轭，$\lambda_1\lambda_2=\delta$，故 $|\lambda_1|^2=|\lambda_2|^2=\delta\le1$（判别式为负蕴含 $\delta>\tau^2/4\ge0$）。

第二步，判别式非负时，两根为实数。令 $f(\lambda)=\lambda^2-\tau\lambda+\delta$，则
$$f(1)=1-\tau+\delta\ge1-(1+\delta)+\delta=0,$$
$$f(-1)=1+\tau+\delta\ge1-(1+\delta)+\delta=0.$$
又因 $|\tau|\le1+\delta\le2$，对称轴 $\lambda=\tau/2\in[-1,1]$。开口向上的抛物线在 $\pm1$ 处非负、顶点在区间内，故两根都落在 $[-1,1]$。证毕。

**应用到 DF**：$G$ 的迹与行列式分别是
$$\tau=\operatorname{tr}G=\frac{2b\cos\theta}{1+b},\qquad \delta=\det G=\frac{b-1}{b+1}.$$
因为 $b>0$，
$$|\delta|=\left|\frac{b-1}{b+1}\right|<1.$$
因为 $|\cos\theta|\le1$，
$$|\tau|\le\frac{2b}{1+b}=1+\delta\quad\left(\text{因 }1+\delta=1+\frac{b-1}{b+1}=\frac{2b}{b+1}\right).$$
把 $\tau,\delta$ 代进引理：$|\delta|<1$，$|\tau|\le1+\delta$，所以对一切 $\theta$ 有 $\rho(G)\le1$。等号只在 $\cos\theta=\pm1$ 时出现：$\theta=0$ 时一根为 $1$、一根为 $\delta$；$\theta=\pi$ 时一根为 $-1$、一根为 $-\delta$。其余频率严格小于 $1$。于是 von Neumann 必要条件成立，且是对所有频率一致成立的。

**但这只是必要条件**。要真正证明 $L^2$ 稳定，还需要控制 $\|G^n\|$。这里有一个很漂亮的结构可以利用：$M:=A_0+2\cos\theta\,A_1$ 是对称矩阵，$B=\operatorname{diag}(1+2a\mu,1)$ 是对称正定矩阵，而 $G=B^{-1}M$ 与
$$\tilde G:=B^{-1/2}MB^{-1/2}$$
相似（因为 $B^{-1}M=B^{-1/2}\left(B^{-1/2}MB^{-1/2}\right)B^{1/2}$）。$\tilde G$ 对称，所以 $G$ 可对角化、特征值全为实数，且特征向量在 $B$-内积下正交。

定义 $B$-范数 $\|x\|_B:=(Bx,x)^{1/2}$。因为 $B$ 对称正定，这是一个合法的内积范数。对任意 $x,y$，
$$(Gx,y)_B=(B\,B^{-1}Mx,y)=(Mx,y)=(x,My)=(Bx,B^{-1}My)=(x,Gy)_B,$$
其中第三步用到 $M$ 对称。所以 $G$ 在 $B$-内积下自伴，其算子范数等于谱半径：
$$\|G\|_B=\rho(G)\le1.$$
于是对任意 $n$，
$$\|G^n\|_B=\|G\|_B^n\le1,\qquad \|\vec P^n\|_B\le\|\vec P^0\|_B.$$
最后把 $B$-范数换回 $L^2$ 范数。因为 $B$ 的特征值是 $1+2a\mu$ 与 $1$，
$$\min(1,1+2a\mu)\|x\|_2^2\le\|x\|_B^2\le\max(1,1+2a\mu)\|x\|_2^2,$$
两个范数等价，常数只依赖 $\mu$。所以 $\|\vec P^n\|_2\le C(\mu)\|\vec P^0\|_2$，向量两层格式 $L^2$ 稳定，从而 DF 格式**无条件稳定**：对任意 $\mu>0$、任意 $\theta$，放大矩阵的幂一致有界。

**三段论的落点**：DF 的无条件稳定来自三件事——左端 $1+2a\mu$ 把行列式压进 $(-1,1)$、迹被 $\dfrac{2b}{1+b}$ 控制住、$G$ 可对称化。三者缺一不可；只算特征值而不验证可对角化，严格说只完成了一半。

## 3. 算法 / 解题步骤

### 3.1 三步法：局部截断误差的标准流程

拿到任何一个三层格式，求局部截断误差都按下面五步走，顺序不可交换。

**第 0 步：写格式与模板。** 先画五点模板，确认哪些节点参与、系数是多少。这一步决定了后面每一项的符号。

**第 1 步：保留归一化，写成「差商 ≈ 导数」。** 例如 Richardson 必须写成
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2},$$
**不能**先乘 $2\Delta t$ 化成 $u_j^{n+1}=u_j^{n-1}+2a\mu(\cdots)$。原因：截断误差是每单位时间的残差，归一化因子一旦被乘掉，首项阶数整体漂移。

**第 2 步：用定义式写出 $T_j^n$，所有项移到同一边。**
$$T_j^n=\frac{u(x_j,t_{n+1})-u(x_j,t_{n-1})}{2\Delta t}-a\frac{u(x_{j+1},t_n)-2u(x_j,t_n)+u(x_{j-1},t_n)}{\Delta x^2}.$$

**第 3 步：在同一点 $(x_j,t_n)$ 做 Taylor 展开，得到 ① 与 ②。** 时间对称展开到 $\Delta t^4$，空间对称展开到 $\Delta x^4$。

**第 4 步：用 PDE 约项。** 把 $u_t-au_{xx}$ 这一组整体消去（它不是「忽略」，是恒等于零），再把剩下的 $u_{ttt}$、$u_{xxxx}$ 用 $u_t=au_{xx}$ 化成同一个导数。

**手算演示（用 3.1 的流程算一个数）**：若 $u=e^{-at}\sin x$，$a=1$，$\Delta t=0.01$，则主项 $\dfrac{\Delta t^2}{6}u_{ttt}=-\dfrac{10^{-4}}{6}e^{-t}\sin x\approx-1.67\times10^{-5}e^{-t}\sin x$；空间主项 $-\dfrac{\Delta x^2}{12}u_{xxxx}=-\dfrac{\Delta x^2}{12}e^{-t}\sin x$。取 $\Delta x=0.1$ 时为 $-8.3\times10^{-4}e^{-t}\sin x$（绝对值比时间主项大 50 倍）——这说明在该网格下**空间误差主导**，加密时间步长收益很小。

### 3.2 三层格式稳定性分析的五个步骤

**第 1 步：引辅助变量，升维。** 令 $v_j^n=u_j^{n-1}$，$\vec P_j^n=(u_j^n,v_j^n)^T$。写出两个方程：原格式 + $v_j^{n+1}=u_j^n$。

**第 2 步：组装三个 $2\times2$ 矩阵。** 按邻居 $j$、$j+1$、$j-1$ 分块；若有左端隐式部分（如 DF 的 $B$），一并写出。逐行核对：第一行来自原格式，第二行来自辅助变量定义。

**第 3 步：代模态，求放大矩阵。**
$$\vec P_j^n=\hat{\vec P}^ne^{i\omega x_j}\ \Longrightarrow\ G(\theta)=A_0+e^{i\theta}A_1+e^{-i\theta}A_{-1}\quad(\text{若左端有 }B\text{，再左乘 }B^{-1}).$$

**第 4 步：算特征值或谱半径。** 解 $\det(\lambda I-G)=0$，用韦达定理看两根之积、之和。$2\times2$ 情形优先用「积与和」而不是硬解求根公式。

**第 5 步：判定。** $\rho(G)>1$ ⇒ 不稳定（充分）；$\rho(G)\le1$ ⇒ 只说明必要条件通过，还要补范数估计或可对角化论证才能宣布稳定。

**手算演示（同一个网格）**：$a=1$、$\Delta x=0.1$、$\Delta t=0.001$，则 $\mu=0.1$、$a\mu=0.1$。取 $\theta=\pi/2$，$S=\sin^2(\pi/4)=0.5$。
- Richardson：$G=\begin{pmatrix}-8(0.1)(0.5)&1\\1&0\end{pmatrix}=\begin{pmatrix}-0.4&1\\1&0\end{pmatrix}$，特征方程 $\lambda^2+0.4\lambda-1=0$，$\lambda=\dfrac{-0.4\pm\sqrt{0.16+4}}{2}=\dfrac{-0.4\pm2.0396}{2}$，得 $0.8198$ 与 $-1.2198$。模大于 $1$，不稳定。
- DF：$b=2a\mu=0.2$，$G=\begin{pmatrix}\frac{0.4\cos\theta}{1.2}&\frac{0.8}{1.2}\\1&0\end{pmatrix}$，$\theta=\pi/2$ 时 $G=\begin{pmatrix}0&2/3\\1&0\end{pmatrix}$，特征值 $\pm\sqrt{2/3}\approx\pm0.8165$，稳定。

同一个网格、同一个频率，Richardson 有一根在单位圆外，DF 两根都在圆内——这就是「挖去中心点」的全部作用。

### 3.3 判稳定性、判相容性的决策流程

**判稳定性（四问）**：

1. 格式是几层？两层 → 标量放大因子，$|G|\le1$ 充要；三层 → 必须升维，$G$ 是矩阵。
2. 升维后 $G$ 的元素里有没有显式 $\Delta t$？有 → 用 $\rho(G)\le1+C\Delta t$；没有（只有 $\mu$）→ 用 $\rho(G)\le1$。
3. $\rho(G)>1$？是 → 不稳定，结束。
4. $\rho(G)\le1$？→ 检查 $G$ 是否可对角化、能否找到对称化矩阵（如 DF 的 $B$），补出 $\|G^n\|\le C$，才能宣布稳定。

**判相容性（三问，DF 专用）**：

1. 写出 $T^{DF}$，圈出系数 $\dfrac{a\Delta t^2}{\Delta x^2}$。
2. 把它写成 $a(\Delta t/\Delta x)^2$，看 $\Delta t/\Delta x$ 是否趋于零。
3. $\Delta t=c\Delta x$ → 不相容；$\Delta t=c\Delta x^p,\ 1<p<2$ → 相容但只有 $2p-2$ 阶；$\Delta t=c\Delta x^2$ → 相容且二阶。

### 3.4 手算演示：DF 格式两步迭代

取 $a=1$、$\Delta x=0.1$、$\Delta t=0.001$，网格 $x_j=0.1j$（$j=0,\dots,10$），初值 $u_j^0=\sin(\pi x_j)$（两端为零，与边界相容）。此时 $\mu=0.1$，DF 的迭代式为
$$u_j^{n+1}=\frac{2}{3}u_j^{n-1}+\frac{1}{6}\left(u_{j+1}^n+u_{j-1}^n\right).$$

**起步层**用显式 Euler：$u_j^1=u_j^0+0.1\left(u_{j+1}^0-2u_j^0+u_{j-1}^0\right)$。

先算几个初值：$\sin(0.2\pi)=0.5878$，$\sin(0.3\pi)=0.8090$，$\sin(0.4\pi)=0.9511$，$\sin(0.5\pi)=1$。

- $j=5$：$u_5^1=1+0.1(0.9511-2+0.9511)=1-0.00979=0.99021$。
- $j=4$：$u_4^1=0.9511+0.1(0.8090-1.9021+1)=0.9511-0.00931=0.94175$。
- $j=3$：$u_3^1=0.8090+0.1(0.5878-1.6180+0.9511)=0.8090-0.00792=0.80110$。

**第一个 DF 步**（$n=1\to2$）：
$$u_5^2=\frac{2}{3}u_5^0+\frac{1}{6}\left(u_4^1+u_6^1\right)=\frac{2}{3}+\frac{1}{6}(2\times0.94175)=0.66667+0.31392=0.98058,$$
$$u_4^2=\frac{2}{3}(0.9511)+\frac{1}{6}\left(u_3^1+u_5^1\right)=0.63404+\frac{1}{6}(0.80110+0.99021)=0.63404+0.29855=0.93259.$$

**验算**：真解 $u(x,t)=e^{-\pi^2t}\sin(\pi x)$。在 $t=0.002$、$x=0.5$ 处，$e^{-0.019739}=0.980455$，与 $0.98058$ 相差 $1.3\times10^{-4}$；在 $x=0.4$ 处真值为 $0.980455\times0.95106=0.932465$，与 $0.93259$ 相差 $1.2\times10^{-4}$。误差同号、同量级，说明格式行为正常。

**注意**：这里起步层用显式 Euler，只在一阶，它的误差会污染后面所有步。严格做法是用 Crank–Nicolson 起步，或把第一步的 $\Delta t$ 取成 $O(\Delta x^2)$ 的一半。【复习推断】考试若只要求算两步，用 Euler 起步并注明「起步层误差为 $O(\Delta t)$」即可。

## 4. 典型例题

### 4.1 例 9.1：截断误差的主项（课堂讲授，录音 11:59）

**题目**：对 $u_t=au_{xx}$ 的 Richardson 格式
$$\frac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2},$$
求局部截断误差 $T_j^n$，指出主项，并化为只含 $u_{xxxx}$ 的形式。

**第一步，按定义把真解代入并把所有项移到左边：**
$$T_j^n=\frac{u(x_j,t_{n+1})-u(x_j,t_{n-1})}{2\Delta t}-a\frac{u(x_{j+1},t_n)-2u(x_j,t_n)+u(x_{j-1},t_n)}{\Delta x^2}.$$

**第二步，在 $(x_j,t_n)$ 展开。** 时间方向：
$$\frac{u^{n+1}-u^{n-1}}{2\Delta t}=u_t+\frac{\Delta t^2}{6}u_{ttt}+O(\Delta t^4).$$
空间方向：
$$\frac{u_{j+1}-2u_j+u_{j-1}}{\Delta x^2}=u_{xx}+\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta x^4).$$

**第三步，相减并用 $u_t=au_{xx}$：**
$$T_j^n=\left(u_t-au_{xx}\right)+\frac{\Delta t^2}{6}u_{ttt}-a\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4)=\frac{\Delta t^2}{6}u_{ttt}-a\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4).$$

**第四步，统一为 $u_{xxxx}$。** 由 $u_{tt}=a^2u_{xxxx}$、$u_{ttt}=a^3u_{6x}$，
$$T_j^n=a^2\frac{\Delta t^2}{6}u_{xxxx}-a\frac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4)=a\left(\frac{a\Delta t^2}{6}-\frac{\Delta x^2}{12}\right)u_{xxxx}+O(\Delta t^4+\Delta x^4).$$

**答案**：格式在时间、空间都是二阶；主项系数由网格比决定，取 $\Delta t^2=\Delta x^2/(2a)$ 时主项相消（但这不改变不稳定的结论）。

**方法小结**：第三步最容易错——必须先「代真解」再「用 PDE 约项」，不能先用数值格式移项再代。若在乘过 $2\Delta t$ 的等价格式上算，首项会多一个 $\Delta t$ 因子，阶数整体错位。

### 4.2 例 9.2：相容性分情形（课堂讲授，录音 80:13）

**题目**：设 $a=1$、$\Delta x=0.01$。对 DF 格式，分别取 $\Delta t=0.01$、$\Delta t=10^{-3}$、$\Delta t=10^{-4}$，判断格式是否相容，并给出整体阶。

**解**：DF 的截断误差主项为
$$T^{DF}=\frac{\Delta t^2}{6}u_{ttt}-a\frac{\Delta x^2}{12}u_{xxxx}+\frac{a\Delta t^2}{\Delta x^2}u_{tt}+\cdots$$
关键只看第三项系数 $a\Delta t^2/\Delta x^2$，把它写成 $a(\Delta t/\Delta x)^2$。

- **(i) $\Delta t=0.01=\Delta x$**：系数 $=1\times(0.01/0.01)^2=1=O(1)$。第三项为 $O(1)$，不趋于零，**格式不相容**。此时前两项分别为 $1.67\times10^{-5}$ 与 $8.3\times10^{-6}$ 量级，都被 $O(1)$ 项淹没。
- **(ii) $\Delta t=10^{-3}=\Delta x^{1.5}$**：系数 $=10^{-6}/10^{-4}=10^{-2}=O(\Delta x)$。第三项为 $O(\Delta x)$，格式**相容**，但整体只有**一阶**（$O(\Delta x)$ 项主导）。
- **(iii) $\Delta t=10^{-4}=\Delta x^2$**：系数 $=10^{-8}/10^{-4}=10^{-4}=O(\Delta x^2)$。第三项为 $O(\Delta x^2)$，与第二项同阶，格式**相容且二阶**。

**汇总**

| 情形 | $\Delta t$ | $a\Delta t^2/\Delta x^2$ | 结论 |
|---|---|---|---|
| (i) | $10^{-2}$ | $1$ | 不相容 |
| (ii) | $10^{-3}$ | $10^{-2}=O(\Delta x)$ | 相容，一阶 |
| (iii) | $10^{-4}$ | $10^{-4}=O(\Delta x^2)$ | 相容，二阶 |

**方法小结**：判断 DF 的相容性，只需盯住 $\dfrac{a\Delta t^2}{\Delta x^2}$ 一个量。把它写成 $a(\Delta t/\Delta x)^2$，再看 $\Delta t/\Delta x$ 是否趋于零，比逐项估阶更快。

### 4.3 例 9.3：无条件稳定的证明（讲义例题）

**题目**：对 DF 格式，取 $a>0$、$\mu=\Delta t/\Delta x^2>0$。（1）写出向量两层格式与放大矩阵 $G$；（2）证明对任意 $\mu>0$、任意 $\theta$，$\rho(G)\le1$；（3）说明为什么这蕴含 $L^2$ 稳定。

**解**：（1）由 (6.1)，令 $v_j^n=u_j^{n-1}$，$\vec P_j^n=(u_j^n,v_j^n)^T$，
$$\left(1+2a\mu\right)u_j^{n+1}=\left(1-2a\mu\right)v_j^n+2a\mu\left(u_{j+1}^n+u_{j-1}^n\right),\qquad v_j^{n+1}=u_j^n,$$
即 $B\vec P_j^{n+1}=A_0\vec P_j^n+A_1\vec P_{j+1}^n+A_{-1}\vec P_{j-1}^n$，其中
$$B=\begin{pmatrix}1+2a\mu&0\\0&1\end{pmatrix},\quad A_0=\begin{pmatrix}0&1-2a\mu\\1&0\end{pmatrix},\quad A_1=A_{-1}=\begin{pmatrix}2a\mu&0\\0&0\end{pmatrix}.$$
代模态 $\vec P_j^n=\hat{\vec P}^ne^{i\omega x_j}$，得 $\hat{\vec P}^{n+1}=G\hat{\vec P}^n$，
$$G=B^{-1}\left(A_0+2\cos\theta\,A_1\right)=\begin{pmatrix}\dfrac{4a\mu\cos\theta}{1+2a\mu}&\dfrac{1-2a\mu}{1+2a\mu}\\[6pt]1&0\end{pmatrix}.$$

（2）记 $b=2a\mu>0$，
$$\tau=\operatorname{tr}G=\frac{2b\cos\theta}{1+b},\qquad \delta=\det G=\frac{b-1}{b+1}.$$
由引理 8.1：$|\delta|=\left|\dfrac{b-1}{b+1}\right|<1$，$|\tau|\le\dfrac{2b}{1+b}=1+\delta$，故特征方程 $\lambda^2-\tau\lambda+\delta=0$ 的两根都满足 $|\lambda|\le1$，即 $\rho(G)\le1$。

（3）$M=A_0+2\cos\theta A_1$ 对称，$B$ 对称正定，故 $G=B^{-1}M$ 相似于对称矩阵 $\tilde G=B^{-1/2}MB^{-1/2}$，可对角化且特征值全实。在 $B$-内积下 $G$ 自伴，
$$(Gx,y)_B=(Mx,y)=(x,My)=(x,Gy)_B,$$
故 $\|G\|_B=\rho(G)\le1$，于是 $\|G^n\|_B\le1$、$\|\vec P^n\|_B\le\|\vec P^0\|_B$。由于 $B$ 的特征值为 $1+2a\mu$ 与 $1$，$B$-范数与 $L^2$ 范数等价，故 $L^2$ 稳定。稳定性对一切 $\mu>0$ 成立，是无条件的。

**方法小结**：DF 的无条件稳定来自三件事——左端 $1+2a\mu$ 把行列式压进 $(-1,1)$、迹被 $\dfrac{2b}{1+b}$ 控制、$G$ 可对称化。三者缺一不可；只算特征值而不验证可对角化，严格说只完成了一半。

### 4.4 变式训练

**变式 1**：把例 9.3 的 $a=1$、$\Delta x=0.1$、$\Delta t=0.001$（即 $\mu=0.1$）代入，求 $\theta=\pi/2$ 时 DF 的两个特征值。

解：$b=0.2$，$G=\begin{pmatrix}0&2/3\\1&0\end{pmatrix}$，$\tau=0$，$\delta=-2/3$，特征方程 $\lambda^2-2/3=0$，$\lambda=\pm\sqrt{2/3}\approx\pm0.8165$。两根模都小于 $1$。（与 3.2 节的手算一致。）

**变式 2**：Richardson 格式在 $\theta=0$ 时 $\rho(G)=1$，能否据此说「至少常值模态稳定，所以格式可用」？

解：不能。稳定性要求**对所有波数**一致成立；只要有一个 $\theta$ 使 $\rho>1$，格式就不稳定。常值模态不增长，不代表误差不增长——数值误差里总含非零波数分量，它们每步被放大 $|\lambda_2|>1$ 倍。

**变式 3**：若把 DF 的 $\Delta t$ 取成 $c\Delta x$（$c$ 为常数），格式稳定吗？能用来算原方程吗？

解：稳定（DF 对任意 $\mu>0$ 都稳定），但不相容——它稳定地收敛到双曲型修正方程 $u_t=au_{xx}-ac^2u_{tt}$ 的解，不是扩散方程的解。这就是「无条件稳定 ≠ 无条件收敛」。

### 4.5 综合判断（可能考的辨析题）

判断下列说法是否正确，并说明理由。

**（1）Richardson 格式是二阶格式，所以加密网格一定收敛。**

错误。收敛需要「相容 + 稳定」（Lax 等价定理）。Richardson 相容且二阶，但无条件不稳定，所以不收敛；加密网格只会让高频误差放大得更快。

**（2）DF 格式无条件稳定，所以任意网格比都能得到正确解。**

错误。无条件稳定只保证误差不被放大。若 $\Delta t=c\Delta x$，格式不相容，稳定地收敛到双曲型修正方程的解。必须同时满足 $\Delta t/\Delta x\to0$。

**（3）三层格式的 von Neumann 条件 $\rho(G)\le1$ 是稳定的充要条件。**

错误。对向量两层格式它只是必要条件；充分性还需 $G$ 可对角化或给出范数估计（DF 用的是 $B$-范数自伴性）。

**（4）Richardson 格式在 $\theta=0$ 时 $\rho(G)=1$，说明它至少对常值分量是稳定的，因此可用。**

错误。稳定性要求对所有波数一致成立。常值模态不增长，但 $\theta=\pi$ 时 $|\lambda_2|\approx1+4a\mu>1$，高频分量指数增长。

**（5）DF 格式的模板是实心十字架，因为中心点 $(j,n)$ 仍在格式中出现。**

错误。DF 把中心项 $-2u_j^n$ 换成了 $-(u_j^{n+1}+u_j^{n-1})$，$(j,n)$ 不出现，模板是空心十字架。

**（6）把 Richardson 截断误差的主项调成零（取 $\Delta t^2=\Delta x^2/(2a)$），格式就能用了。**

错误。主项相消只提高精度阶，不改变 $\rho(G)>1$ 的事实（谱半径与 $\Delta t,\Delta x$ 的具体取值无关）。精度不能救稳定性。

## 5. 易错点与反例

### 5.1 六条易错点

**易错点一：等价变形后再算截断误差。**
错法：先把格式乘 $2\Delta t$ 写成 $u_j^{n+1}=u_j^{n-1}+2a\mu(\cdots)$，再在这条式子上做 Taylor 展开。
为什么错：截断误差是「每单位时间」的残差，必须保留除以 $2\Delta t$ 的归一化。乘过之后残差多一个 $\Delta t$ 因子，首项阶数整体漂移，算出的不是原格式的 $T_j^n$。
正确做法：始终用原式 $T_j^n=\text{左端差商}-\text{右端差分}$，最后再用 PDE 约项。

**易错点二：把放大矩阵当放大因子。**
错法：看到 $G=\begin{pmatrix}-8a\mu S&1\\1&0\end{pmatrix}$，就取「最大元素」$1$ 或「左上角元素」当增长因子，判它是否小于等于一。
为什么错：矩阵的长期增长由特征值决定，不由元素决定。Richardson 的 $G$ 只有 $1$ 与 $-8a\mu S$ 两类元素，单看元素会误以为「最多等于一」，实际特征值可以跑到单位圆外（$\theta=\pi/2$ 时为 $0.82$ 与 $-1.22$）。
正确做法：解特征方程 $\det(\lambda I-G)=0$，取 $|\lambda|$ 的最大值。

**易错点三：把必要条件当充要条件。**
错法：算出 $\rho(G)\le1$ 就宣布格式稳定。
为什么错：向量两层格式的 von Neumann 条件只是必要条件，$\rho(G)\le1$ 不能排除 $\|G^n\|$ 的瞬态增长。
正确做法：判不稳定时用 $\rho(G)>1$（充分）；判稳定时还要说明 $G$ 可对角化或给出范数估计。DF 的证明用的就是 $B$-范数自伴性。

**易错点四：相容性只看 $\Delta t,\Delta x\to0$。**
错法：写「当 $\Delta t,\Delta x\to0$ 时 $T\to0$，故相容」。
为什么错：DF 的修正项是 $\dfrac{a\Delta t^2}{\Delta x^2}u_{tt}$，若 $\Delta t=c\Delta x$，它趋于 $ac^2\ne0$，残差不趋于零。
正确做法：必须说明 $\Delta t/\Delta x\to0$，通常取 $\Delta t=O(\Delta x^2)$。

**易错点五：无条件稳定 ≠ 无条件收敛。**
错法：以为「DF 无条件稳定，所以随便取网格都能算」。
为什么错：DF 无条件稳定，但只条件相容。Lax 等价定理要求「相容 + 稳定」两个条件都满足。若在 $\Delta t=c\Delta x$ 下运行，格式稳定地收敛到另一个方程（双曲型修正方程）的解，不是原扩散方程的解。
正确做法：稳定性与相容性分开检查，缺一不可。

**易错点六：模板中心点画错。**
错法：把 DF 的模板也画成实心十字架，中心 $(j,n)$ 连上。
为什么错：Richardson 的中心项是 $-2u_j^n$，中心参与；DF 把它换成 $-(u_j^{n+1}+u_j^{n-1})$，中心节点 $(j,n)$ 根本不出现。
正确做法：Richardson 画实心十字架（五节点），DF 画空心十字架（四臂，中心打叉）。考试画模板题按此判分。

### 5.2 反例：常值模态不增长 ≠ 格式稳定

取 Richardson 格式，$a\mu$ 任意（例如 $a\mu=0.1$），考察 $\theta=0$（常值模态）与 $\theta=\pi$（最高频模态）两种极端。

- $\theta=0$：$S=0$，$G=\begin{pmatrix}0&1\\1&0\end{pmatrix}$，特征值 $\pm1$，$\rho=1$。常值分量既不增长也不衰减——这与真解中常值分量守恒一致。
- $\theta=\pi$：$S=1$，$G=\begin{pmatrix}-8a\mu&1\\1&0\end{pmatrix}$，特征值
$$\lambda=-4a\mu\pm\sqrt{16a^2\mu^2+1},$$
其中 $|\lambda_2|=4a\mu+\sqrt{16a^2\mu^2+1}>1$。取 $a\mu=0.1$，$|\lambda_2|=0.4+\sqrt{2.6}\approx2.012$，即最高频分量每步被放大约 $2$ 倍，$20$ 步后放大 $2^{20}\approx10^6$ 倍。

**结论**：只看 $\theta=0$ 会得到「$\rho=1$，稳定」的错误印象。稳定性要求对**所有** $\theta$ 一致成立，一个频率出圈就全盘皆输。这也是「$\rho(G)\le1$ 对所有 $\theta$」与「存在某个 $\theta$ 使 $\rho(G)=1$」的区别——后者不构成稳定。

**另一个反例（精度高但不稳定）**：在 Richardson 格式中取 $\Delta t^2=\Delta x^2/(2a)$，使 $u_{xxxx}$ 主项相消，局部截断误差升到三阶甚至更高。但 $\rho(G)$ 的计算与 $\Delta t,\Delta x$ 的具体取值无关，只要 $\theta\ne0$ 就有一根模大于 $1$。精度再高也救不了稳定性——这是本章最值得记住的反例。

## 6. 考点清单

### 6.1 考点与可操作判据

| 考点 | 可操作判据 | 重要度 | 标注 |
|---|---|---|---|
| 三层格式的构造 | 时间用 $\dfrac{u^{n+1}-u^{n-1}}{2\Delta t}$，空间用三点中心差；模板为实心十字架 | 高 | 【课堂强调】 |
| 截断误差的三步法 | 写成差商 ≈ 导数 → 全部移项 → 代真解、同点展开 | 高 | 【课堂强调】 |
| 时空二阶的来源 | 时间误差 $\dfrac{\Delta t^2}{6}u_{ttt}$，空间误差 $\dfrac{\Delta x^2}{12}u_{xxxx}$ | 高 | 【课堂强调】 |
| 辅助变量与矩阵组装 | $v_j^n=u_j^{n-1}$，$A_0=\begin{pmatrix}-4a\mu&1\\1&0\end{pmatrix}$，$A_1=A_{-1}=\begin{pmatrix}2a\mu&0\\0&0\end{pmatrix}$ | 高 | 【课堂强调】 |
| 放大矩阵 | $G=A_0+e^{i\theta}A_1+e^{-i\theta}A_{-1}=A_0+2\cos\theta A_1$ | 高 | 【课堂强调】 |
| 谱半径判据 | $\rho(G)>1\Rightarrow$ 不稳定；$\rho(G)\le1$ 只是必要条件 | 高 | 【课堂强调】 |
| Richardson 不稳定 | $\lambda_1\lambda_2=-1$，故必有一根模大于一 | 高 | 【课堂强调】 |
| DF 修正 | 把 $-2u_j^n$ 换成 $-(u_j^{n+1}+u_j^{n-1})$，空心十字架 | 高 | 【课堂强调】 |
| DF 条件相容 | 需 $\Delta t/\Delta x\to0$；取 $\Delta t=O(\Delta x^2)$ 才有二阶 | 高 | 【课堂强调】 |
| DF 无条件稳定 | $\rho(G)\le1$ 对一切 $\mu,\theta$ 成立；$G$ 可对称化 | 中 | 【复习推断】 |
| 修正方程 | $u_t=au_{xx}-\dfrac{a\Delta t^2}{\Delta x^2}u_{tt}+\cdots$ | 中 | 【复习推断】 |
| 程序验证 | 跑 Richardson 观察爆掉；DF 在 $\Delta t=\Delta x$ 与 $\Delta t=\Delta x^2$ 下对比 | 中 | 【课堂强调】 |

老师还留了一个程序作业：把 Richardson 格式真的跑一遍，观察它「算一算都爆掉」（录音 64:26）；再把 DF 在 $\Delta t=\Delta x$ 与 $\Delta t=\Delta x^2$ 两种取法下各跑一遍，对比结果。这个作业不是编程练习，而是把「不稳定」与「不相容」两种失效方式区分开：前者数值振荡指数增长，后者数值很平滑但收敛到错误的解。

### 6.2 三条主线的一句话总结

第一，三层格式的稳定性必须先把状态升维成 $(u^n,u^{n-1})$，放大因子随之变成放大矩阵；第二，$\rho(G)>1$ 足以判死一个格式，$\rho(G)\le1$ 却不足以判活；第三，Du Fort–Frankel 用「挖去中心点」换来了无条件稳定，但把相容性降成了条件相容，时间步长必须比空间步长小一个量级。

## 7. 三分钟自测

**1. 写出 Richardson 格式，并说明它为什么叫「三层显式格式」。**

答案要点：$\dfrac{u_j^{n+1}-u_j^{n-1}}{2\Delta t}=a\dfrac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{\Delta x^2}$。时间指标出现 $n-1,n,n+1$ 三层；解出 $u_j^{n+1}$ 后右端全是已知层，不需要解方程组，故显式。

**2. 为什么三层格式需要两个起步层？第二个起步层怎么来？**

答案要点：格式含 $u_j^{n-1}$，算 $u_j^1$ 时需要 $u_j^0$ 与 $u_j^{-1}$，而 $u^{-1}$ 没有定义。$u^0$ 由初值给出，$u^1$ 用同一个方程的两层格式（显式 Euler 或 Crank–Nicolson）单独算一层。

**3. 写出 Richardson 格式的局部截断误差主项，并说明「无条件二阶」的含义。**

答案要点：$T_j^n=\dfrac{\Delta t^2}{6}u_{ttt}-a\dfrac{\Delta x^2}{12}u_{xxxx}+O(\Delta t^4+\Delta x^4)=a\left(\dfrac{a\Delta t^2}{6}-\dfrac{\Delta x^2}{12}\right)u_{xxxx}+\cdots$。无论 $\Delta t/\Delta x$ 取何比值，主项都是这两个；这里的「无条件」指精度阶数，不是稳定性。

**4. 为什么不能先把格式乘 $2\Delta t$ 再算截断误差？**

答案要点：截断误差是每单位时间的残差，必须保留除以 $2\Delta t$ 的归一化。乘过之后残差多一个 $\Delta t$ 因子，首项阶数漂移，算出的不是原格式的 $T_j^n$。

**5. 引入辅助变量 $v_j^n=u_j^{n-1}$ 后，Richardson 格式的三个系数矩阵是什么？**

答案要点：$A_0=\begin{pmatrix}-4a\mu&1\\1&0\end{pmatrix}$，$A_1=A_{-1}=\begin{pmatrix}2a\mu&0\\0&0\end{pmatrix}$。第一行来自格式本身，第二行来自 $v_j^{n+1}=u_j^n$；$A_0$ 第二行 $(1,0)$ 是「记忆线」。

**6. 证明 Richardson 格式不稳定。**

答案要点：$G=\begin{pmatrix}-8a\mu S&1\\1&0\end{pmatrix}$，特征方程 $\lambda^2+8a\mu S\lambda-1=0$，两根之积 $-1$。若 $S>0$，必有一根模大于一（左根 $-4a\mu S-\sqrt{16a^2\mu^2S^2+1}$），故 $\rho(G)>1$，von Neumann 必要条件不成立。

**7. DF 格式怎么改？模板为什么叫「空心十字架」？**

答案要点：把空间差分中的 $-2u_j^n$ 换成 $-(u_j^{n+1}+u_j^{n-1})$。中心节点 $(j,n)$ 不再出现，模板只剩四个臂（上下左右），故称空心十字架。

**8. 为什么 DF 只是「有条件相容」？给出正确的网格取法。**

答案要点：截断误差含 $\dfrac{a\Delta t^2}{\Delta x^2}u_{tt}$。若 $\Delta t=c\Delta x$，该项为 $ac^2=O(1)$，不相容；需 $\Delta t/\Delta x\to0$，通常取 $\Delta t=O(\Delta x^2)$，此时整体二阶。

**9. DF 无条件稳定，为什么还可能算出错误的解？**

答案要点：稳定性只保证误差不被放大，不保证格式逼近原方程。若 $\Delta t$ 与 $\Delta x$ 同阶，格式稳定但不相容，收敛到修正方程 $u_t=au_{xx}-ac^2u_{tt}$ 的解，而不是原扩散方程的解。Lax 等价定理要求相容与稳定同时成立。

**10. 用 $\theta=\pi/2$、$a\mu=0.1$ 手算两种格式的特征值，说明差别。**

答案要点：Richardson $G=\begin{pmatrix}-0.4&1\\1&0\end{pmatrix}$，$\lambda=0.8198$ 与 $-1.2198$，一根出圈；DF $b=0.2$，$G=\begin{pmatrix}0&2/3\\1&0\end{pmatrix}$，$\lambda=\pm0.8165$，两根都在圈内。

<!-- 关键词：三层格式 三层显式格式 Richardson格式 理查森格式 实心十字架 时间中心差 局部截断误差 三步法 辅助变量 向量型网格函数 向量两层格式 放大矩阵 增长矩阵 放大因子 谱半径 谱范数 von Neumann条件 Fourier模态 差分稳定性 Du Fort-Frankel格式 DF格式 空心十字架 条件相容 无条件稳定 修正方程 双曲型方程 网比 二次方程根估计 B范数 滞后两步 -->

