# 9月28日笔记：路径积分与 Wick Rotation

说明：本文主要依据手写笔记 QFT Note 20260928.pdf 转写整理。原笔记有少量字迹不清或上下页承接处，我在不删减主要内容的前提下补足了必要推导，并在容易出错的符号处加了说明。本文中的行内公式用单对 <code>&#36;...&#36;</code>，块公式用 <code>&#36;&#36;...&#36;&#36;</code>，便于粘贴到语雀。

## 0. 本次笔记的主线

本次课的主题是从一维量子谐振子的欧氏路径积分出发，说明 Wick rotation 的物理和数学含义，然后推广到一般离散力学体系，再推广到 $`3+1`$ 维 Klein-Gordon 场。核心逻辑可以概括为：

1. 先在欧氏时间 $`\tau`$ 中计算自由高斯积分，得到欧氏二点函数。

2. 将欧氏时间解析延拓回 Minkowski 时间 $`t`$，得到含时间排序的 Feynman propagator。

3. 为了让振荡积分变成收敛的高斯积分，需要同时理解时间轮廓和频率轮廓的旋转。

4. 自由理论是高斯理论，因此所有高阶关联函数都由二点函数通过 Wick 定理给出。

5. 对一般有限自由度系统，插入位置完备基并用 Trotter 公式，推出路径积分。

6. 对 Klein-Gordon 场，将有限个 $`q_i`$ 推广为无限多个自由度；Minkowski 变量记作 $`\varphi(t,\vec x)`$，Wick rotation 后的欧氏变量记作 $`\phi(\tau,\vec x)`$，并得到正定的欧氏作用量 $`S_E`$。

下面按照笔记顺序整理。

## 1. 欧氏谐振子的 Fourier 表示和二点函数

先考虑 $`0+1`$ 维的自由场，也就是量子谐振子。欧氏作用量可写为

```math
S_E[\phi]=\frac{1}{2}\int d\tau\left[\left(\frac{d\phi}{d\tau}\right)^2+\omega_0^2\phi^2\right].
```

这里 $`\tau`$ 是 Euclidean time。采用 Fourier 变换约定

```math
\tilde\phi(\nu)=\int d\tau\, e^{i\nu\tau}\phi(\tau),
```

```math
\phi(\tau)=\int \frac{d\nu}{2\pi}\, e^{-i\nu\tau}\tilde\phi(\nu).
```

若 $`\phi(\tau)`$ 是实场，则

```math
\tilde\phi(\nu)^*=\tilde\phi(-\nu).
```

将 Fourier 展开代入欧氏作用量。因为

```math
\partial_\tau \phi(\tau)=\int \frac{d\nu}{2\pi}(-i\nu)e^{-i\nu\tau}\tilde\phi(\nu),
```

所以动能项给出 $`\nu^2`$，势能项给出 $`\omega_0^2`$。利用 $`\tau`$ 积分产生的 delta 函数，作用量变为

```math
S_E=\frac{1}{2}\int \frac{d\nu}{2\pi}\left(\nu^2+\omega_0^2\right)\tilde\phi(\nu)\tilde\phi(-\nu).
```

因为实场满足 $`\tilde\phi(-\nu)=\tilde\phi(\nu)^*`$，也可写作

```math
S_E=\frac{1}{2}\int \frac{d\nu}{2\pi}\left(\nu^2+\omega_0^2\right)|\tilde\phi(\nu)|^2.
```

若只对正频率 $`u>0`$ 积分，则正负频率不再独立，笔记中写成类似

```math
S_E=\int_0^\infty \frac{d\nu}{2\pi}\left(\nu^2+\omega_0^2\right)|\tilde\phi(\nu)|^2.
```

离散化时令频率间隔为 $`\triangle\nu`$，则

```math
S_E\simeq \sum_{\nu>0}\frac{\triangle\nu}{2\pi}\left(\nu^2+\omega_0^2\right)|\tilde\phi(\nu)|^2.
```

把每个正频率模展开为

```math
\tilde\phi(\nu)=a_\nu+i b_\nu,
```

其中 $`a_\nu,b_\nu`$ 是实变量。由于每个模式的积分都是普通的二维高斯积分，得到

```math
\langle \tilde\phi(\nu)\tilde\phi(\nu)\rangle=0,
```

```math
\langle \tilde\phi(\nu)^*\tilde\phi(\nu)\rangle= \frac{2\pi}{\triangle\nu\left(\nu^2+\omega_0^2\right)}.
```

连续极限下，对任意两个频率，二点函数写成

```math
\langle \tilde\phi(\nu_1)\tilde\phi(\nu_2)\rangle =\frac{2\pi\delta(\nu_1+\nu_2)}{\nu_1^2+\omega_0^2}.
```

这里的 $`\delta(\nu_1+ u_2)`$ 表明自由实场的两个 Fourier 模必须动量相反，也就是 $`u_2=-\nu_1`$。

回到 $`\tau`$ 空间：

```math
\begin{aligned} \langle\phi(\tau_1)\phi(\tau_2)\rangle &=\int \frac{d\nu_1}{2\pi}\frac{d\nu_2}{2\pi} e^{-i\nu_1\tau_1}e^{-i\nu_2\tau_2} \langle\tilde\phi(\nu_1)\tilde\phi(\nu_2)\rangle\\ &=\int \frac{d\nu}{2\pi}\frac{e^{-i\nu(\tau_1-\tau_2)}}{\nu^2+\omega_0^2}. \end{aligned}
```

这个积分可以用留数或标准 Fourier 变换求出：

```math
\langle\phi(\tau_1)\phi(\tau_2)\rangle =\frac{1}{2\omega_0}e^{-\omega_0|\tau_1-\tau_2|}.
```

从路径积分角度，同一个对象写成

```math
\langle0|\hat\phi(\tau_1)\hat\phi(\tau_2)|0\rangle =\frac{\int D\phi\,\phi(\tau_1)\phi(\tau_2)e^{-S_E[\phi]}} {\int D\phi\,e^{-S_E[\phi]}}.
```

这一步是后面从欧氏路径积分回到 Minkowski 路径积分的基础。

## 2. 从欧氏二点函数回到实时间传播子

现在考虑 Minkowski 时间中的场算符二点函数。为了区分 Wick rotation 前后，下面约定：Minkowski 时间中的算符写作 $`\hat\varphi(t)`$，Wick rotation 后的欧氏变量写作 $`\phi(\tau)`$；如果强调欧氏理论中的算符，也写作 $`\hat\phi(\tau)`$。经典路径积分变量不加 hat。

先令 $`t`$ 有一个很小的负虚部，即 $`\operatorname{Im}t<0`$。如果 $`t`$ 是纯虚数，并且 $`\operatorname{Im}t<0`$，可写为

```math
\tau=i t>0.
```

欧氏结果

```math
\langle \phi(\tau)\phi(0)\rangle_E =\frac{1}{2\omega_0}e^{-\omega_0\tau}
```

解析延拓后变成

```math
\langle0|\hat\varphi(t)\hat\varphi(0)|0\rangle =\frac{1}{2\omega_0}e^{-i\omega_0 t},\qquad \operatorname{Im}t<0.
```

如果把算符顺序反过来，利用时间平移不变性

```math
\langle0|\hat\varphi(0)\hat\varphi(t)|0\rangle =\langle0|\hat\varphi(-t)\hat\varphi(0)|0\rangle,
```

当相应变量处在另一侧解析区域时得到

```math
\langle0|\hat\varphi(0)\hat\varphi(t)|0\rangle =\frac{1}{2\omega_0}e^{+i\omega_0 t}.
```

定义 Feynman propagator

```math
\Delta(t)=\langle0|T\{\hat\varphi(t)\hat\varphi(0)\}|0\rangle.
```

于是

```math
\Delta(t)= \begin{cases} \dfrac{1}{2\omega_0}e^{-i\omega_0 t}, & t>0,\\[6pt] \dfrac{1}{2\omega_0}e^{+i\omega_0 t}, & t<0. \end{cases}
```

也就是

```math
\Delta(t)=\frac{1}{2\omega_0}e^{-i\omega_0|t|}.
```

这个函数在 $`t=0`$ 处连续，但导数有跳变，所以它不是普通意义下的光滑函数。这一点与它作为微分算符 Green 函数的身份一致：源项在 $`t=0`$ 给出 delta 函数。

对于复时间，笔记中引入了沿复时间轮廓的排序。直观上，算符的次序不是简单地按实部排序，而是按选定的复时间路径排序。若路径从第二象限单调走向第四象限，那么沿路径的排序与通常 Feynman time ordering 可以一致地连接起来。

通常实时间排序为

```math
T\hat\varphi(t_1)\hat\varphi(t_2)= \begin{cases} \hat\varphi(t_1)\hat\varphi(t_2), & \operatorname{Re}t_1>\operatorname{Re}t_2,\\ \hat\varphi(t_2)\hat\varphi(t_1), & \operatorname{Re}t_1<\operatorname{Re}t_2. \end{cases}
```

在 Wick rotation 的复时间轮廓上，更准确的说法是：沿着轮廓从初态端到末态端排列算符；当轮廓选成从第二象限到第四象限的斜线时，这个轮廓排序可以解析延拓为 Feynman 的时间排序。

## 3. Wick rotation 的轮廓含义

欧氏二点函数的积分形式是

```math
\langle \phi(\tau_1)\phi(\tau_2)\rangle_E =\int_{-\infty}^{+\infty}\frac{d\nu}{2\pi} \frac{e^{-i\nu(\tau_1-\tau_2)}}{\nu^2+\omega_0^2}.
```

解析延拓到实时间后，对应的对象是

```math
\langle0|T\hat\varphi(t_1)\hat\varphi(t_2)|0\rangle.
```

Wick rotation 的关键不只是把 $`t`$ 写成 $`-i\tau`$，还包括积分变量的轮廓也要相应旋转，否则指数因子可能不收敛。笔记中强调了两个要求：

1. 旋转频率变量的积分轮廓，使 $`\nu(t_1-t_2)`$ 或 $`\omega(t_1-t_2)`$ 保持在合适的方向上，避免指数因子在无穷远发散。

2. 时间积分路径要保持在可定义时间排序的复时间轮廓上，使得解析延拓后的对象仍是 Feynman time-ordered correlator。

为了更清楚地看出这个过程，可以把 $`t`$ 平面和 $`\omega`$ 平面分别画成三步。

### 3.1 $`t`$ 平面的三步

第一步，Minkowski 理论中时间沿实轴取值，算符按实时间排序：

t 平面第一步：实时间围道 

![图 17](./images/fig017.png)

第二步，将时间轮廓顺时针转向负虚轴方向，也就是向 $`t=-i\tau`$ 的方向旋转。实际推导中通常先转到接近 $`90^\circ`$ 的方向，而不是一开始就把所有东西都压到虚轴上：

t 平面第二步：接近欧氏方向 

![图 18](./images/fig018.png)

第三步，当 $`i\epsilon`$ 边界条件已经规定好后，可以把实时间传播子理解为实轴附近的边界值。也就是说，回到实时间写法时，奇点如何绕开已经由 $`i\epsilon`$ 规定：

t 平面第三步：带 i epsilon 的实时间边界值 

![图 19](./images/fig019.png)

这三步对应的物理直观是：欧氏方向给出收敛的高斯积分；回到实时间时，时间排序和边界条件不是自动消失，而是被保存在 $`i\epsilon`$ prescription 里。

### 3.2 $`\omega`$ 平面的三步

令

```math
\nu=-i\omega,
```

则 $`d\nu=-i d\omega`$。当 $`\nu`$ 沿实轴从 $`-\infty`$ 到 $`+\infty`$ 变化时，$`\omega=i\nu`$ 沿虚轴变化。代入有

```math
\nu^2+\omega_0^2=-\omega^2+\omega_0^2.
```

第一步，变量替换之后，$`\omega`$ 的积分围道在虚轴上，而分母的零点在 $`\omega=\pm\omega_0`$：

omega 平面第一步：虚轴围道 

![图 20](./images/fig020.png)

第二步，把 $`\omega`$ 围道向实轴方向旋转，先转到接近实轴的位置。这时可以看出，如果极点仍在实轴上，围道不能直接压到实轴，否则会撞上极点：

omega 平面第二步：接近实轴但受极点阻挡 

![图 21](./images/fig021.png)

第三步，加入 Feynman 的 $`i\epsilon`$ prescription，将两个极点无穷小地移开：

```math
+\omega_0\to +\omega_0-i\epsilon, \qquad -\omega_0\to -\omega_0+i\epsilon.
```

这样就可以把围道放到实数轴上，得到实时间的 Feynman propagator：

omega 平面第三步：移动极点并把围道放到实轴 

![图 22](./images/fig022.png)

形式上，变量替换给出

```math
\int_{-\infty}^{+\infty}\frac{d\nu}{2\pi} \frac{e^{-i\nu(t_1-t_2)}}{\nu^2+\omega_0^2} = \int_{-i\infty}^{+i\infty}\frac{d\omega}{2\pi i} \frac{e^{-i\omega(t_1-t_2)}}{-\omega^2+\omega_0^2}.
```

加入 $`i\epsilon`$ 后，与本页笔记一致的 Feynman 形式是

```math
\langle0|T\hat\varphi(t_1)\hat\varphi(t_2)|0\rangle =\int_{-\infty}^{+\infty}\frac{-i\,d\omega}{2\pi} \frac{e^{-i\omega(t_1-t_2)}}{-\omega^2+\omega_0^2-i\epsilon}.
```

等价地，把分母整体乘以 $`-1`$，也可写为更常见的形式

```math
\Delta_F(t_1-t_2)= \int_{-\infty}^{+\infty}\frac{d\omega}{2\pi} \frac{i\,e^{-i\omega(t_1-t_2)}}{\omega^2-\omega_0^2+i\epsilon}.
```

在笔记中，极点的移动与时间轮廓的方向是配套的：时间轮廓和频率轮廓要反向配合旋转，保证指数中类似 $`\omega t`$ 的组合不会导致积分发散。

推广到四维时，要同时旋转时间分量和能量分量。笔记中采用的定义是

```math
x_4:=x^4:=i x^0,
```

```math
k_4:=k^4:=i k^0.
```

这样 Minkowski 内积中的时间部分可以和欧氏四维内积对应起来。若使用度规约定使

```math
-p^0x^0+\vec p\cdot\vec x
```

出现在指数里，则 Wick rotation 后可写成

```math
-p^0x^0+\vec p\cdot\vec x =k_4x_4+k_1x_1+k_2x_2+k_3x_3.
```

也就是说，欧氏空间中自然出现的是正定内积

```math
k_E\cdot x_E=\sum_{\mu=1}^4 k_\mu x_\mu.
```

这就是后面欧氏 Klein-Gordon 作用量呈现 $`SO(4)`$ 对称性的原因。

## 4. Wick 定理：自由理论中的高阶关联函数

自由理论的路径积分是高斯积分，因此所有高阶关联函数都由二点函数决定。算符形式写作

```math
\langle0|T\hat\varphi(t_1)\cdots\hat\varphi(t_n)|0\rangle.
```

路径积分表示中，积分变量是经典场变量，所以不加 hat：

```math
\langle0|T\hat\varphi(t_1)\cdots\hat\varphi(t_n)|0\rangle =\frac{\int D\varphi\,\varphi(t_1)\cdots\varphi(t_n)e^{iS[\varphi]}} {\int D\varphi\,e^{iS[\varphi]}}.
```

当自由作用量 $`S[\varphi]`$ 是 $`\varphi`$ 的二次型时，路径积分是高斯型。若 $`n`$ 为奇数，由于作用量在 $`\varphi\to-\varphi`$ 下不变，而插入的 $`\varphi(t_1)\cdots\varphi(t_n)`$ 变号，所以积分为零：

```math
\langle0|T\hat\varphi(t_1)\cdots\hat\varphi(t_n)|0\rangle=0, \qquad n\ \text{为奇数}.
```

若 $`n`$ 为偶数，则结果是所有两两配对的和：

```math
\langle0|T\hat\varphi(t_1)\cdots\hat\varphi(t_n)|0\rangle =\sum_{\text{all pairings}} \Delta(t_{i_1}-t_{i_2})\cdots \Delta(t_{i_{n-1}}-t_{i_n}).
```

配对数为

```math
(n-1)!!=(n-1)(n-3)\cdots 1.
```

例如四点函数为

```math
\begin{aligned} \langle0|T\hat\varphi_1\hat\varphi_2\hat\varphi_3\hat\varphi_4|0\rangle &=\langle0|T\hat\varphi_1\hat\varphi_2|0\rangle \langle0|T\hat\varphi_3\hat\varphi_4|0\rangle\\ &\quad+\langle0|T\hat\varphi_1\hat\varphi_3|0\rangle \langle0|T\hat\varphi_2\hat\varphi_4|0\rangle\\ &\quad+\langle0|T\hat\varphi_1\hat\varphi_4|0\rangle \langle0|T\hat\varphi_2\hat\varphi_3|0\rangle. \end{aligned}
```

这里简写 $`\hat\varphi_i=\hat\varphi(t_i)`$。这就是 Wick theorem 的基本内容。

## 5. 从有限自由度量子力学推出路径积分

接下来笔记从有限自由度系统出发，推导一般路径积分形式。考虑 $`n`$ 个正则坐标和动量，满足

```math
[Q_i,P_j]=i\delta_{ij}.
```

Hamiltonian 取为

```math
H=\sum_{i=1}^n\frac{P_i^2}{2Z}+V(Q_1,\ldots,Q_n)=K+V.
```

这里 $`Z`$ 是动能项前的常数，$`K`$ 是动能，$`V`$ 是势能。考虑只依赖于坐标的算符

```math
F_a(t)=F_a(Q_1(t),\ldots,Q_n(t)).
```

要计算的量是类似

```math
X=\langle0|T\{F_1(t_1)\cdots F_N(t_N)\}|0\rangle.
```

Heisenberg picture 中

```math
F_R(t_R)=e^{iHt_R}F_R(0)e^{-iHt_R}.
```

为了推出路径积分，引入两个端点时间 $`t_+`$ 和 $`t_-`$，并把真空投影包含在复时间端点的极限中。可把关联函数写成比值

```math
X=\frac{A}{B},
```

其中

```math
A=\langle 1|e^{-iH(t_+-t_1)}F_1(0)e^{-iH(t_1-t_2)}F_2(0) \cdots F_N(0)e^{-iH(t_N-t_-)}|2\rangle,
```

```math
B=\langle 1|e^{-iH(t_+-t_-)}|2\rangle.
```

当端点沿复时间方向取到无穷远，即一端 $`\operatorname{Im}t\to +\infty`$，另一端 $`\operatorname{Im}t\to -\infty`$ 时，初末态中非真空能级会被指数压低，最后只剩真空贡献。因此端点波函数的具体形式在比值中不再重要。

### 5.1 插入位置完备基

位置本征态记为 $`|q\rangle`$，其中

```math
q=(q_1,\ldots,q_n),
```

并满足

```math
Q_i(0)|q\rangle=q_i|q\rangle.
```

完备性为

```math
\int dq\,|q\rangle\langle q|=1,
```

其中

```math
\int dq=\int_{-\infty}^{+\infty}dq_1\cdots\int_{-\infty}^{+\infty}dq_n.
```

对于只依赖坐标的算符 $`F_a(0)`$，有

```math
F_a(0)=\int dq\,F_a(q)|q\rangle\langle q|.
```

在每个时间切片之间插入完备基，传播核定义为

```math
U(q,t;q',t')=\langle q|e^{-iH(t-t')}|q'\rangle.
```

于是分子 $`A`$ 变成许多 $`q`$ 积分的乘积，形式上为

```math
\begin{aligned} A=&\int dq^{(1)}\cdots dq^{(w)}\, \psi_1^*(q^{(1)}) U(q^{(1)},t^{(1)};q^{(2)},t^{(2)})\cdots \\ &\quad\times F_1(q(t_1))\cdots F_N(q(t_N))\cdots U(q^{(w-1)},t^{(w-1)};q^{(w)},t^{(w)}) \psi_2(q^{(w)}). \end{aligned}
```

分母 $`B`$ 同理，只是没有 $`F_a`$ 的插入。这里 $`\psi_1,\psi_2`$ 是端点态在位置表象下的波函数。取真空投影极限后，它们在 $`A/B`$ 中不影响最终关联函数。

### 5.2 短时间传播核和 Trotter 公式

将时间切得足够细，对短时间间隔 $`\Delta t=t-t'`$，用 Suzuki-Trotter 公式：

```math
e^{-iH\Delta t}=e^{-iK\Delta t}e^{-iV\Delta t}+O((\Delta t)^2).
```

于是

```math
U(q,t;q',t') \simeq \langle q|e^{-iK\Delta t}|q'\rangle e^{-iV(q')\Delta t}.
```

动能项给出 Gaussian 核。对 $`n`$ 个自由度，

```math
\langle q|e^{-iK\Delta t}|q'\rangle =\left(\frac{Z}{2\pi i\Delta t}\right)^{n/2} \exp\left[\frac{iZ}{2\Delta t}\sum_{j=1}^n(q_j-q_j')^2\right].
```

因此

```math
U(q,t;q',t')\simeq \left(\frac{Z}{2\pi i\Delta t}\right)^{n/2} \exp\left\{i\Delta t\left[\frac{Z}{2}\sum_{j=1}^n\left(\frac{q_j-q_j'}{\Delta t}\right)^2-V(q')\right]\right\}.
```

令

```math
L(q,\dot q)=\frac{Z}{2}\sum_{j=1}^n\dot q_j^2-V(q),
```

则连续极限给出路径积分

```math
X= \frac{\int Dq\,F_1(q(t_1))\cdots F_N(q(t_N)) \exp\left(i\int_C dt\,L(q,\dot q)\right)} {\int Dq\, \exp\left(i\int_C dt\,L(q,\dot q)\right)}.
```

这里 $`C`$ 是复时间轮廓，路径积分测度形式上为

```math
Dq=\eta\prod_{t\in C}dq_1(t)\cdots dq_n(t),
```

其中 $`\eta`$ 是所有短时间 Gaussian 归一化因子的乘积，形如

```math
\eta=\prod_{\text{time slices}}\left(\frac{Z}{2\pi i\Delta t}\right)^{n/2}.
```

由于最终计算的是分子和分母的比值，这些整体归一化因子通常会相互抵消。

## 6. Klein-Gordon 场的路径积分

有限自由度系统中的 $`q_i(t)`$ 推广到场论中，就是每个空间点都有一个自由度。对 Klein-Gordon 场，坐标变量变为

```math
\varphi(x)
```

这是无限多个自由度的连续系统。Minkowski 空间中的 Klein-Gordon Lagrangian density 按笔记使用的符号写为

```math
\mathcal L_{KG} =-\frac{1}{2}\partial_\mu\varphi\partial^\mu\varphi -\frac{1}{2}m^2\varphi^2.
```

在常用的 $`(-,+,+,+)`$ 度规下，上式等价于

```math
\mathcal L_{KG} =\frac{1}{2}(\partial_t\varphi)^2 -\frac{1}{2}(\nabla\varphi)^2 -\frac{1}{2}m^2\varphi^2.
```

路径积分形式的二点函数为

```math
\langle0|T\hat\varphi(x)\hat\varphi(y)|0\rangle =\frac{\int D\varphi\,\varphi(x)\varphi(y)e^{iS[\varphi]}} {\int D\varphi\,e^{iS[\varphi]}}.
```

其中

```math
S[\varphi]=\int d^4x\,\mathcal L[\varphi],
```

形式测度为

```math
D\varphi=\prod_x d\varphi(x).
```

这句话的意思是：在每个时空格点上都有一个积分变量 $`\varphi(x)`$；连续极限下自由度数目无穷多。左边的 $`\hat\varphi`$ 是 Hilbert 空间中的场算符，右边路径积分里的 $`\varphi`$ 是经典积分变量。

## 7. Minkowski 作用量到欧氏作用量

做 Wick rotation：

```math
t=-i\tau, \qquad \varphi(t,\vec x)=\phi(\tau,\vec x).
```

也就是说，替换前的 Minkowski 场变量记为 $`\varphi(t,\vec x)`$，替换后的 Euclidean 场变量记为 $`\phi(\tau,\vec x)`$。笔记中也写作 $`i t=\tau=x_4`$。由于

```math
\partial_t\varphi=i\partial_\tau\phi, \qquad dt=-i d\tau,
```

Minkowski 作用量指数中的 $`iS`$ 会变成 $`-S_E`$。从

```math
iS=i\int dt\,d^3x\left[ \frac{1}{2}(\partial_t\varphi)^2 -\frac{1}{2}(\nabla\varphi)^2 -\frac{1}{2}m^2\varphi^2 \right]
```

出发，代入 $`t=-i\tau`$，并把轮廓转成实的 $`\tau`$ 积分，得到

```math
iS=-\int d\tau\,d^3x\left[ \frac{1}{2}(\partial_\tau\phi)^2 +\frac{1}{2}(\nabla\phi)^2 +\frac{1}{2}m^2\phi^2 \right].
```

因此定义欧氏作用量

```math
S_E[\phi]=\int d\tau\,d^3x\left[ \frac{1}{2}(\partial_\tau\phi)^2 +\frac{1}{2}(\nabla\phi)^2 +\frac{1}{2}m^2\phi^2 \right].
```

也可以写为

```math
S_E[\phi]=\int d^4x_E\left[ \frac{1}{2}\sum_{\mu=1}^4(\partial_\mu\phi)^2 +\frac{1}{2}m^2\phi^2 \right].
```

这说明

```math
e^{iS[\varphi]}\quad\longrightarrow\quad e^{-S_E[\phi]}.
```

欧氏作用量是 $`\phi`$ 的正定二次型，因此欧氏路径积分更像普通高斯积分；同时它显式具有 $`SO(4)`$ 对称性。这也是笔记中写 “quadratic in $`\phi`$ and manifests $`SO(4)`$ symmetry” 的含义。

于是欧氏场论中的二点函数为

```math
\langle\phi(x_E)\phi(y_E)\rangle_E =\frac{\int D\phi\,\phi(x_E)\phi(y_E)e^{-S_E[\phi]}} {\int D\phi\,e^{-S_E[\phi]}}.
```

解析延拓回 Minkowski 空间后，它对应 Feynman time-ordered propagator。

## 8. 欧氏四维动量空间表示

最后一页笔记开始写欧氏四维 Fourier 展开。采用

```math
\phi(x)=\int \frac{d^4k_E}{(2\pi)^4}\,\tilde\phi(k)e^{ik\cdot x}.
```

其中

```math
k\cdot x=k_1x_1+k_2x_2+k_3x_3+k_4x_4.
```

在 Wick rotation 后，

```math
x_4=i x^0, \qquad k_4=i k^0,
```

所以

```math
k\cdot x=\vec k\cdot\vec x-k^0x^0.
```

欧氏动量积分测度为

```math
d^4k_E=dk_1\,dk_2\,dk_3\,dk_4.
```

并且

```math
k_E^2=k_1^2+k_2^2+k_3^2+k_4^2.
```

将 Fourier 展开代入欧氏作用量。由于

```math
\partial_\mu\phi(x)=\int\frac{d^4k_E}{(2\pi)^4}\,i k_\mu\tilde\phi(k)e^{ik\cdot x},
```

并利用

```math
\int d^4x\,e^{i(k+k')\cdot x}=(2\pi)^4\delta^{(4)}(k+k'),
```

得到标准形式

```math
S_E=\frac{1}{2}\int\frac{d^4k_E}{(2\pi)^4} \left(k_E^2+m^2\right)\tilde\phi(k)\tilde\phi(-k).
```

若 $`\phi(x)`$ 为实场，则

```math
\tilde\phi(-k)=\tilde\phi(k)^*,
```

所以也可写为

```math
S_E=\frac{1}{2}\int\frac{d^4k_E}{(2\pi)^4} \left(k_E^2+m^2\right)|\tilde\phi(k)|^2.
```

这就是自由 Klein-Gordon 场在欧氏动量空间中的高斯形式。由此可直接读出欧氏传播子

```math
\langle\tilde\phi(k)\tilde\phi(k')\rangle_E =(2\pi)^4\delta^{(4)}(k+k')\frac{1}{k_E^2+m^2}.
```

回到坐标空间，

```math
G_E(x-y)=\langle\phi(x)\phi(y)\rangle_E =\int\frac{d^4k_E}{(2\pi)^4} \frac{e^{ik\cdot(x-y)}}{k_E^2+m^2}.
```

这与前面 $`0+1`$ 维谐振子的结果完全平行：

```math
\nu^2+\omega_0^2 \quad\longrightarrow\quad k_E^2+m^2.
```

## 9. 与手写页对应关系

- 第 1-2 页：欧氏谐振子的 Fourier 展开、高斯积分、$`\langle\phi(\tau_1)\phi(\tau_2)\rangle_E`$ 的计算。

- 第 3 页：从欧氏时间解析延拓到实时间，得到 $`\Delta(t)=\frac{1}{2\omega_0}e^{-i\omega_0|t|}`$。

- 第 4-6 页：time ordering、Wick rotation、频率轮廓旋转、$`i\epsilon`$ prescription、四维 $`x^0,p^0`$ 的反向旋转。

- 第 7 页：自由高斯理论中的 Wick theorem。

- 第 8-10 页：一般有限自由度系统的路径积分推导，包含插入位置完备基和 Trotter 公式。

- 第 11 页：Klein-Gordon 场的路径积分，Minkowski 作用量到欧氏作用量的推导。

- 第 12 页：欧氏四维 Fourier 展开和 $`S_E`$ 的动量空间形式。

## 10. 容易混淆的符号和校正说明

2. $`t=-i\tau`$ 与 $`\tau=i t`$ 是同一句话的两种写法。关键是 $`e^{iS}`$ 变成 $`e^{-S_E}`$。

3. Wick rotation 不是单纯替换变量，还包含复平面上积分轮廓的变形。$`i\epsilon`$ 正是规定绕开极点的方式。

4. 本文保留了笔记中的 Lagrangian 符号约定 $`\mathcal L_{KG}=-\frac12\partial_\mu\varphi\partial^\mu\varphi-\frac12m^2\varphi^2`$。若换用另一种度规约定，整体写法会变，但最终 Feynman propagator 和欧氏作用量的正定形式不变。

5. 第 12 页的最后一句 “Can show that” 后面笔记基本停在 $`S_E`$ 的动量空间表达式；本文把这个推导补全到欧氏传播子，作为自然延续。
