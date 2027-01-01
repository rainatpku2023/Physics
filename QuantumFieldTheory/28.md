# 11月4日笔记：Ward-Takahashi 恒等式、动量减除与重整化群

2026 年 11 月 4 日，原稿共 9 页。按课堂顺序整理，并补充减除公式与标度关系的推导。采用度规 $`(-,+,\ldots,+)`$，所有顶角动量流入；时间排序为 $`\mathrm T`$，传播子为 $`\Delta`$，处方统一为 $`i\epsilon`$。

## 1. 记号整理

原稿的 # 不是同一个数，改为以下不同记号：

- $`c_m,c_Z`$：自能中与动量无关及正比于 $`k^2`$ 的局域减除系数。

- $`c_g`$：三点顶角的局域减除系数。

- $`\zeta_\mu`$：$`\mu`$ 方案下传播子在物理极点的留数。

- $`C_\phi(\mu)`$：相对于单位留数场的有限重标度，满足 $`\zeta_\mu=C_\phi(\mu)^2`$。

- $`\gamma_\phi`$：无穷小场重标度率。

$`m`$ 始终表示物理极点质量；$`\omega(\mu)`$ 表示减除方案中的质量参数。原稿写作 $`\omega_0`$，这里去掉下标，避免与固定的裸参数混淆。定义六维无量纲耦合

```math
\alpha(\mu)=\frac{g(\mu)^2}{(4\pi)^3}.
```

本次统一定义自能 $`\Sigma_\mu`$ 为

```math
\widehat\Delta_\mu(k)^{-1}=k^2+\omega(\mu)^2-i\epsilon-\Sigma_\mu(k^2).
```

若使用分母中加自能的约定，则该自能等于 $`-\Sigma_\mu`$。原稿第 3 页的加号与第 4 页及最后的展开不一致，本文统一采用上述减号。

## 2. 从作用量变分到 Ward–Takahashi 恒等式

### 2.1 复习 Schwinger–Dyson 方程

对于多种标量场，

```math
\begin{aligned} &i\left\langle\mathrm T\left\{\frac{\delta S}{\delta\phi_a(x)} \phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\right\}\right\rangle\\ &+\sum_{j=1}^n\delta_{aa_j}\delta^{(d)}(x-x_j) \left\langle\mathrm T\left\{\prod_{r\ne j}\phi_{a_r}(x_r)\right\}\right\rangle=0. \end{aligned}
```

其中 $`\delta S/\delta\phi_a`$ 正是经典 Euler–Lagrange 表达式。第二行是局域变分作用到各个插入场时产生的接触项。

### 2.2 全导数变分与 Noether 流

设一个无穷小变换为 $`\delta\phi_a=\varepsilon_a`$，且相应 Lagrangian 变化为 $`\delta\mathcal L=\partial_\mu K^\mu`$。这里全导数性质是对所考虑变换的要求，不是任意局域平移都满足的性质。直接展开并分部积分：

```math
\begin{aligned} \delta\mathcal L &=\sum_a\left[\frac{\partial\mathcal L}{\partial\phi_a}\varepsilon_a +\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\partial_\mu\varepsilon_a\right]\\ &=\sum_a\frac{\delta S}{\delta\phi_a}\varepsilon_a +\partial_\mu\left[\sum_a\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\varepsilon_a\right]. \end{aligned}
```

定义

```math
j^\mu=\sum_a\frac{\partial\mathcal L}{\partial(\partial_\mu\phi_a)}\varepsilon_a-K^\mu,
```

于是得到不必先施加运动方程的恒等式

```math
\sum_a\frac{\delta S}{\delta\phi_a}\varepsilon_a=-\partial_\mu j^\mu.
```

经典解上右侧为零，即流守恒；积分全导数时需使边界通量消失，通常由边界条件保证，不能只凭“场在无穷远消失”忽略所有可能的边界贡献。

### 2.3 关联函数中的流守恒

对与场无关的变换系数，将上式代入 Schwinger–Dyson 方程：

```math
\begin{aligned} &-i\partial_\mu\left\langle\mathrm T\{j^\mu(x)\phi_{a_1}(x_1)\cdots\phi_{a_n}(x_n)\}\right\rangle\\ &+\sum_j\delta^{(d)}(x-x_j) \left\langle\mathrm T\left\{\phi_{a_1}(x_1)\cdots \varepsilon_{a_j}(x_j)\cdots\phi_{a_n}(x_n)\right\}\right\rangle=0. \end{aligned}
```

每一项用变换后的场替换第 $`j`$ 个场，并非额外乘上一个该场。这是原稿的 Ward–Takahashi 结构。一般内部对称变换 $`\delta\phi_a=\theta R_a[\phi]`$ 应通过路径积分换元推导，接触项用 $`R_{a_j}`$ 替换相应场；若测度不变且不存在异常，仍得到相应恒等式。场依赖变换不能无条件按普通函数乘到已积分的 Schwinger–Dyson 方程上。

## 3. 为什么引入新的减除方案

六维三次理论的在壳方案曾取

```math
\Sigma(-m^2)=0,\qquad\Sigma'(-m^2)=0,\qquad V_3(0,0,0)=g.
```

高能计算会出现 $`\alpha\ln(E/m)`$。当对数很大时，固定阶微扰的高阶项可能不再小。可像 Taylor 展开选择更接近计算点的展开中心那样，改在能标 $`\mu\sim E`$ 处定义参数；这是一种重整化／减除方案，不是新的积分方法。

采用动量减除条件

```math
\Sigma_\mu(\mu^2)=0,\qquad\Sigma_\mu'(\mu^2)=0,
```

```math
V_{3,\mu}(k_1,k_2,k_3)=g(\mu) \quad\text{在}\quad k_1+k_2+k_3=0,\quad k_i^2=\mu^2.
```

这是离壳的类空／Euclidean 对称点，不是三个真实在壳粒子的物理散射点。由动量守恒得 $`k_i\cdot k_j=-\mu^2/2`$；Euclidean 图像中三个长度为 $`\mu`$ 的动量首尾构成等边三角形。

## 4. 一圈自能与两次减除

理论参数写为

```math
\mathcal L=-\frac12\partial_\mu\phi\partial^\mu\phi -\frac12\omega^2\phi^2+\frac g6\phi^3+\text{反项}.
```

鱼形自能图不包括外部传播子。令 $`t=k^2`$、$`u=x(1-x)`$，定义

```math
D_x(t)=\omega^2+ut,\qquad F(t)=\int_0^1dx\,D_x(t)\ln\frac{D_x(t)}{M^2}.
```

$`M`$ 只是使对数无量纲的参考质量。减除前一圈结构为

```math
\Sigma_\mu(t)=\frac\alpha2F(t)+c_m+c_Zt+O(\alpha^2).
```

$`c_m`$ 量纲为 2，$`c_Z`$ 无量纲，可包含正则化发散与有限部分。由两个减除条件，

```math
c_Z=-\frac\alpha2F'(\mu^2),\qquad c_m=\frac\alpha2[\mu^2F'(\mu^2)-F(\mu^2)].
```

所以

```math
\Sigma_\mu(t)=\frac\alpha2[F(t)-F(\mu^2)-(t-\mu^2)F'(\mu^2)]+O(\alpha^2).
```

因为

```math
F'(t)=\int_0^1dx\,u\left[\ln\frac{D_x(t)}{M^2}+1\right],\qquad \int_0^1u\,dx=\frac16,
```

整理为原稿的形式：

```math
\boxed{\Sigma_\mu(t)=\frac\alpha2\left[ -\frac{t-\mu^2}{6}+\int_0^1dx\,D_x(t) \ln\frac{D_x(t)}{D_x(\mu^2)}\right]+O(\alpha^2).}
```

$`t=\mu^2`$ 时两项均为零；再求一次导数，括号给出 $`-1/6+\int_0^1u\,dx=0`$，验证第二个条件。参考尺度 $`M`$ 已消失。上述对数先在 Euclidean 区域定义，延拓物理动量时保留相应 $`i\epsilon`$ 处方。

## 5. 物理质量、极点留数与场归一化

减除条件在 $`t=\mu^2`$ 处施加，通常不再有 $`\Sigma_\mu(-m^2)=0`$。因此不能同时把 Lagrangian 中的参数直接称为物理质量。真正的极点由

```math
-m^2+\omega(\mu)^2-\Sigma_\mu(-m^2)=0
```

决定，即 $`m^2=\omega(\mu)^2-\Sigma_\mu(-m^2)`$。同一个物理理论换 $`\mu`$ 时，参数会跑动，但物理极点 $`m`$ 保持不变。这解决原稿提到的“极点不在原先质量参数处”的疑问，并无物理矛盾。

极点附近展开分母：

```math
\widehat\Delta_\mu(k)=\frac{\zeta_\mu}{k^2+m^2-i\epsilon}+O(1),\qquad \zeta_\mu=\frac1{1-\Sigma_\mu'(-m^2)}.
```

一般 $`\zeta_\mu\ne1`$。与单位留数的在壳场相比，可取

```math
\phi_\mu=C_\phi(\mu)\phi_{\mathrm{OS}},\qquad\zeta_\mu=C_\phi(\mu)^2.
```

场的任意整体归一化本身不是可观测量；LSZ 中的留数与截肢顶角组合后，物理散射因子不依赖这种选择。

## 6. 三点顶角的动量减除

三点顶角由树级三叉点加一圈三角形组成：

```math
V_{3,\mu}=g\left[1-\frac\alpha2 \left(\int dF_3\ln\frac{D_3}{M^2}+c_g\right)+O(\alpha^2)\right],
```

其中

```math
\int dF_3=2\int_0^1dx_1dx_2dx_3\, \delta(x_1+x_2+x_3-1),\qquad\int dF_3\,1=1,
```

```math
D_3=\omega^2+x_1x_2k_3^2+x_2x_3k_1^2+x_3x_1k_2^2.
```

定义 $`Q=x_1x_2+x_2x_3+x_3x_1`$。对称点的分母为 $`D_{3,\mu}=\omega^2+\mu^2Q`$，减除条件确定 $`c_g`$，最终

```math
\boxed{V_{3,\mu}=g\left[1-\frac\alpha2\int dF_3 \ln\frac{D_3}{\omega^2+\mu^2Q}+O(\alpha^2)\right].}
```

$`gO(\alpha^2)`$ 是 $`O(g^5)`$；$`V_3`$ 的一圈修正本身是 $`O(g^3)`$。

连通三点函数在动量空间等于三个精确外传播子与精确截肢三点顶角的乘积，附整体动量守恒 δ 函数及约定的 $`i`$ 因子。因此场重标度 $`\phi\to C\phi`$ 时，

```math
\Delta\to C^2\Delta,\qquad V_3\to C^{-3}V_3,\qquad V_n\to C^{-n}V_n.
```

这里采用零单点函数的真空／蝌蚪减除约定；否则完整三点函数还需区分非连通部分。

## 7. 无穷小改变能标与 Callan–Symanzik 方程

为避免与 Feynman 处方的 $`\epsilon`$ 混淆，用 $`\delta\ell`$ 表示对数能标的无穷小变化：$`\mu\to\mu e^{\delta\ell}`$。定义

```math
\phi_{\mu e^{\delta\ell}}=(1-\gamma_\phi\delta\ell)\phi_\mu+O(\delta\ell^2).
```

负号是 $`\gamma_\phi`$ 的定义，不必预先假定所有理论中的场振幅都随能标减小。由场重标度规律，

```math
\begin{aligned} \widehat\Delta^{-1}_{\mu e^{\delta\ell}}&=(1+2\gamma_\phi\delta\ell)\widehat\Delta^{-1}_\mu,\\ V_{n,\mu e^{\delta\ell}}&=(1+n\gamma_\phi\delta\ell)V_{n,\mu}. \end{aligned}
```

对 $`\delta\ell`$ 取极限，得到

```math
\left(\frac d{d\ln\mu}-2\gamma_\phi\right)\widehat\Delta^{-1}=0,\qquad \left(\frac d{d\ln\mu}-n\gamma_\phi\right)V_n=0.
```

这是在保持同一个物理理论、固定外部动量时沿参数轨道取的全导数。定义

```math
\beta_\alpha=\frac{d\alpha}{d\ln\mu},\qquad \beta_\omega=\frac{d\omega}{d\ln\mu},
```

则

```math
\mathscr D_\mu=\mu\frac\partial{\partial\mu} +\beta_\alpha\frac\partial{\partial\alpha} +\beta_\omega\frac\partial{\partial\omega},
```

```math
\boxed{(\mathscr D_\mu-2\gamma_\phi)\widehat\Delta^{-1}=0,\qquad (\mathscr D_\mu-n\gamma_\phi)V_n=0.}
```

对于传播子本身，相应式子是 $`(\mathscr D_\mu+2\gamma_\phi)\widehat\Delta=0`$。这些式子须对任意外部动量同时成立，体现同一套跑动参数的一致性；原稿所说“无限多方程”不意味着原则上不存在解，而是完整非微扰解通常难以求得。

## 8. 一圈质量依赖的跑动函数

令 $`r=\omega/\mu`$，定义

```math
f(r)=\int_0^1dx\,\frac{2[x(1-x)]^2}{r^2+x(1-x)},\qquad h(r)=\int dF_3\,\frac{Q}{Q+r^2}.
```

原稿的 $`f`$ 还写成

```math
f(r)=\frac13-2r^2+ \frac{8r^4}{\sqrt{1+4r^2}} \operatorname{arsinh}\frac1{2r}.
```

积分式也可由 $`2u^2/(u+r^2)=2u-2r^2+2r^4/(u+r^2)`$ 推出。由自能减除式，在固定参数的一圈显式求导中有

```math
\mu\partial_\mu\Sigma_\mu(t) =-\frac\alpha2\mu^2(t-\mu^2) \int_0^1dx\,\frac{2u^2}{\omega^2+\mu^2u}.
```

代入逆传播子的 Callan–Symanzik 方程，比较 $`t`$ 项与常数项，得到

```math
\gamma_\phi=\frac\alpha4f(r)+O(\alpha^2),
```

```math
\beta_\omega=\frac\alpha4\left(\omega+\frac{\mu^2}{\omega}\right)f(r)+O(\alpha^2).
```

等价地，$`d\omega^2/d\ln\mu=\alpha(\omega^2+\mu^2)f(r)/2+O(\alpha^2)`$；这个形式在 $`\omega\to0`$ 时更适合使用。

对三点顶角求导并用 $`d\ln g/d\ln\mu=\beta_\alpha/(2\alpha)`$：

```math
\frac{\beta_\alpha}{2\alpha}+\alpha h(r)=3\gamma_\phi,
```

故

```math
\boxed{\beta_\alpha=\left[\frac32f(r)-2h(r)\right]\alpha^2+O(\alpha^3).}
```

这里 $`\gamma_\phi,\beta_\omega`$ 是一圈 $`O(\alpha)`$，而 $`\beta_\alpha`$ 从 $`O(\alpha^2)`$ 开始。质量依赖的动量减除方案使这些系数依赖 $`r`$。

## 9. 高能极限与渐近自由

当 $`\mu\gg\omega`$、$`r\to0`$ 时，

```math
f(r)=\frac13-2r^2+O(r^4\ln(1/r)),\qquad h(r)\to1.
```

于是

```math
\gamma_\phi=\frac\alpha{12}+O(\alpha r^2,\alpha^2),\qquad \beta_\alpha=-\frac32\alpha^2+O(\alpha^2r^2,\alpha^3).
```

质量参数仍保留方案依赖的 $`\mu^2/\omega`$ 跑动项，不能只因 $`r`$ 小就把整个 $`\beta_\omega`$ 当成小量。原稿第 8 页相应展开中的质量比应为 $`\omega^2/\mu^2`$，不是倒数。

在一圈高能近似下，取 $`\alpha(\mu_0)=\alpha_0`$，积分

```math
\frac{d\alpha}{d\ln\mu}=-\frac32\alpha^2
```

得到

```math
\boxed{\alpha(\mu)=\frac{\alpha_0} {1+\frac32\alpha_0\ln(\mu/\mu_0)}.}
```

能标增大时正耦合 $`\alpha`$ 减小，这称为微扰意义的渐近自由。原稿第 9 页“at large $`\alpha`$”应理解为高能、且耦合足够小的适用区域，不能把一圈近似外推到强耦合。并非所有理论均渐近自由，例如 QED 的微扰耦合随高能增加。六维实 $`\phi^3`$ 势能的全局稳定性是另一个问题，以上结论针对其微扰跑动。

## 10. 传播子的高能标度

在 $`k^2\gg\omega^2`$ 的 Euclidean 大动量区域，减除自能的领先对数为

```math
\Sigma_\mu(k^2)\simeq\frac\alpha{12}k^2\ln\frac{k^2}{\mu^2}.
```

因此一圈传播子为

```math
\widehat\Delta_\mu(k)\simeq\frac1{k^2} \left[1+\frac\alpha{12}\ln\frac{k^2}{\mu^2}+\cdots\right].
```

如果暂时忽略耦合跑动，把 $`\gamma_\phi\simeq\alpha/12`$ 当常数，可把领先对数写为

```math
\widehat\Delta_\mu(k)\sim\frac1{k^2} \left(\frac{k^2}{\mu^2}\right)^{\gamma_\phi} \propto |k|^{-2+2\gamma_\phi}.
```

这里 $`|k|`$ 是 Euclidean 动量大小，不要把 $`k^2`$ 的幂与 $`|k|`$ 的幂混写。原稿底部的 $`-2+2\gamma_\phi`$ 应理解为后者。

保留一圈跑动时，更合适的领先对数形式为

```math
\widehat\Delta_\mu(k)\sim\frac1{k^2} \exp\left[2\int_\mu^{|k|}\frac{d\kappa}{\kappa} \gamma_\phi(\alpha(\kappa))\right] \sim\frac1{k^2}\left[1+\frac32\alpha(\mu) \ln\frac{|k|}{\mu}\right]^{1/9}.
```

将最后一式按 $`\alpha`$ 展开，恰好恢复 $`\alpha\ln(k^2/\mu^2)/12`$。固定异常维数的幂律是局部近似；跑动理论一般表现为对数修正。

## 11. 原稿对应与整理说明

第 1 页为 Ward–Takahashi 推导；第 2 页为动量减除的动机和对称点；第 3—4 页为自能、质量与留数；第 5 页为三点顶角及场重标度；第 6—7 页为无穷小能标变化与 Callan–Symanzik 方程；第 8 页为质量依赖跑动函数；第 9 页为渐近自由与标度。

本稿把原来的 # 分别拆成局域减除系数、极点留数与场重标度系数，统一了自能符号，并补出两次减除、跑动函数及高能对数的计算。这里没有拓扑计数计算；若出现图论数量，仍沿用 $`N_0,N_1,N_2,N_3`$ 分别表示顶点、边、独立圈、连通块数的约定。
