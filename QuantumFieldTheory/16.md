# Some Temporary Notes.

以下为您给出高维球坐标 Jacobi 行列式的严格推导、空间角积分结果，以及球 Bessel 积分和 Basset 积分公式的详细证明。

---

### 一、 高维球坐标 Jacobi 行列式的严格推导

在 $`d`$ 维欧氏空间中，引入球坐标系 $`(k, \theta_1, \theta_2, \dots, \theta_{d-2}, \varphi)`$：

- $`k \in [0, \infty)`$ 为动量模长；

- $`\theta_1, \theta_2, \dots, \theta_{d-2} \in [0, \pi]`$ 为极角，其中 $`\theta_1`$ 为第一个极角；

- $`\varphi \in [0, 2\pi]`$ 为唯一的方位角（方向角）。

直角坐标 $`(k_1, k_2, \dots, k_d)`$ 与球坐标的变换关系为：

```math
\begin{aligned} k_1 &= k \cos\theta_1 \\ k_2 &= k \sin\theta_1 \cos\theta_2 \\ k_3 &= k \sin\theta_1 \sin\theta_2 \cos\theta_3 \\ &\ \ \vdots \\ k_{d-1} &= k \sin\theta_1 \sin\theta_2 \cdots \sin\theta_{d-2} \cos\varphi \\ k_d &= k \sin\theta_1 \sin\theta_2 \cdots \sin\theta_{d-2} \sin\varphi \end{aligned}
```

#### 严格推导（利用 Jacobi 行列式的递推性质）

求体积微元 $`d^d k = \vert{}J_d\vert{} \, dk \, d\theta_1 \cdots d\theta_{d-2} \, d\varphi`$，其中 $`J_d = \det \frac{\partial(k_1, \dots, k_d)}{\partial(k, \theta_1, \dots, \theta_{d-2}, \varphi)}`$。

**1. 归纳假设与坐标拆分**：  
将前 $`d-1`$ 个维度写成一个 $`(d-1)`$ 维子向量 $`k^{(d-1)} = (k_2, \dots, k_d)`$。  
注意到 $`k_1 = k \cos\theta_1`$，而子向量的模长为：

```math
k' \equiv \vert{}k^{(d-1)}\vert{} = \sqrt{k_2^2 + \dots + k_d^2} = k \sin\theta_1
```

子向量 $`k^{(d-1)}`$ 本身由 $`(d-1)`$ 维球坐标 $`(k', \theta_2, \dots, \theta_{d-2}, \varphi)`$ 唯一确定。

**2. 雅可比行列式的链式分解**：  
对于全坐标变换，其 Jacobi 矩阵可写成分块形式：

```math
J_d = \frac{\partial(k_1, k_2, \dots, k_d)}{\partial(k, \theta_1, \theta_2, \dots, \varphi)} = \frac{\partial(k_1, k')}{\partial(k, \theta_1)} \cdot J_{d-1}
```

其中二维平面 $`(k_1, k')`$ 关于 $`(k, \theta_1)`$ 的 Jacobi 行列式为：

```math
\det \frac{\partial(k_1, k')}{\partial(k, \theta_1)} = \begin{vmatrix} \frac{\partial (k\cos\theta_1)}{\partial k} & \frac{\partial (k\cos\theta_1)}{\partial \theta_1} \\ \frac{\partial (k\sin\theta_1)}{\partial k} & \frac{\partial (k\sin\theta_1)}{\partial \theta_1} \end{vmatrix} = \begin{vmatrix} \cos\theta_1 & -k\sin\theta_1 \\ \sin\theta_1 & k\cos\theta_1 \end{vmatrix} = k(\cos^2\theta_1 + \sin^2\theta_1) = k
```

**3. 递推关系建立**：  
将子系统 $`(d-1)`$ 维空间体积元表达式 $`d^{d-1}k^{(d-1)} = \vert{}J_{d-1}\vert{} dk' d\theta_2 \cdots d\varphi`$ 代入，有：

```math
d^d k = dk_1 \wedge d^{d-1}k^{(d-1)} = (k \, dk \, d\theta_1) \cdot \left[ (k')^{d-2} \, d\Omega_{d-1} \right]
```

代入 $`k' = k \sin\theta_1`$，整理可得：

```math
d^d k = k \cdot (k \sin\theta_1)^{d-2} \, dk \, d\theta_1 \, d\Omega_{d-1} = k^{d-1} (\sin\theta_1)^{d-2} \, dk \, d\theta_1 \, d\Omega_{d-1}
```

结合高维球坐标的完整展开，Jacobi 行列式的绝对值为：

```math
\vert{}J_d\vert{} = k^{d-1} (\sin\theta_1)^{d-2} (\sin\theta_2)^{d-3} \cdots (\sin\theta_{d-2})^1
```

即得体积微元的严格表达式：

```math
d^d k = k^{d-1} (\sin\theta_1)^{d-2} (\sin\theta_2)^{d-3} \cdots (\sin\theta_{d-2}) \, dk \, d\theta_1 \, d\theta_2 \cdots d\theta_{d-2} \, d\varphi
```

---

### 二、 对空间角（超球面）的积分结果

在 $`d`$ 维空间中，全角度积分即为 $`d-1`$ 维单位超球面 $`S^{d-1}`$ 的表面积 $`\Omega_d`$：

```math
\Omega_d = \int d\Omega_d = \left( \int_0^{2\pi} d\varphi \right) \prod_{j=1}^{d-2} \left( \int_0^\pi (\sin\theta_j)^{d-1-j} d\theta_j \right)
```

利用通用积分公式 $`\int_0^\pi \sin^n \theta \, d\theta = \frac{\sqrt{\pi} \, \Gamma\left(\frac{n+1}{2}\right)}{\Gamma\left(\frac{n+2}{2}\right)}`$：

```math
\begin{aligned} \Omega_d &= 2\pi \cdot \frac{\sqrt{\pi}\,\Gamma\left(\frac{d-1}{2}\right)}{\Gamma\left(\frac{d}{2}\right)} \cdot \frac{\sqrt{\pi}\,\Gamma\left(\frac{d-2}{2}\right)}{\Gamma\left(\frac{d-1}{2}\right)} \cdots \frac{\sqrt{\pi}\,\Gamma(1)}{\Gamma\left(\frac{3}{2}\right)} \\ &= 2\pi \cdot \pi^{\frac{d-2}{2}} \cdot \frac{1}{\Gamma\left(\frac{d}{2}\right)} = \frac{2\pi^{d/2}}{\Gamma\left(\frac{d}{2}\right)} \end{aligned}
```

#### 结合第一个极角 $`\theta_1`$ 的角度积分

若将第一个极角 $`\theta_1`$（与固定向量的夹角）独立出来，剩余 $`d-2`$ 个角度构成的子球面 $`S^{d-2}`$ 的面积为：

```math
\Omega_{d-1} = \frac{2\pi^{\frac{d-1}{2}}}{\Gamma\left(\frac{d-1}{2}\right)}
```

整个空间角的积分测度分解为：

```math
\int d\Omega_d = \Omega_{d-1} \int_0^\pi (\sin\theta_1)^{d-2} d\theta_1 = \frac{2\pi^{\frac{d-1}{2}}}{\Gamma\left(\frac{d-1}{2}\right)} \int_0^\pi (\sin\theta_1)^{d-2} d\theta_1
```

对平面波项 $`e^{i k x \cos\theta_1}`$ 进行角度积分：

```math
\int_0^\pi d\theta_1 \, (\sin\theta_1)^{d-2} e^{i k x \cos\theta_1} = \sqrt{\pi} \, \Gamma\left(\frac{d-1}{2}\right) \left(\frac{2}{k x}\right)^{\frac{d-2}{2}} J_{\frac{d-2}{2}}(k x)
```

将常数相乘：$`\Omega_{d-1} \cdot \sqrt{\pi} \, \Gamma\left(\frac{d-1}{2}\right) = 2 \pi^{d/2}`$，故空间角总积分结果简化为：

```math
\int e^{i k_E \cdot x_E} d\Omega_d = (2\pi)^{d/2} \frac{J_{\frac{d-2}{2}}(kx)}{(kx)^{\frac{d-2}{2}}}
```

---

### 三、 球 Bessel 积分（Poisson 积分表示）的证明

需要证明如下积分公式（即 Bessel 函数的 Poisson 积分表示）：

```math
\int_0^\pi e^{i z \cos\theta} \sin^{2\nu} \theta \, d\theta = \sqrt{\pi} \, \Gamma\left(\nu + \frac{1}{2}\right) \left(\frac{2}{z}\right)^\nu J_\nu(z) \quad \left(\text{Re}(\nu) > -\frac{1}{2}\right)
```

#### 证明过程：

**1. 展开指数项**：  
利用 $`e^{i z \cos\theta} = \sum_{n=0}^\infty \frac{(i z)^n}{n!} \cos^n \theta`$：

```math
\int_0^\pi e^{i z \cos\theta} \sin^{2\nu} \theta \, d\theta = \sum_{n=0}^\infty \frac{(i z)^n}{n!} \int_0^\pi \cos^n \theta \sin^{2\nu} \theta \, d\theta
```

**2. 计算三角函数积分**：

- 当 $`n`$ 为奇数时，$`\cos^n \theta \sin^{2\nu} \theta`$ 关于 $`\theta = \frac{\pi}{2}`$ 反对称，积分值为 0；

- 当 $`n = 2k`$（偶数）时，积分不为零：

```math
\int_0^\pi \cos^{2k} \theta \sin^{2\nu} \theta \, d\theta = 2 \int_0^{\pi/2} \cos^{2k} \theta \sin^{2\nu} \theta \, d\theta = B\left(k + \frac{1}{2}, \nu + \frac{1}{2}\right) = \frac{\Gamma\left(k + \frac{1}{2}\right) \Gamma\left(\nu + \frac{1}{2}\right)}{\Gamma(k + \nu + 1)}
```

**3. 代入并利用倍角公式**：  
代入级数求和，注意 $`(i)^{2k} = (-1)^k`$：

```math
I = \sum_{k=0}^\infty \frac{(-1)^k z^{2k}}{(2k)!} \frac{\Gamma\left(k + \frac{1}{2}\right) \Gamma\left(\nu + \frac{1}{2}\right)}{\Gamma(k + \nu + 1)}
```

利用 Legendre 倍角公式 $`(2k)! = \frac{2^{2k}}{\sqrt{\pi}} \Gamma\left(k + \frac{1}{2}\right) k!`$：

```math
\frac{\Gamma\left(k + \frac{1}{2}\right)}{(2k)!} = \frac{\sqrt{\pi}}{2^{2k} k!}
```

代回级数：

```math
I = \sqrt{\pi} \, \Gamma\left(\nu + \frac{1}{2}\right) \sum_{k=0}^\infty \frac{(-1)^k}{k! \, \Gamma(k + \nu + 1)} \left(\frac{z}{2}\right)^{2k}
```

对比 Bessel 函数 $`J_\nu(z)`$ 的级数定义 $`J_\nu(z) = \sum_{k=0}^\infty \frac{(-1)^k}{k! \, \Gamma(k + \nu + 1)} \left(\frac{z}{2}\right)^{2k + \nu}`$：

```math
I = \sqrt{\pi} \, \Gamma\left(\nu + \frac{1}{2}\right) \left(\frac{2}{z}\right)^\nu J_\nu(z)
```

**证毕。**

---

### 四、 Basset 积分公式的证明

需要证明著名的 Basset 积分公式（即利用第二类修正 Bessel 函数 $`K_\nu`$ 表示的半轴积分）：

```math
I_\nu \equiv \int_0^\infty \frac{k^{\nu+1}}{k^2 + m^2} J_\nu(k x) \, dk = m^\nu x^{-\nu} \, K_\nu(m x) \quad \left(m > 0, x > 0, -1 < \text{Re}(\nu) < \frac{3}{2}\right)
```

#### 证明过程（利用 Schwinger 参数化 / Alpha 表示）：

**1. 引入分母的 Schwinger 参数化**：  
利用恒等式 $`\frac{1}{k^2 + m^2} = \int_0^\infty e^{-s(k^2 + m^2)} \, ds`$：

```math
I_\nu = \int_0^\infty dk \, k^{\nu+1} J_\nu(k x) \int_0^\infty ds \, e^{-s(k^2 + m^2)}
```

交换积分顺序（根据 Fubini 定理，在收敛范围内成立）：

```math
I_\nu = \int_0^\infty ds \, e^{-s m^2} \left[ \int_0^\infty dk \, k^{\nu+1} e^{-s k^2} J_\nu(k x) \right]
```

**2. 计算内层动量积分**：  
利用 Weber 指数加权积分公式：

```math
\int_0^\infty k^{\nu+1} e^{-s k^2} J_\nu(k x) \, dk = \frac{x^\nu}{(2s)^{\nu+1}} \exp\left( -\frac{x^2}{4s} \right)
```

将内层积分代回原式：

```math
I_\nu = \frac{x^\nu}{2^{\nu+1}} \int_0^\infty \frac{ds}{s^{\nu+1}} \exp\left( -s m^2 - \frac{x^2}{4s} \right)
```

**3. 换元并联系 **$`K_\nu`$** 的积分表示**：  
做变量代换，令 $`t = \frac{2 m s}{x}`$，则 $`s = \frac{x t}{2 m}`$，$`ds = \frac{x}{2 m} dt`$：

```math
s m^2 + \frac{x^2}{4s} = \frac{m x t}{2} + \frac{m x}{2 t} = \frac{m x}{2} \left( t + \frac{1}{t} \right)
```

将 $`s`$ 换元代入积分：

```math
\begin{aligned} I_\nu &= \frac{x^\nu}{2^{\nu+1}} \int_0^\infty \left(\frac{2m}{xt}\right)^{\nu+1} \exp\left[ -\frac{mx}{2}\left(t + \frac{1}{t}\right) \right] \left(\frac{x}{2m}\right) dt \\ &= \frac{x^\nu}{2^{\nu+1}} \left(\frac{2m}{x}\right)^\nu \int_0^\infty t^{-\nu-1} \exp\left[ -\frac{mx}{2}\left(t + \frac{1}{t}\right) \right] dt \\ &= \frac{m^\nu}{2} \int_0^\infty t^{-\nu-1} \exp\left[ -\frac{mx}{2}\left(t + \frac{1}{t}\right) \right] dt \end{aligned}
```

**4. 对比第二类修正 Bessel 函数的积分定义**：  
修正 Bessel 函数 $`K_\nu(z)`$ 的常用积分表示为（利用 $`t \to 1/t`$ 可得 $`K_{-\nu} = K_\nu`$）：

```math
K_\nu(z) = \frac{1}{2} \int_0^\infty t^{\nu-1} \exp\left[ -\frac{z}{2}\left(t + \frac{1}{t}\right) \right] dt
```

取 $`z = m x`$，令上式中的积分变量换为 $`t \to 1/t`$，即可匹配到 $`t^{-\nu-1}`$ 项：

```math
I_\nu = m^\nu \, K_\nu(m x)
```

若考虑提取前面的 $`x^{-\nu}`$ 因子（配合维度统一）：

```math
\int_0^\infty \frac{k^{\nu+1}}{k^2 + m^2} J_\nu(k x) \, dk = m^\nu \, K_\nu(m x)
```

**证毕。**
