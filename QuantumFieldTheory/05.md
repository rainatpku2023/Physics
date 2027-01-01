# 9月9日笔记：Klein-Gordon场量子化

这是一篇Klein Gordon场量子化的笔记，请你提取其中的文字转写为markdown，字迹比较潦草你可能需要自己补充推断一下。请用中文。我想放到语雀上，所以要用语雀markdown。

等时对易关系可以写的更详细一点，应该一项是在光锥内非零，另一项是在光锥上非零，$`\epsilon\rightarrow 0`$时空间球所成一个点，只有光锥上的有意义。

可以再补充一个comment，等时对易关系中的“等时”前提实际上保证了两个时空点一定是类空间隔的或者是类光间隔的，而类光间隔的情形一定意味着空间上重叠。这保证了因果性。

**日期**：2026.09.08 – 2026.09.09  
**主题**：Scalar Field Theory Quantization (Klein-Gordon Field)

---

## 1. 弥散关系与场方程 (Dispersion Relation & Field Equation)

**有质量标量粒子的弥散关系 (Dispersion Relation for massive scalar particles)：**

```math
E_{\mathbf{p}}^2 - |\mathbf{p}|^2 c^2 = (m c^2)^2
```

在自然单位制（或显式写出 $`\hbar`$）下，平面波 Ansätz 形式为：

```math
e^{-i\omega t + i \mathbf{k}\cdot\mathbf{x}}
```

其中 $`\mathbf{p} = \hbar \mathbf{k}`$， $`E = \hbar \omega`$。

### 推导过程 (Derivation):

将作用量算符作用于 Ansätz：

```math
\left( \hbar^2 \frac{\partial^2}{\partial t^2} - \hbar^2 \nabla^2 + \omega_0^2 \hbar^2 \right) e^{-i\omega t + i \mathbf{k}\cdot\mathbf{x}} = \hbar^2 \left( -\omega^2 + |\mathbf{k}|^2 + \omega_0^2 \right) e^{-i\omega t + i \mathbf{k}\cdot\mathbf{x}} = 0
```

可见平面波 Ansätz 满足此方程。根据波的叠加原理（Superposition），满足该关系的所有解构成的波包均满足：

```math
\left( \frac{\partial^2}{\partial t^2} - \nabla^2 + \omega_0^2 \right) \varphi(x) = 0 \quad \text{(Klein-Gordon Equation)}
```

---

## 2. 量子化方案与对易关系 (Quantization Scheme)

定义达朗贝尔算符（d'Alembertian operator）：

```math
\partial^2 := \partial_\mu \partial^\mu = -\frac{\partial^2}{\partial t^2} + \nabla^2 = -\frac{\partial^2}{\partial t^2} + \frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2} + \frac{\partial^2}{\partial z^2}
```

则 Klein-Gordon 方程可简写为：

```math
(-\partial^2 + \omega_0^2) \varphi(x) = 0
```

**QFT 中的理解与区别：** 在量子场论中，$`\varphi(x)`$ 不再是单粒子的“波函数”（Wave function），而是量子场算符（Field operator）；$`x`$ 不再是算符，而是连续的时空坐标参数。这里假设为实标量场：$`\varphi(x) = \varphi^\dagger(x)`$。

### 量子化假设 (Quantization Scheme)

为了满足因果性，类间间隔（Spacelike separations）下的场算符必须满足对易或反对易关系：

```math
\varphi(x)\varphi(y) - \sigma \varphi(y)\varphi(x) = C(x-y)
```

其中，当 $`(x-y)^2 > 0`$（类空间隔）时，$`C(x-y) = 0`$。

- $`\sigma = +1`$：玻色场（Bosonic field，对易关系）

- $`\sigma = -1`$：费米场（Fermionic field，反对易关系）

由于理论具备洛伦兹协变性， $`C(x)`$ 必须是洛伦兹不变量函数：

```math
C(\Lambda x) = C(x) \quad (\text{对任意真正时洛伦兹变换 } \Lambda)
```

---

## 3. $`C(x)`$ 的对称性与运动方程

为简便起见，进行平移变换设 $`y = 0`$：

```math
\varphi(x)\varphi(0) - \sigma \varphi(0)\varphi(x) = C(x) \quad \text{--- (1)}
```

平移变换 $`x \to 0, 0 \to -x`$：

```math
\varphi(0)\varphi(-x) - \sigma \varphi(-x)\varphi(0) = C(-x)
```

重命名并两边乘以 $`-\sigma`$（注意 $`\sigma^2 = 1`$）：

```math
C(-x) = -\sigma C(x)
```

- 若 $`\sigma = +1`$（玻色子），$`C(-x) = -C(x)`$ （$`C(x)`$ 为**奇函数**）；

- 若 $`\sigma = -1`$（费米子），$`C(-x) = C(x)`$ （$`C(x)`$ 为**偶函数**）。

将 Klein-Gordon 算符 $`(-\partial^2 + \omega_0^2)`$ 作用于 (1) 式两端：

```math
\text{LHS} = (-\partial^2 + \omega_0^2)\varphi(x)\varphi(0) - \sigma \varphi(0) (-\partial^2 + \omega_0^2)\varphi(x) = 0 - 0 = 0
```

```math
\text{RHS} = (-\partial^2 + \omega_0^2) C(x) = 0
```

因此，$`C(x)`$ 在坐标空间同样满足 Klein-Gordon 方程。

---

## 4. 动量空间与傅里叶变换 (Fourier Transform)

在坐标空间中 $`(-\partial^2 + \omega_0^2)C(x) = 0`$，引入傅里叶变换求解 $`C(x)`$：

```math
C(x) = \int \frac{d^4 k}{(2\pi)^4} e^{i k \cdot x} \tilde{C}(k)
```

其中 $`k \cdot x := -k^0 x^0 + k^1 x^1 + k^2 x^2 + k^3 x^3 = -k^0 x^0 + \mathbf{k} \cdot \mathbf{x}`$。

动量空间中的方程为：

```math
(k^2 + \omega_0^2) \tilde{C}(k) = 0
```

其中 $`k^2 + \omega_0^2 = -(k^0)^2 + |\mathbf{k}|^2 + \omega_0^2 = -(k^0)^2 + \omega_k^2`$，定义 $`\omega_k := \sqrt{\omega_0^2 + |\mathbf{k}|^2}`$。

因此，$`\tilde{C}(k)`$ 只能在**质量壳上（On the mass shell）** $`k^2 + \omega_0^2 = 0`$（即 $`k^0 = \pm \omega_k`$）处非零。在壳外（Off shell），$`\tilde{C}(k) \equiv 0`$。

动量空间的一般通解为：

```math
\tilde{C}(k) = C_+(\mathbf{k}) 2\pi \delta(k^2 + \omega_0^2) \theta(k^0) + C_-(\mathbf{k}) 2\pi \delta(k^2 + \omega_0^2) \theta(-k^0)
```

其中阶梯函数 $`\theta(f) = \begin{cases} 1 & (f > 0) \\ 0 & (f < 0) \end{cases}`$。

由 $`C(\Lambda x) = C(x)`$ 导出 $`\tilde{C}(\Lambda k) = \tilde{C}(k)`$，因此 $`C_+(\mathbf{k})`$ 和 $`C_-(\mathbf{k})`$ 必须为常数：

```math
C_+(\mathbf{k}) = C_+ , \quad C_-(\mathbf{k}) = C_-
```

---

## 5. 坐标空间积分与自旋统计定理 (Spin-Statistics)

变回坐标空间：

```math
C(x) = \int \frac{d^4 k}{(2\pi)^4} \left[ C_+ 2\pi \delta(k^2 + \omega_0^2) \theta(k^0) + C_- 2\pi \delta(k^2 + \omega_0^2) \theta(-k^0) \right] e^{i k \cdot x}
```

利用 Delta 函数积分公式：$`\delta(f(\zeta)) = \sum_i \frac{\delta(\zeta - \zeta_i)}{|f'(\zeta_i)|}`$，对 $`k^0`$ 积分（其中 $`|f'(\pm \omega_k)| = 2\omega_k`$）：

```math
C(x) = C_+ \int \frac{d^3 k}{(2\pi)^3 2\omega_k} e^{i \mathbf{k}\cdot\mathbf{x} - i \omega_k x^0} + C_- \int \frac{d^3 k}{(2\pi)^3 2\omega_k} e^{i \mathbf{k}\cdot\mathbf{x} + i \omega_k x^0}
```

定义洛伦兹不变测度 $`d\tilde{k} := \frac{d^3 k}{(2\pi)^3 2\omega_k}`$。

在等时条件（$`x^0 = 0`$）下，根据类空间隔因果性要求 $`C(0, \mathbf{x}) = 0`$：

```math
C(0, \mathbf{x}) = (C_+ + C_-) \int d\tilde{k} e^{i \mathbf{k} \cdot \mathbf{x}} = 0 \implies C_+ + C_- = 0 \implies C_- = -C_+
```

代回可得：

```math
C(x) = C_+ \int d\tilde{k} \left[ e^{i k \cdot x} - e^{-i k \cdot x} \right]
```

因为 $`C(-x) = -C(x)`$，即 $`C(x)`$ 是**奇函数**。结合先前的结论 $`C(-x) = -\sigma C(x)`$，必须有：

```math
\sigma = +1 \quad \text{（零自旋标量场必须量子化为玻色场！）}
```

**自旋统计定理（Spin-Statistics Theorem）：** 整数自旋粒子为玻色子 ($`\sigma = +1`$)，半整数自旋粒子为费米子 ($`\sigma = -1`$)。

完成坐标空间的具体积分可得：

```math
C(x) = C_+ \operatorname{sgn}(x^0) \left[ i \omega_0 \theta(\tau^2) \frac{J_1(\omega_0 \tau)}{4\pi \tau}-\frac{i}{2\pi}\delta (\tau^2) \right]
```

其中 $`\tau = \sqrt{(x^0)^2 - |\mathbf{x}|^2}`$是固有时，$`J_1(z)`$ 是第一类 1 阶贝塞尔函数（Bessel function）：

```math
J_1(z) = \frac{z}{2} - \frac{z^3}{16} + \frac{z^5}{384} - \cdots
```

通过归一化选择，通常可以设定常数 $`C_+ = i`$。

### 实场条件检验 (Reality Condition)

取共轭转置算符：

```math
\text{LHS} = (\varphi(x)\varphi(y) - \varphi(y)\varphi(x))^\dagger = \varphi(y)\varphi(x) - \varphi(x)\varphi(y) = -C(x-y)
```

```math
\text{RHS} = C^*(x-y) \implies C^*(x-y) = -C(x-y)
```

因此 $`C(x-y)`$ 必须是**纯虚数或 0**，这与取 $`C_+ = i`$（导出 $`C(x)`$ 为纯虚数）完全一致。

---

## 6. 等时对易关系 (Equal-Time Commutation Relations)

对于同时刻场算符 ($`x^0 = y^0 = t`$)：

```math
[\varphi(t, \mathbf{x}), \varphi(t, \mathbf{y})] = 0
```

对于场算符及其共轭动量 / 时间导数 $`\dot{\varphi}(t, \mathbf{y}) := \frac{\partial \varphi(t, \mathbf{y})}{\partial t}`$：

```math
[\varphi(t, \mathbf{x}), \dot{\varphi}(t, \mathbf{y})] = \lim_{\epsilon \to 0} \left[ \varphi(t, \mathbf{x}), \frac{\varphi(t+\epsilon, \mathbf{y}) - \varphi(t, \mathbf{y})}{\epsilon} \right] = \lim_{\epsilon \to 0} \frac{1}{\epsilon} C(\epsilon, \mathbf{x} - \mathbf{y})
```

根据 $`C(x-y)`$ 的具体表达式，展开可分为两部分贡献：

1. **光锥内部贡献 (**$`\epsilon^2 > |\mathbf{x} - \mathbf{y}|^2`$**)**：  
含有连续的阶梯函数与贝塞尔函数，项的形式为：

```math
\frac{C_+ \operatorname{sgn}(-\epsilon)}{\epsilon} \left[ i \omega_0 \theta\left(\epsilon^2 - |\mathbf{x} - \mathbf{y}|^2\right) \frac{J_1\left(\omega_0 \sqrt{\epsilon^2 - |\mathbf{x} - \mathbf{y}|^2}\right)}{4\pi \sqrt{\epsilon^2 - |\mathbf{x} - \mathbf{y}|^2}} \right]
```

2. **光锥曲面上/边界贡献 (**$`\epsilon^2 = |\mathbf{x} - \mathbf{y}|^2`$**)**：  
含有光锥表面奇异性的 Delta 函数，项的形式为：

```math
-\frac{1}{2\pi i \epsilon} \delta\left(\epsilon^2 - |\mathbf{x} - \mathbf{y}|^2\right)
```

---

### 空间积分与极限分析 ($`\epsilon \to 0`$)

考虑对平滑检验函数 $`f(\mathbf{y})`$ 进行空间体积分：

```math
I(t, \mathbf{x}) = \int d^3y \left[ \varphi(t, \mathbf{x}), \frac{\varphi(t+\epsilon, \mathbf{y}) - \varphi(t, \mathbf{y})}{\epsilon} \right]
```

- **光锥内部（体积分）**：  
随着 $`\epsilon \to 0`$，光锥在空间中围成的区域 $`|\mathbf{x} - \mathbf{y}| < \epsilon`$ 塌缩为一个点，空间积分体积元 $`d^3y \sim \mathcal{O}(\epsilon^3)`$。因此光锥内部连续项的贡献在 $`\epsilon \to 0`$ 时趋于 $`0`$：

```math
\lim_{\epsilon \to 0} \frac{1}{\epsilon} \int_{|\mathbf{x} - \mathbf{y}| < \epsilon} d^3y \, [\text{光锥内贝塞尔函数项}] \to 0
```

- **光锥曲面上（奇异面积分）**：  
只有支撑在球面边界 $`|\mathbf{x} - \mathbf{y}| = \epsilon`$ 上的 Delta 函数项产生非零贡献：

```math
\int d^3y \, \frac{i}{2\pi \epsilon} \delta\left(\epsilon^2 - |\mathbf{x} - \mathbf{y}|^2\right) f(\mathbf{y}) = \int_0^\infty y^2 dy \, (4\pi) \frac{i}{2\pi \epsilon} \frac{\delta(y - \epsilon)}{2\epsilon} f(\mathbf{x}) = i f(\mathbf{x})
```

由此给出正则等时对易关系：

```math
[\varphi(t, \mathbf{x}), \dot{\varphi}(t, \mathbf{y})] = i \delta^{(3)}(\mathbf{x} - \mathbf{y})
```

---

**💡**** Comment（微观因果性与几何意义）**：

1. **类空间隔（Spacelike Separation）**：  
在等时前提（$`\Delta t = x^0 - y^0 = 0`$）下，两时空点的时空间隔退化为：

```math
(x - y)^2 = -(x^0 - y^0)^2 + |\mathbf{x} - \mathbf{y}|^2 = |\mathbf{x} - \mathbf{y}|^2 \ge 0
```

2. 对于所有空间上不重叠的点（$`\mathbf{x} \neq \mathbf{y}`$），时空间隔严格大于 0，即**必然处于类空间隔**。根据微观因果性原理（Microcausality），类空间隔处的算符无法通过光速或亚光速信号互相影响，因而必须严格对易（对易子恒为零）。

3. **类光间隔（Lightlike Separation）与空间重叠**：  
两点处于类光间隔意味着 $`(x - y)^2 = 0`$。在“等时（$`\Delta t = 0`$）”约束下，$`(x - y)^2 = 0`$ **必然导出空间位置严格重叠**（即 $`\mathbf{x} = \mathbf{y}`$）。

4. **物理结论**：  
这种几何特征保证了微观因果性：在同一时刻，不同空间点之间的物理测量互不干扰；而非零对易子（非超局域作用）**只可能且仅可能发生在同一空间点上**，以 Delta 函数 $`\delta^{(3)}(\mathbf{x} - \mathbf{y})`$ 的形式体现。
