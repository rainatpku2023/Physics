# Klein-Gordon 标量场模式展开 2026.09.21（Deepseek）

本文采用 Mark Srednicki 的符号约定。

## 1. 符号约定

度规取

```math
\eta_{\mu\nu}=(-,+,+,+).
```

四维坐标与动量为

```math
x=(x^0,\mathbf x),\qquad p=(p^0,\mathbf p),
```

内积为

```math
p\cdot x=\eta_{\mu\nu}p^\mu x^\nu=-p^0x^0+\mathbf p\cdot\mathbf x.
```

频率定义为

```math
\omega_{\mathbf p}=E_{\mathbf p}=\sqrt{\mathbf p^2+m^2}.
```

Klein–Gordon 方程为

```math
(\Box-m^2)\phi=0,\qquad \Box=\partial_\mu\partial^\mu.
```

质量壳条件为

```math
p^2=p_\mu p^\mu=-m^2.
```

傅里叶变换采用 Srednicki 约定：

```math
\tilde\phi(p)=\int d^4x\,e^{-ip\cdot x}\phi(x),
```

逆变换为

```math
\phi(x)=\int \frac{d^4p}{(2\pi)^4}\,e^{+ip\cdot x}\tilde\phi(p).
```

注意：正变换指数为 $`-ip\cdot x`$，逆变换指数为 $`+ip\cdot x`$。

---

## 2. 场算符的模式展开

实 Klein–Gordon 场的 Srednicki 模式展开为

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x} \right], \qquad p^0=\omega_{\mathbf p}.
```

其中

```math
e^{+ip\cdot x}=e^{-i\omega_{\mathbf p}x^0+i\mathbf p\cdot\mathbf x}, \qquad e^{-ip\cdot x}=e^{+i\omega_{\mathbf p}x^0-i\mathbf p\cdot\mathbf x}.
```

产生湮灭算符对易关系为

```math
[a(\mathbf p),a^\dagger(\mathbf q)] =(2\pi)^3\,2\omega_{\mathbf p}\,\delta^3(\mathbf p-\mathbf q),
```

其余对易子为零。

若采用另一种常见归一化：

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3}\frac{1}{\sqrt{2\omega_{\mathbf p}}} \left[ a_{\mathbf p}e^{+ip\cdot x} +a_{\mathbf p}^\dagger e^{-ip\cdot x} \right],
```

则

```math
[a_{\mathbf p},a_{\mathbf q}^\dagger] =(2\pi)^3\delta^3(\mathbf p-\mathbf q).
```

两种归一化的关系为

```math
a(\mathbf p)=\sqrt{2\omega_{\mathbf p}}\,a_{\mathbf p}.
```

场可分为正频和负频部分：

```math
\phi(x)=\phi^{(+)}(x)+\phi^{(-)}(x),
```

其中

```math
\phi^{(+)}(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} a(\mathbf p)e^{+ip\cdot x},
```

```math
\phi^{(-)}(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} a^\dagger(\mathbf p)e^{-ip\cdot x}.
```

正频部分含湮灭算符，负频部分含产生算符。

### 2.1 从 Klein–Gordon 方程到算符：系数的提升

在量子化之前，先把 $`\phi(x)`$ 看成经典实标量场。它满足 Klein–Gordon 方程

```math
(\Box-m^2)\phi=0.
```

这是一个线性偏微分方程，可以用平面波解叠加：

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +a^*(\mathbf p)e^{-ip\cdot x} \right], \qquad p^0=\omega_{\mathbf p}.
```

因为经典场是实场，所以正频项与负频项的系数互为复共轭。此时 $`a(\mathbf p)`$ 只是一个普通复数，代表该平面波模式的振幅。

正则量子化的做法是：把这个经典解中的模式系数提升为算符。也就是说，把

```math
a(\mathbf p)\longrightarrow \hat a(\mathbf p), \qquad a^*(\mathbf p)\longrightarrow \hat a^\dagger(\mathbf p).
```

于是经典场变成场算符：

```math
\hat\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ \hat a(\mathbf p)e^{+ip\cdot x} +\hat a^\dagger(\mathbf p)e^{-ip\cdot x} \right].
```

其中 $`\hat a^\dagger(\mathbf p)`$ 不再是复共轭振幅，而是产生算符；$`\hat a(\mathbf p)`$ 是湮灭算符。为了让量子理论具有正确的粒子解释，要求它们满足对易关系

```math
[\hat a(\mathbf p),\hat a^\dagger(\mathbf q)] =(2\pi)^3\,2\omega_{\mathbf p}\,\delta^3(\mathbf p-\mathbf q).
```

这就是“先解经典方程得到模式展开，再把系数 promote 成算符”的正则量子化思路。之后为简洁，通常省略算符上的“帽子”，直接写 $`a(\mathbf p)`$、$`a^\dagger(\mathbf p)`$。

### 2.2 模式展开与 on-shell 条件：只在质量壳超双曲面上遍历

更一般地，如果不预先使用 Klein–Gordon 方程，可以把场算符写成四维动量空间的傅里叶叠加：

```math
\phi(x)=\int \frac{d^4p}{(2\pi)^4}\,e^{+ip\cdot x}\,\tilde\phi(p).
```

这里的积分本来应该遍历整个四维动量空间。但 Klein–Gordon 方程对 $`\tilde\phi(p)`$ 施加了约束。把上式代入

```math
(\Box-m^2)\phi(x)=0,
```

利用

```math
\Box e^{+ip\cdot x}=-p^2 e^{+ip\cdot x},
```

得到

```math
\int \frac{d^4p}{(2\pi)^4}\,e^{+ip\cdot x}\,(-p^2-m^2)\tilde\phi(p)=0.
```

因此必须有

```math
(p^2+m^2)\tilde\phi(p)=0.
```

也就是说，$`\tilde\phi(p)`$ 只支在质量壳上：

```math
p^2=-m^2.
```

在 $`(-,+,+,+)`$ 度规下，

```math
p^2=-(p^0)^2+\mathbf p^2,
```

所以质量壳条件给出

```math
(p^0)^2=\mathbf p^2+m^2=\omega_{\mathbf p}^2,
```

即

```math
p^0=\pm\omega_{\mathbf p}.
```

因此四维动量空间中的积分并不是在整个 $`\mathbb R^4`$ 上任意取值，而是只集中在两个超双曲面叶上：

```math
p^0=+\omega_{\mathbf p} \quad\text{和}\quad p^0=-\omega_{\mathbf p}.
```

利用

```math
\delta(p^2+m^2) = \frac{1}{2\omega_{\mathbf p}} \left[ \delta(p^0-\omega_{\mathbf p}) + \delta(p^0+\omega_{\mathbf p}) \right],
```

四维积分可以约化为对三维动量 $`\mathbf p`$ 的积分。正能壳 $`p^0=+\omega_{\mathbf p}`$ 给出正频模式 $`e^{+ip\cdot x}`$，负能壳 $`p^0=-\omega_{\mathbf p}`$ 给出负频模式 $`e^{-ip\cdot x}`$。于是我们就得到了前面写出的模式展开：

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x} \right], \qquad p^0=\omega_{\mathbf p}.
```

其中测度

```math
\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}}
```

正是质量壳超双曲面上的洛伦兹不变测度。因此可以这样理解模式展开：

- 本来应该在四维动量空间 $`\mathbb R^4`$ 中遍历；

- 但 Klein–Gordon 方程（on-shell 条件）把支持限制在质量壳 $`p^2=-m^2`$ 上；

- 质量壳由两个叶组成 $`p^0=\pm\omega_{\mathbf p}`$，所以只需对三维动量 $`\mathbf p`$ 积分；

- 在每个模式上再施加 on-shell 条件 $`p^0=\omega_{\mathbf p}`$，就得到正频项 $`e^{+ip\cdot x}`$ 和负频项 $`e^{-ip\cdot x}`$；

- 因此模式展开本质上是在质量壳超双曲面上的遍历与叠加。

---

## 3. 场算符的四维傅里叶变换

由 Srednicki 约定

```math
\tilde\phi(p)=\int d^4x\,e^{-ip\cdot x}\phi(x).
```

由于 $`\phi`$ 满足 Klein–Gordon 方程，$`\tilde\phi(p)`$ 只支在质量壳上：

```math
p^2=-m^2.
```

结果为

```math
\tilde\phi(p) = 2\pi\,\delta(p^2+m^2) \left[ \theta(p^0)a(\mathbf p) +\theta(-p^0)a^\dagger(-\mathbf p) \right].
```

等价地，

```math
\tilde\phi(p) = \frac{2\pi}{2\omega_{\mathbf p}} \left[ a(\mathbf p)\delta(p^0-\omega_{\mathbf p}) + a^\dagger(-\mathbf p)\delta(p^0+\omega_{\mathbf p}) \right].
```

正能壳 $`p^0=+\omega_{\mathbf p}`$ 对应湮灭算符 $`a(\mathbf p)`$；负能壳 $`p^0=-\omega_{\mathbf p}`$ 对应产生算符 $`a^\dagger(-\mathbf p)`$。

### 推导要点

代入模式展开：

```math
\begin{aligned} \tilde\phi(p) &=\int d^4x\,e^{-ip\cdot x}\phi(x)\\ &=\int d^4x\,e^{-ip\cdot x} \int \frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf q}} \left[ a(\mathbf q)e^{+iq\cdot x} +a^\dagger(\mathbf q)e^{-iq\cdot x} \right]. \end{aligned}
```

交换积分顺序：

```math
\begin{aligned} \tilde\phi(p) &=\int \frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf q}} \Bigg[ a(\mathbf q)\int d^4x\,e^{-i(p-q)\cdot x} \\ &\qquad\qquad\qquad +a^\dagger(\mathbf q)\int d^4x\,e^{-i(p+q)\cdot x} \Bigg]. \end{aligned}
```

利用

```math
\int d^4x\,e^{-ik\cdot x}=(2\pi)^4\delta^4(k),
```

得到

```math
\int d^4x\,e^{-i(p-q)\cdot x} =(2\pi)^4\delta^4(p-q),
```

```math
\int d^4x\,e^{-i(p+q)\cdot x} =(2\pi)^4\delta^4(p+q).
```

于是

```math
\begin{aligned} \tilde\phi(p) &=\int \frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf q}} \Bigg[ a(\mathbf q)(2\pi)^4\delta^4(p-q) \\ &\qquad\qquad\qquad +a^\dagger(\mathbf q)(2\pi)^4\delta^4(p+q) \Bigg]. \end{aligned}
```

其中 $`q^0=\omega_{\mathbf q}`$，所以

```math
\delta^4(p-q) = \delta(p^0-\omega_{\mathbf q})\delta^3(\mathbf p-\mathbf q),
```

```math
\delta^4(p+q) = \delta(p^0+\omega_{\mathbf q})\delta^3(\mathbf p+\mathbf q).
```

第一项中空间 delta 强制 $`\mathbf q=\mathbf p`$：

```math
\frac{2\pi}{2\omega_{\mathbf p}} a(\mathbf p)\delta(p^0-\omega_{\mathbf p}).
```

第二项中空间 delta 强制 $`\mathbf q=-\mathbf p`$：

```math
\frac{2\pi}{2\omega_{\mathbf p}} a^\dagger(-\mathbf p)\delta(p^0+\omega_{\mathbf p}).
```

因此

```math
\tilde\phi(p) = \frac{2\pi}{2\omega_{\mathbf p}} \left[ a(\mathbf p)\delta(p^0-\omega_{\mathbf p}) + a^\dagger(-\mathbf p)\delta(p^0+\omega_{\mathbf p}) \right].
```

在 $`(-,+,+,+)`$ 度规下，

```math
p^2+m^2=-(p^0)^2+\mathbf p^2+m^2 =\omega_{\mathbf p}^2-(p^0)^2.
```

于是

```math
\delta(p^2+m^2) = \frac{1}{2\omega_{\mathbf p}} \left[ \delta(p^0-\omega_{\mathbf p}) + \delta(p^0+\omega_{\mathbf p}) \right].
```

代入得

```math
\tilde\phi(p) = 2\pi\,\delta(p^2+m^2) \left[ \theta(p^0)a(\mathbf p) + \theta(-p^0)a^\dagger(-\mathbf p) \right].
```

---

## 4. 场算符与动量密度算符的等时对易子

动量密度算符为

```math
\pi(x)=\frac{\partial\mathcal L}{\partial(\partial_0\phi)} =\partial_0\phi(x).
```

代入模式展开：

```math
\pi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ -i\omega_{\mathbf p}\,a(\mathbf p)e^{+ip\cdot x} +i\omega_{\mathbf p}\,a^\dagger(\mathbf p)e^{-ip\cdot x} \right].
```

要计算的是等时对易子

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)].
```

令 $`x^0=y^0=t`$。代入模式展开：

```math
\begin{aligned} [\phi(x),\pi(y)] &= \int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \int \frac{d^3q}{(2\pi)^3\,2\omega_{\mathbf q}} \Bigg[ [a(\mathbf p),-i\omega_{\mathbf q}a(\mathbf q)]e^{+ip\cdot x}e^{+iq\cdot y} \\ &\qquad +[a(\mathbf p),i\omega_{\mathbf q}a^\dagger(\mathbf q)]e^{+ip\cdot x}e^{-iq\cdot y} \\ &\qquad +[a^\dagger(\mathbf p),-i\omega_{\mathbf q}a(\mathbf q)]e^{-ip\cdot x}e^{+iq\cdot y} \\ &\qquad +[a^\dagger(\mathbf p),i\omega_{\mathbf q}a^\dagger(\mathbf q)]e^{-ip\cdot x}e^{-iq\cdot y} \Bigg]. \end{aligned}
```

只有第二项和第三项非零：

```math
[a(\mathbf p),a^\dagger(\mathbf q)] =(2\pi)^3\,2\omega_{\mathbf p}\,\delta^3(\mathbf p-\mathbf q),
```

```math
[a^\dagger(\mathbf p),a(\mathbf q)] =-(2\pi)^3\,2\omega_{\mathbf q}\,\delta^3(\mathbf p-\mathbf q).
```

因此

```math
\begin{aligned} [\phi(x),\pi(y)] &= \int \frac{d^3p\,d^3q}{(2\pi)^6\,4\omega_{\mathbf p}\omega_{\mathbf q}} \Bigg[ i\omega_{\mathbf q}(2\pi)^3\,2\omega_{\mathbf p} \delta^3(\mathbf p-\mathbf q) e^{+ip\cdot x}e^{-iq\cdot y} \\ &\qquad +i\omega_{\mathbf q}(2\pi)^3\,2\omega_{\mathbf q} \delta^3(\mathbf p-\mathbf q) e^{-ip\cdot x}e^{+iq\cdot y} \Bigg]. \end{aligned}
```

对 $`\mathbf q`$ 积分，利用 $`\delta^3(\mathbf p-\mathbf q)`$ 得到 $`\mathbf q=\mathbf p`$，于是 $`\omega_{\mathbf q}=\omega_{\mathbf p}`$。两项系数相同：

```math
\frac{i\omega_{\mathbf p}(2\pi)^3\,2\omega_{\mathbf p}} {(2\pi)^6\,4\omega_{\mathbf p}^2} = \frac{i}{2(2\pi)^3}.
```

所以

```math
[\phi(x),\pi(y)] = \int d^3p\, \frac{i}{2(2\pi)^3} \left[ e^{+ip\cdot(x-y)} + e^{-ip\cdot(x-y)} \right].
```

在等时 $`x^0=y^0=t`$ 下，时间指数为 $`1`$，故

```math
p\cdot(x-y)=\mathbf p\cdot(\mathbf x-\mathbf y).
```

于是

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)] = \int \frac{d^3p}{(2\pi)^3}\, \frac{i}{2} \left[ e^{+i\mathbf p\cdot(\mathbf x-\mathbf y)} + e^{-i\mathbf p\cdot(\mathbf x-\mathbf y)} \right].
```

利用

```math
\int \frac{d^3p}{(2\pi)^3}e^{\pm i\mathbf p\cdot(\mathbf x-\mathbf y)} =\delta^3(\mathbf x-\mathbf y),
```

得到

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)] = i\delta^3(\mathbf x-\mathbf y).
```

若恢复 $`\hbar`$，则为

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)] = i\hbar\,\delta^3(\mathbf x-\mathbf y).
```

同时有

```math
[\pi(t,\mathbf x),\phi(t,\mathbf y)] = -i\delta^3(\mathbf x-\mathbf y),
```

以及

```math
[\phi(t,\mathbf x),\phi(t,\mathbf y)]=0,\qquad [\pi(t,\mathbf x),\pi(t,\mathbf y)]=0.
```

这就是 Klein–Gordon 场的正则等时对易关系。

---

## 5. 如何理解 $`a^\dagger(\mathbf k)`$ 与 $`e^{-ik\cdot x}`$

可以这样理解，但要把“算符”和“模式函数”的角色分清楚。

在 Srednicki 约定下：

```math
\phi(x)=\int \frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf k}} \left[ a(\mathbf k)e^{+ik\cdot x} +a^\dagger(\mathbf k)e^{-ik\cdot x} \right], \qquad k^0=\omega_{\mathbf k}.
```

其中 $`a^\dagger(\mathbf k)`$ 是动量空间的产生算符，它只负责“在动量 $`\mathbf k`$ 上产生一个粒子”。它本身不依赖于时空坐标 $`x`$。

真正携带时空依赖的是模式函数 $`e^{\pm ik\cdot x}`$。对于产生算符那一项，是

```math
a^\dagger(\mathbf k)e^{-ik\cdot x}.
```

把它作用在真空上：

```math
\phi(x)|0\rangle = \int \frac{d^3k}{(2\pi)^3\,2\omega_{\mathbf k}} e^{-ik\cdot x}\,a^\dagger(\mathbf k)|0\rangle.
```

定义单粒子态

```math
|\mathbf k\rangle \propto a^\dagger(\mathbf k)|0\rangle,
```

则

```math
\langle 0|\phi(x)|\mathbf k\rangle \propto e^{-ik\cdot x}.
```

所以在坐标空间里，这个被产生的粒子呈现的波形态就是平面波 $`e^{-ik\cdot x}`$。

因此可以说：

- $`a^\dagger(\mathbf k)`$ 负责“创生”，并选定动量 $`\mathbf k`$；

- $`e^{-ik\cdot x}`$ 负责给出这个粒子在时空中的波形态；

- 场算符 $`\phi(x)`$ 则是所有动量模式产生算符与湮灭算符的叠加。

需要注意两点：

1. **符号约定依赖**：在 Srednicki 约定下，产生算符对应的是 $`e^{-ik\cdot x}`$。如果换用 $`(+,-,-,-)`$ 度规和相反的傅里叶相位约定，产生算符对应的可能是 $`e^{+ik\cdot x}`$。所以“看 $`e^{-ikx}`$”是在 Srednicki 约定下成立。

2. $`a^\dagger(\mathbf k)`$** 本身没有 **$`x`$** 依赖**：它只是在动量空间产生一个动量本征态。时空波形态是模式函数 $`e^{-ik\cdot x}`$ 提供的，不是产生算符本身提供的。

---

## 6. 实标量场的验证与复标量场的自由度

### 6.1 实标量场：$`\phi^\dagger(x)=\phi(x)`$

用 Srednicki 约定下的模式展开，可以直接验证实标量场满足

```math
\phi^\dagger(x)=\phi(x).
```

实 Klein–Gordon 场的模式展开为

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x} \right], \qquad p^0=\omega_{\mathbf p}.
```

取厄米共轭：

```math
\phi^\dagger(x) = \int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a^\dagger(\mathbf p)\bigl(e^{+ip\cdot x}\bigr)^* +a(\mathbf p)\bigl(e^{-ip\cdot x}\bigr)^* \right].
```

由于 $`p\cdot x`$ 是实数，

```math
\bigl(e^{+ip\cdot x}\bigr)^*=e^{-ip\cdot x}, \qquad \bigl(e^{-ip\cdot x}\bigr)^*=e^{+ip\cdot x}.
```

所以

```math
\phi^\dagger(x) = \int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a^\dagger(\mathbf p)e^{-ip\cdot x} +a(\mathbf p)e^{+ip\cdot x} \right] = \phi(x).
```

这正是实标量场的定义：场算符是厄米的。

---

### 6.2 复标量场：自由度多一倍

如果 $`\phi(x)`$ 不是实标量场，而是复标量场，那么 $`\phi`$ 与 $`\phi^\dagger`$ 是独立的。此时模式展开需要两套算符：

```math
\phi(x) = \int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +b^\dagger(\mathbf p)e^{-ip\cdot x} \right],
```

```math
\phi^\dagger(x) = \int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a^\dagger(\mathbf p)e^{-ip\cdot x} +b(\mathbf p)e^{+ip\cdot x} \right].
```

其中：

- $`a^\dagger(\mathbf p)`$ 产生粒子；

- $`b^\dagger(\mathbf p)`$ 产生反粒子；

- $`a(\mathbf p)`$ 湮灭粒子；

- $`b(\mathbf p)`$ 湮灭反粒子。

对易关系为

```math
[a(\mathbf p),a^\dagger(\mathbf q)] = (2\pi)^3\,2\omega_{\mathbf p}\,\delta^3(\mathbf p-\mathbf q),
```

```math
[b(\mathbf p),b^\dagger(\mathbf q)] = (2\pi)^3\,2\omega_{\mathbf p}\,\delta^3(\mathbf p-\mathbf q),
```

其余对易子为零，特别是 $`a`$ 与 $`b`$ 之间相互对易。

显然此时

```math
\phi^\dagger(x)\neq \phi(x),
```

因为 $`\phi^\dagger`$ 中的算符结构是 $`a^\dagger,b`$，而 $`\phi`$ 中的算符结构是 $`a,b^\dagger`$。

---

### 6.3 与两个实标量场的关系

复标量场可以写成两个实标量场：

```math
\phi(x)=\frac{1}{\sqrt{2}}\bigl(\phi_1(x)+i\phi_2(x)\bigr), \qquad \phi^\dagger(x)=\frac{1}{\sqrt{2}}\bigl(\phi_1(x)-i\phi_2(x)\bigr).
```

其中 $`\phi_1,\phi_2`$ 都是实标量场，各自满足

```math
\phi_1^\dagger=\phi_1,\qquad \phi_2^\dagger=\phi_2.
```

因此：

- 实标量场：每个动量模式只有一个振子自由度；

- 复标量场：每个动量模式有两个振子自由度，分别对应粒子与反粒子；

- 所以复标量场的自由度比实标量场多一倍。

---

## 7. 小结

在 Srednicki 约定下：

- 场算符模式展开为

```math
\phi(x)=\int \frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[ a(\mathbf p)e^{+ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x} \right].
```

- 经典 Klein–Gordon 方程的解给出平面波叠加，正则量子化把模式系数提升为算符，并要求它们满足对易关系。

- 模式展开本来应在四维动量空间遍历，但 on-shell 条件 (p<sup>2=-m</sup>2) 把它限制在质量壳超双曲面上，因此只需对三维动量积分，并在每个模式上取 ($`p^0=\omega_{\mathbf p}`$)。

- 四维傅里叶变换为

```math
\tilde\phi(p) = 2\pi\,\delta(p^2+m^2) \left[ \theta(p^0)a(\mathbf p) +\theta(-p^0)a^\dagger(-\mathbf p) \right].
```

- 等时正则对易关系为

```math
[\phi(t,\mathbf x),\pi(t,\mathbf y)] = i\delta^3(\mathbf x-\mathbf y).
```

- 产生算符 $`a^\dagger(\mathbf k)`$ 负责创生和动量选择，模式函数 $`e^{-ik\cdot x}`$ 负责粒子在时空中的波形态。

- 实标量场满足 $`\phi^\dagger(x)=\phi(x)`$；复标量场则 $`\phi^\dagger(x)\neq\phi(x)`$，需要两套算符 $`a,a^\dagger`$ 与 $`b,b^\dagger`$，等价于两个实标量场，自由度多一倍。
