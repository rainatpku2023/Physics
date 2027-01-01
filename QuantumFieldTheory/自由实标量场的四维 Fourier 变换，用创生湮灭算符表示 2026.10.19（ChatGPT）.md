# 自由实标量场的四维 Fourier 变换，用创生湮灭算符表示 2026.10.19（ChatGPT）

## 1. 场的模展开与 Fourier 变换约定

自由实标量场的模展开为

```math
\varphi(x)=\int\widetilde{dp}\, \left[a(\mathbf p)e^{ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x}\right],
```

其中

```math
\widetilde{dp}\equiv\frac{d^3\mathbf p}{(2\pi)^3\,2\omega_{\mathbf p}}, \qquad \omega_{\mathbf p}=\sqrt{\mathbf p^2+m^2}, \qquad p^\mu=(\omega_{\mathbf p},\mathbf p).
```

这里积分中的 $`p`$ 已经位于正能量质量壳上：

```math
p^0=\omega_{\mathbf p},\qquad p^2=-m^2.
```

取四维 Fourier 变换

```math
\widetilde\varphi(k)\equiv\int d^4x\,\varphi(x)e^{-ik\cdot x}, \qquad \varphi(x)=\int\frac{d^4k}{(2\pi)^4}\,\widetilde\varphi(k)e^{ik\cdot x}.
```

此处 $`k`$ 是一般四动量；其质量壳限制将由计算得到的 δ 函数给出。

## 2. 代入模展开并完成时空积分

```math
\begin{aligned} \widetilde\varphi(k) &=\int d^4x\,e^{-ik\cdot x} \int\frac{d^3\mathbf p}{(2\pi)^3\,2\omega_{\mathbf p}} \left[a(\mathbf p)e^{ip\cdot x} +a^\dagger(\mathbf p)e^{-ip\cdot x}\right]\\ &=\int\frac{d^3\mathbf p}{(2\pi)^3\,2\omega_{\mathbf p}} \int d^4x\, \left[a(\mathbf p)e^{i(p-k)\cdot x} +a^\dagger(\mathbf p)e^{-i(p+k)\cdot x}\right]. \end{aligned}
```

利用

```math
\int d^4x\,e^{iq\cdot x}=(2\pi)^4\delta^{(4)}(q), \qquad \delta^{(4)}(-q)=\delta^{(4)}(q),
```

得到

```math
\widetilde\varphi(k)= \int\frac{d^3\mathbf p}{(2\pi)^3\,2\omega_{\mathbf p}} (2\pi)^4\left[ a(\mathbf p)\delta^{(4)}(p-k) +a^\dagger(\mathbf p)\delta^{(4)}(p+k) \right].
```

由于 $`p^0=\omega_{\mathbf p}`$，可拆成

```math
\begin{aligned} \widetilde\varphi(k)=2\pi\int\frac{d^3\mathbf p}{2\omega_{\mathbf p}} \big[&a(\mathbf p)\delta^{(3)}(\mathbf p-\mathbf k) \delta(\omega_{\mathbf p}-k^0)\\ &+a^\dagger(\mathbf p)\delta^{(3)}(\mathbf p+\mathbf k) \delta(\omega_{\mathbf p}+k^0)\big]. \end{aligned}
```

第一项的三维 δ 函数令 $`\mathbf p=\mathbf k`$，第二项则令 $`\mathbf p=-\mathbf k`$。同时

```math
\omega_{-\mathbf k}=\omega_{\mathbf k}.
```

因此

```math
\boxed{ \widetilde\varphi(k)=\frac{2\pi}{2\omega_{\mathbf k}} \left[ a(\mathbf k)\delta(k^0-\omega_{\mathbf k}) +a^\dagger(-\mathbf k)\delta(k^0+\omega_{\mathbf k}) \right]. }
```

## 3. δ 函数换元与阶跃函数

对于具有简单零点 $`x_i`$ 的函数 $`f(x)`$，

```math
\delta(f(x))=\sum_{i}\frac{\delta(x-x_i)}{|f'(x_i)|}, \qquad f(x_i)=0,\quad f'(x_i)\ne0.
```

令

```math
f(k^0)=(k^0)^2-\omega_{\mathbf k}^2 =(k^0-\omega_{\mathbf k})(k^0+\omega_{\mathbf k}).
```

其两个零点及导数为

```math
k^0=\pm\omega_{\mathbf k},\qquad f'(k^0)=2k^0,\qquad |f'(\pm\omega_{\mathbf k})|=2\omega_{\mathbf k}.
```

这里取 $`\omega_{\mathbf k}>0`$。于是

```math
\delta\!\left((k^0)^2-\omega_{\mathbf k}^2\right) =\frac1{2\omega_{\mathbf k}} \left[\delta(k^0-\omega_{\mathbf k}) +\delta(k^0+\omega_{\mathbf k})\right].
```

乘以 $`\theta(k^0)`$ 时，负能量零点被排除：

```math
\begin{aligned} \delta\!\left((k^0)^2-\omega_{\mathbf k}^2\right)\theta(k^0) &=\frac{\delta(k^0-\omega_{\mathbf k})}{2\omega_{\mathbf k}}\theta(k^0) +\frac{\delta(k^0+\omega_{\mathbf k})}{2\omega_{\mathbf k}}\theta(k^0)\\ &=\frac{\delta(k^0-\omega_{\mathbf k})}{2\omega_{\mathbf k}}. \end{aligned}
```

同理，

```math
\delta\!\left((k^0)^2-\omega_{\mathbf k}^2\right)\theta(-k^0) =\frac{\delta(k^0+\omega_{\mathbf k})}{2\omega_{\mathbf k}}.
```

因此第 2 节的结果也可写成

```math
\begin{aligned} \widetilde\varphi(k) =2\pi\,\delta\!\left((k^0)^2-\omega_{\mathbf k}^2\right) \left[a(\mathbf k)\theta(k^0) +a^\dagger(-\mathbf k)\theta(-k^0)\right]. \end{aligned}
```

## 4. 协变形式与质量壳支撑

在 $`(-,+,+,+)`$ 度规下，

```math
k^2+m^2=-(k^0)^2+\mathbf k^2+m^2 =-\left[(k^0)^2-\omega_{\mathbf k}^2\right].
```

利用 $`\delta(-u)=\delta(u)`$，最终得到

```math
\boxed{ \widetilde\varphi(k)=2\pi\delta(k^2+m^2) \left[a(\mathbf k)\theta(k^0) +a^\dagger(-\mathbf k)\theta(-k^0)\right]. }
```

该式表明，自由场的四维 Fourier 变换只支撑在质量壳 $`k^2=-m^2`$ 上。正能量分支对应湮灭算符，负能量分支对应产生算符。

也可直接从自由 Klein–Gordon 方程看出这一点：

```math
(m^2-\partial^2)\varphi(x)=0 \quad\Longrightarrow\quad (k^2+m^2)\widetilde\varphi(k)=0.
```

## 5. 检查实场的 Hermitian 条件

实标量场满足 $`\varphi(x)^\dagger=\varphi(x)`$，因此其 Fourier 变换应满足

```math
\widetilde\varphi(k)^\dagger=\widetilde\varphi(-k).
```

由最终表达式，

```math
\widetilde\varphi(k)^\dagger =2\pi\delta(k^2+m^2) \left[a^\dagger(\mathbf k)\theta(k^0) +a(-\mathbf k)\theta(-k^0)\right],
```

而

```math
\widetilde\varphi(-k) =2\pi\delta(k^2+m^2) \left[a(-\mathbf k)\theta(-k^0) +a^\dagger(\mathbf k)\theta(k^0)\right],
```

二者一致。这也检查了负频率项中 $`-\mathbf k`$ 标记的正确性。

本推导针对自由场，或散射理论中的渐近自由场。相互作用 Heisenberg 场一般不能直接套用这一只含单粒子质量壳的模展开。
