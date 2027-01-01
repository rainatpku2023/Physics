# 11月18日笔记：Dirac 场

整理说明：这份笔记按檀时钠老师讲义第 58 页到第 60 页上半部分整理，覆盖“从两个 Majorana 场构造 Dirac 场”到 Dirac 场的电荷 $`Q`$ 与 $`U(1)`$ 对称性。约定与前面几讲一致：Srednicki 记号与归一化，度规取 $`-+++`$。

## 0. 约定与回顾

### 0.1 记号

本课程沿用 Majorana 基下的实矩阵 $`C^\mu`$：

```math
\frac12\{C^\mu,C^\nu\}=\eta^{\mu\nu}I, \qquad \eta_{\mu\nu}=\operatorname{diag}(-1,+1,+1,+1).
```

为简写，定义

```math
\not\!\!\partial\equiv C^\mu\partial_\mu, \qquad \not\!\!p\equiv C^\mu p_\mu.
```

**与 Srednicki 的 **$`\gamma^\mu`$** 的关系**：本课程把 Majorana 基下的 gamma 矩阵记作 $`C^\mu`$。若按 Srednicki 的 $`\gamma^\mu`$ 书写，只需把 $`C^\mu`$ 替换为相应的 $`\gamma^\mu`$；Clifford 代数的结构相同，只是矩阵表示和度规约定要统一。

Majorana 方程写成

```math
(\not\!\!\partial+m)\phi=0.
```

Fourier 变换约定：

```math
\phi(x)=\int\frac{d^4p}{(2\pi)^4}\tilde\phi(p)e^{ipx}.
```

在壳时

```math
p^0=\omega_{\mathbf{p}}=\sqrt{\mathbf{p}^2+m^2}, \qquad \widetilde{dp}=\frac{d^3p}{(2\pi)^3\,2\omega_{\mathbf{p}}}.
```

旋量归一化：

```math
u_s^\dagger(\mathbf{p})u_{s'}(\mathbf{p}) =2\omega_{\mathbf{p}}\delta_{ss'}.
```

### 0.2 Majorana 场的回顾

Majorana 场的模式展开为

```math
\phi(x)=\sum_{s=\pm}\int\widetilde{dp} \left[ b_s(\mathbf{p})u_s(\mathbf{p})e^{ipx} +b_s^\dagger(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right].
```

其动量算符（正规序后）为

```math
P^\mu=\sum_{s=\pm}\int\widetilde{dp}\, p^\mu\,b_s^\dagger(\mathbf{p})b_s(\mathbf{p}),
```

真空满足

```math
b_s(\mathbf{p})|0\rangle=0, \qquad \langle 0|0\rangle=1.
```

Majorana 场是实场，只有一组产生、湮灭算符 $`b_s,b_s^\dagger`$，所以它描述的是自身共轭的粒子，没有独立的粒子与反粒子。

---

## 1. 从两个 Majorana 场到 Dirac 场

### 1.1 两个等质量的 Majorana 场

取两个 Majorana 场

```math
\phi_a(x),\qquad \zeta_a(x), \qquad a=1,\dots,4,
```

它们满足

```math
(\not\!\!\partial+m)\phi=0, \qquad (\not\!\!\partial+m)\zeta=0,
```

质量相同。它们的等时反对易关系为

```math
\{\phi_a(t,\mathbf{x}),\phi_b(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}),
```

```math
\{\zeta_a(t,\mathbf{x}),\zeta_b(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}),
```

并且

```math
\{\phi_a(t,\mathbf{x}),\zeta_b(t,\mathbf{y})\}=0.
```

### 1.2 定义复的 Dirac 场

定义

```math
\boxed{ \Psi(x)\equiv\frac{\phi(x)+i\zeta(x)}{\sqrt2}. }
```

由于 $`\phi,\zeta`$ 是厄米的，

```math
\Psi^\dagger(x)=\frac{\phi(x)-i\zeta(x)}{\sqrt2}.
```

反过来，

```math
\phi(x)=\frac{\Psi(x)+\Psi^\dagger(x)}{\sqrt2}, \qquad \zeta(x)=\frac{\Psi(x)-\Psi^\dagger(x)}{i\sqrt2}.
```

因此 Dirac 场是复场，$`\Psi^\dagger\ne\Psi`$。它的实部和虚部分别是两个 Majorana 场。

### 1.3 Dirac 方程

把定义代入 Majorana 方程：

```math
(\not\!\!\partial+m)\Psi =\frac{1}{\sqrt2} \left[ (\not\!\!\partial+m)\phi +i(\not\!\!\partial+m)\zeta \right]=0.
```

所以

```math
\boxed{ (\not\!\!\partial+m)\Psi=0, }
```

即

```math
\boxed{ (C^\mu\partial_\mu+m)\Psi=0. }
```

这就是 Dirac 方程。

**关键区别**：Majorana 场是实场，$`\phi^\dagger=\phi`$；Dirac 场是复场，$`\Psi`$ 与 $`\Psi^\dagger`$ 独立。Dirac 场多出的一个复相位，正是后面 $`U(1)`$ 电荷的起源。

---

## 2. Dirac 场的反对易关系

### 2.1 从 φ,ζ 推出

由定义

```math
\Psi_a=\frac{\phi_a+i\zeta_a}{\sqrt2}, \qquad \Psi_a^\dagger=\frac{\phi_a-i\zeta_a}{\sqrt2}.
```

先算 $`\{\Psi_a,\Psi_b\}`$：

```math
\begin{aligned} \{\Psi_a,\Psi_b\} &=\frac12\{\phi_a+i\zeta_a,\phi_b+i\zeta_b\}\\ &=\frac12\Big( \{\phi_a,\phi_b\} -\{\zeta_a,\zeta_b\} +i\{\phi_a,\zeta_b\} +i\{\zeta_a,\phi_b\} \Big)\\ &=\frac12\left(\delta_{ab}-\delta_{ab}+0+0\right)\delta^3(\mathbf{x}-\mathbf{y})\\ &=0. \end{aligned}
```

同理，

```math
\{\Psi_a^\dagger,\Psi_b^\dagger\}=0.
```

再算 $`\{\Psi_a,\Psi_b^\dagger\}`$：

```math
\begin{aligned} \{\Psi_a,\Psi_b^\dagger\} &=\frac12\{\phi_a+i\zeta_a,\phi_b-i\zeta_b\}\\ &=\frac12\Big( \{\phi_a,\phi_b\} +\{\zeta_a,\zeta_b\} -i\{\phi_a,\zeta_b\} +i\{\zeta_a,\phi_b\} \Big)\\ &=\frac12\left(\delta_{ab}+\delta_{ab}\right)\delta^3(\mathbf{x}-\mathbf{y})\\ &=\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}). \end{aligned}
```

因此

```math
\boxed{ \{\Psi_a(t,\mathbf{x}),\Psi_b(t,\mathbf{y})\}=0, }
```

```math
\boxed{ \{\Psi_a^\dagger(t,\mathbf{x}),\Psi_b^\dagger(t,\mathbf{y})\}=0, }
```

```math
\boxed{ \{\Psi_a(t,\mathbf{x}),\Psi_b^\dagger(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}). }
```

**物理意义**：$`\Psi`$ 和 $`\Psi^\dagger`$ 是独立的算符；只有 $`\Psi`$ 与 $`\Psi^\dagger`$ 之间有非零的等时反对易子。这正是复费米场与实 Majorana 场的根本区别。

---

## 3. 模式展开与 b,d 算符

### 3.1 φ,ζ 的展开

Majorana 场 $`\phi`$ 和 $`\zeta`$ 分别展开为

```math
\phi(x)=\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^{(\phi)}(\mathbf{p})u_s(\mathbf{p})e^{ipx} +b_s^{(\phi)\dagger}(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right],
```

```math
\zeta(x)=\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^{(\zeta)}(\mathbf{p})u_s(\mathbf{p})e^{ipx} +b_s^{(\zeta)\dagger}(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right].
```

它们各自的算符满足

```math
\{b_s^{(\phi)}(\mathbf{p}),b_{s'}^{(\phi)\dagger}(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'},
```

```math
\{b_s^{(\zeta)}(\mathbf{p}),b_{s'}^{(\zeta)\dagger}(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'},
```

其余反对易子为零。

### 3.2 定义 b 与 d 算符

把 Dirac 场写成

```math
\Psi=\frac{\phi+i\zeta}{\sqrt2}.
```

代入展开：

```math
\begin{aligned} \Psi(x) &=\frac{1}{\sqrt2} \sum_s\int\widetilde{dp} \Big[ (b_s^{(\phi)}+ib_s^{(\zeta)})u_s e^{ipx}\\ &\qquad\qquad +(b_s^{(\phi)\dagger}+ib_s^{(\zeta)\dagger})u_s^* e^{-ipx} \Big]. \end{aligned}
```

定义

```math
\boxed{ b_s(\mathbf{p}) \equiv\frac{b_s^{(\phi)}(\mathbf{p})+i b_s^{(\zeta)}(\mathbf{p})}{\sqrt2}, }
```

```math
\boxed{ d_s(\mathbf{p}) \equiv\frac{b_s^{(\phi)}(\mathbf{p})-i b_s^{(\zeta)}(\mathbf{p})}{\sqrt2}. }
```

则

```math
b_s^{(\phi)\dagger}+i b_s^{(\zeta)\dagger} =\sqrt2\,d_s^\dagger,
```

因为

```math
d_s^\dagger =\frac{b_s^{(\phi)\dagger}+i b_s^{(\zeta)\dagger}}{\sqrt2}.
```

于是 Dirac 场的模式展开为

```math
\boxed{ \Psi(x) =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s(\mathbf{p})u_s(\mathbf{p})e^{ipx} +d_s^\dagger(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right]. }
```

若把反粒子旋量记作 $`v_s(\mathbf{p})\equiv u_s^*(\mathbf{p})`$（本课程约定），则可写成常见的 $`v_s`$ 形式

```math
\boxed{ \Psi(x) =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s(\mathbf{p})u_s(\mathbf{p})e^{ipx} +d_s^\dagger(\mathbf{p})v_s(\mathbf{p})e^{-ipx} \right]. }
```

**解释**：第一项 $`b_s u_s e^{ipx}`$ 消灭一个粒子；第二项 $`d_s^\dagger u_s^* e^{-ipx}`$ 产生一个反粒子。Dirac 场同时包含粒子与反粒子。

### 3.3 反解 b,d

利用 $`u_s^\dagger u_{s'}=2\omega\delta_{ss'}`$，可以把 $`b_s,d_s`$ 从场中反解出来：

```math
\boxed{ b_s(\mathbf{p}) =\int d^3x\,e^{-ipx}\, u_s^\dagger(\mathbf{p})\Psi(x), }
```

```math
\boxed{ d_s(\mathbf{p}) =\int d^3x\,e^{-ipx}\, \Psi^\dagger(x)u_s^*(\mathbf{p}). }
```

**检查**：第一式代入 $`\Psi`$ 的展开，正频项给出 $`u_s^\dagger u_{s'}=2\omega\delta_{ss'}`$，与 $`\widetilde{dp}`$ 中的 $`1/(2\omega)`$ 抵消；负频项振荡积分为零。第二式同理，只是用 $`\Psi^\dagger`$ 把 $`d_s`$ 挑出来。

### 3.4 b,d 的反对易关系

由 $`b^{(\phi)},b^{(\zeta)}`$ 的反对易关系，可以推出

```math
\boxed{ \{b_s(\mathbf{p}),b_{s'}(\mathbf{p}')\}=0, }
```

```math
\boxed{ \{d_s(\mathbf{p}),d_{s'}(\mathbf{p}')\}=0, }
```

```math
\boxed{ \{b_s(\mathbf{p}),d_{s'}(\mathbf{p}')\}=0, }
```

```math
\boxed{ \{b_s(\mathbf{p}),d_{s'}^\dagger(\mathbf{p}')\}=0, }
```

以及

```math
\boxed{ \{b_s(\mathbf{p}),b_{s'}^\dagger(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'}, }
```

```math
\boxed{ \{d_s(\mathbf{p}),d_{s'}^\dagger(\mathbf{p}')\} =2\omega_{\mathbf{p}}(2\pi)^3 \delta^3(\mathbf{p}-\mathbf{p}')\delta_{ss'}. }
```

**推导示例**：

```math
\begin{aligned} \{b_s,b_{s'}^\dagger\} &=\frac12\left( \{b^{(\phi)}_s,b^{(\phi)\dagger}_{s'}\} +\{b^{(\zeta)}_s,b^{(\zeta)\dagger}_{s'}\} \right)\\ &=2\omega\delta\delta_{ss'}. \end{aligned}
```

交叉项因为 $`\{b^{(\phi)},b^{(\zeta)}\}=0`$ 而消失。其余式子同理。

### 3.5 真空与粒子态

定义 Dirac 真空：

```math
\boxed{ b_s(\mathbf{p})|0\rangle=0, \qquad d_s(\mathbf{p})|0\rangle=0, \qquad \langle 0|0\rangle=1. }
```

则

```math
b_s^\dagger(\mathbf{p})|0\rangle
```

是单粒子态，

```math
d_s^\dagger(\mathbf{p})|0\rangle
```

是单反粒子态。更一般地，

```math
b_{s_1}^\dagger(\mathbf{p}_1)\cdots b_{s_n}^\dagger(\mathbf{p}_n)|0\rangle
```

是 $`n`$ 个粒子的态，$`d^\dagger`$ 的乘积给出反粒子态。

---

## 4. 动量与 Hamiltonian

### 4.1 用场表示

Dirac 场的能量动量算符为

```math
\boxed{ P^\mu=-i\int d^3x\,\Psi^\dagger(x)\partial^\mu\Psi(x). }
```

其中 $`\partial^0=-\partial_t`$，$`\partial^i=\partial_i`$。因此

```math
\boxed{ H=P^0 =-i\int d^3x\,\Psi^\dagger\partial^0\Psi =+i\int d^3x\,\Psi^\dagger\partial_t\Psi, }
```

```math
\boxed{ P^i=-i\int d^3x\,\Psi^\dagger\partial_i\Psi. }
```

利用 Dirac 方程，也可以写成

```math
H=\int d^3x\,\Psi^\dagger iC^0(C^i\partial_i+m)\Psi.
```

**说明**：这里的 $`P^\mu`$ 是 Majorana 场 $`P^\mu`$ 的两部分之和：

```math
P^\mu=P^{(\phi)\mu}+P^{(\zeta)\mu}.
```

### 4.2 用 b,d 表示

把模式展开代入，得到

```math
\boxed{ P^\mu =\sum_{s=\pm}\int\widetilde{dp}\, p^\mu\left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) -d_s(\mathbf{p})d_s^\dagger(\mathbf{p}) \right]. }
```

注意反粒子项是 $`-d d^\dagger`$，不是 $`+d^\dagger d`$。利用反对易关系

```math
d_s(\mathbf{p})d_s^\dagger(\mathbf{p}) =-d_s^\dagger(\mathbf{p})d_s(\mathbf{p}) +\text{const},
```

可以写成正规序形式

```math
\boxed{ P^\mu =\text{const} +\sum_{s=\pm}\int\widetilde{dp}\, p^\mu\left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) +d_s^\dagger(\mathbf{p})d_s(\mathbf{p}) \right]. }
```

**物理意义**：粒子和反粒子对能量的贡献都是正的。中间的负号只是反对易关系带来的；正规序后变成加号。常数是真空零点能（fermion 的零点能为负，通常丢弃）。

---

## 5. 电荷 Q 与 U(1) 对称性

### 5.1 定义电荷

定义

```math
\boxed{ Q\equiv\int d^3x\,\Psi^\dagger(x)\Psi(x). }
```

把模式展开代入：

```math
\boxed{ Q =\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) +d_s(\mathbf{p})d_s^\dagger(\mathbf{p}) \right]. }
```

利用 $`d d^\dagger=-d^\dagger d+\text{const}`$，得到正规序形式

```math
\boxed{ Q =\text{const} +\sum_{s=\pm}\int\widetilde{dp} \left[ b_s^\dagger(\mathbf{p})b_s(\mathbf{p}) -d_s^\dagger(\mathbf{p})d_s(\mathbf{p}) \right]. }
```

因此：

- $`b_s^\dagger b_s`$ 的系数是 $`+1`$：粒子带电荷 $`+1`$；

- $`d_s^\dagger d_s`$ 的系数是 $`-1`$：反粒子带电荷 $`-1`$。

### 5.2 Q 与场算符的对易子

由 $`Q`$ 的 mode 表示和 $`b,d`$ 的反对易关系，可以得到

```math
\boxed{ [Q,b_s(\mathbf{p})]=-b_s(\mathbf{p}), \qquad [Q,b_s^\dagger(\mathbf{p})]=+b_s^\dagger(\mathbf{p}), }
```

```math
\boxed{ [Q,d_s(\mathbf{p})]=+d_s(\mathbf{p}), \qquad [Q,d_s^\dagger(\mathbf{p})]=-d_s^\dagger(\mathbf{p}). }
```

因此对场算符：

```math
\boxed{ [Q,\Psi(x)]=-\Psi(x), \qquad [Q,\Psi^\dagger(x)]=+\Psi^\dagger(x). }
```

**推导示例**：

```math
\begin{aligned} [b^\dagger b,b] &=b^\dagger\{b,b\}-\{b^\dagger,b\}b\\ &=-\{b^\dagger,b\}b\\ &=-b. \end{aligned}
```

同理 $`[b^\dagger b,b^\dagger]=+b^\dagger`$。反粒子项带负号，所以 $`[Q,d]=+d`$。

### 5.3 有限 U(1) 变换

由 $`[Q,\Psi]=-\Psi`$，指数化得到

```math
\boxed{ e^{i\alpha Q}\Psi(x)e^{-i\alpha Q} =e^{-i\alpha}\Psi(x), }
```

```math
\boxed{ e^{i\alpha Q}\Psi^\dagger(x)e^{-i\alpha Q} =e^{+i\alpha}\Psi^\dagger(x). }
```

这就是 Dirac 场的 $`U(1)`$ 相位对称性：

```math
\Psi(x)\to e^{-i\alpha}\Psi(x), \qquad \Psi^\dagger(x)\to e^{+i\alpha}\Psi^\dagger(x).
```

**对比 Majorana**：Majorana 场是实场，不能做这种连续相位变换；Dirac 场是复场，才有 $`U(1)`$ 对称性。

### 5.4 电荷守恒

由

```math
[Q,H]=0,
```

可知

```math
\frac{dQ}{dt}=0.
```

所以 $`Q`$ 是守恒电荷。

**物理图像**：$`Q`$ 数的是“粒子数减反粒子数”。$`b`$ 粒子带 $`+1`$，$`d`$ 反粒子带 $`-1`$；粒子数减反粒子数在相互作用中守恒，对应 Dirac 场的 $`U(1)`$ 对称性。

---

## 6. Majorana 场与 Dirac 场的对比

| <br> | Majorana 场 | Dirac 场 |
| --- | --- | --- |
| 场 | 实场 $`\phi^\dagger=\phi`$ | 复场 $`\Psi^\dagger\ne\Psi`$ |
| 分量 | 4 个实分量（在壳 2 个） | 4 个复分量（8 个实分量；在壳 4 个） |
| 构造 | 一个 Majorana 场 | 两个等质量 Majorana 场 $`\Psi=(\phi+i\zeta)/\sqrt2`$ |
| 产生/湮灭算符 | 一组 $`b,b^\dagger`$ | 两组 $`b,b^\dagger`$ 与 $`d,d^\dagger`$ |
| 粒子/反粒子 | 粒子自身共轭 | 粒子与反粒子不同 |
| 电荷 | 无 | $`Q=\int\Psi^\dagger\Psi`$，粒子 $`+1`$，反粒子 $`-1`$ |
| 对称性 | 无连续 $`U(1)`$ | 有 $`U(1)`$ 相位对称性 |
| 自由度 | 2（一个物理态） | 4（粒子/反粒子各两个自旋态） |

---

## 7. 小结

1. Dirac 场可以看成两个等质量的 Majorana 场：

```math
\Psi=\frac{\phi+i\zeta}{\sqrt2}, \qquad \Psi^\dagger=\frac{\phi-i\zeta}{\sqrt2}.
```

2. 它满足 Dirac 方程

```math
(\not\!\!\partial+m)\Psi=0.
```

3. 等时反对易关系为

```math
\{\Psi_a(t,\mathbf{x}),\Psi_b(t,\mathbf{y})\}=0,
```

```math
\{\Psi_a^\dagger(t,\mathbf{x}),\Psi_b^\dagger(t,\mathbf{y})\}=0,
```

```math
\{\Psi_a(t,\mathbf{x}),\Psi_b^\dagger(t,\mathbf{y})\} =\delta_{ab}\delta^3(\mathbf{x}-\mathbf{y}).
```

4. 模式展开为

```math
\Psi(x)=\sum_{s=\pm}\int\widetilde{dp} \left[ b_s(\mathbf{p})u_s(\mathbf{p})e^{ipx} +d_s^\dagger(\mathbf{p})u_s^*(\mathbf{p})e^{-ipx} \right].
```

5. 动量与电荷为

```math
P^\mu=\text{const} +\sum_{s=\pm}\int\widetilde{dp}\,p^\mu \left[b_s^\dagger b_s+d_s^\dagger d_s\right],
```

```math
Q=\text{const} +\sum_{s=\pm}\int\widetilde{dp} \left[b_s^\dagger b_s-d_s^\dagger d_s\right].
```

6. $`Q`$ 生成 $`U(1)`$ 相位变换：

```math
e^{i\alpha Q}\Psi e^{-i\alpha Q}=e^{-i\alpha}\Psi, \qquad [Q,H]=0.
```

7. 因此 $`Q`$ 守恒，粒子带 $`+1`$ 电荷，反粒子带 $`-1`$ 电荷。

---

## 8. 对应讲义页码

| 讲义页 | 内容 |
| --- | --- |
| p.57 下半 | Majorana 场的 $`P^\mu`$、真空 |
| p.58 | 两个 Majorana 场构造 Dirac 场；Dirac 方程；反对易关系 |
| p.59 | Dirac 场模式展开；$`b,d`$ 算符；$`P^\mu`$；真空 |
| p.60 上半 | 电荷 $`Q`$；$`[Q,\Psi]`$；$`U(1)`$ 变换；$`[Q,H]=0`$ |

---

## 参考

- 檀时钠：《QFT 笔记》第 58–60 页上半。

- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007, Ch. 36–37.
