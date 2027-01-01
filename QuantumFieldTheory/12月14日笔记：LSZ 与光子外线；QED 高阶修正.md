# 12月14日笔记：LSZ 与光子外线；QED 高阶修正

整理说明：这份笔记按 2026-12-14 课堂内容整理，并对照檀时钠讲义第 105–109 页补充了 Feynman 规则、光子 LSZ、$`e^-e^+\to\gamma\gamma`$、外费米子置换、奇费米子圈、光子自能和真空极化。约定与前面几讲一致：Srednicki 记号，度规 $`-+++`$。

## 0. 今天的路线

1. 补充 Feynman 规则：外线、圈、符号；

2. 光子外线的 LSZ 约化；

3. $`e^-e^+\to\gamma\gamma`$ 的树图振幅；

4. 外费米子置换与闭合费米子圈；

5. 光子自能、Dyson 重求和、Ward 恒等式；

6. 真空极化的积分表示。

---

## 0.1 Dirac 场模式展开

自由 Dirac 场：

```math
\Psi(x) = \sum_s\int\widetilde{dp} \left[ b_s(\mathbf p)u_s(\mathbf p)e^{ipx} + d_s^\dagger(\mathbf p)v_s(\mathbf p)e^{-ipx} \right],
```

```math
\bar\Psi(x) = \sum_s\int\widetilde{dp} \left[ b_s^\dagger(\mathbf p)\bar u_s(\mathbf p)e^{-ipx} + d_s(\mathbf p)\bar v_s(\mathbf p)e^{ipx} \right].
```

其中

```math
\widetilde{dp} = \frac{d^3p}{(2\pi)^3\,2\omega_p}, \qquad v_s(\mathbf p)=u_s^*(\mathbf p), \qquad \bar v_s=u_s^T iC^0.
```

反对易关系：

```math
\{b_s(\mathbf p),b_{s'}^\dagger(\mathbf p')\} = \{d_s(\mathbf p),d_{s'}^\dagger(\mathbf p')\} = (2\pi)^3\,2\omega_p\, \delta^3(\mathbf p-\mathbf p') \delta_{ss'}.
```

自旋求和：

```math
\sum_s u_s(p)\bar u_s(p)=m-i\not p, \qquad \sum_s v_s(p)\bar v_s(p)=-(m+i\not p).
```

## 第一部分：Feynman 规则补充

## 1. 旋量指标的乘法

沿每条连续的费米子线，按“纸上从右到左、逆着箭头”的顺序把顶点、传播子、外线因子乘起来。

- 从最右边的 $`\bar u`$ 或 $`\bar v`$ 开始；

- 到最左边的 $`u`$ 或 $`v`$ 结束；

- 闭合费米子圈没有 $`\bar u,\bar v,u,v`$，最后取 trace。

例如 $`e^-e^+\to\gamma\gamma`$ 的一条费米子路径：

```math
\bar v_{s_2}(p_2) ieC^{\nu} \hat S(p_1-k_1) ieC^{\mu} u_{s_1}(p_1).
```

指标顺序是：

```math
\bar v_a (C^\nu)_{ab} \hat S_{bc} (C^\mu)_{cd} u_d.
```

## 2. 动量守恒与圈积分

每个顶点四动量守恒。每个独立圈动量用

```math
\prod_{\text{loops}} \frac{-i\,d^4l}{(2\pi)^4}
```

积分。

对树图，内线动量完全由外线动量确定；对圈图，每个独立圈有一个未定的圈动量。

## 3. 图的整体符号

每张图带一个整体符号

```math
\sigma=\pm1,
```

其中 $`\sigma`$ 是外费米子路径置换的奇偶性。

fermion permutation

左边是恒等置换，$`\sigma=+1`$；右边交换了两条外费米子线，$`\sigma=-1`$。

更一般地，若外费米子路径的置换是 $`P`$，则

```math
\boxed{ \mathcal T_{\text{new}} = (-1)^P \mathcal T_{\text{old}}. }
```

这个符号来自费米子算符的反对易关系，不是来自相互作用。

## 4. 闭合费米子圈

每个闭合费米子圈给

```math
(-1)\times\operatorname{tr}(\cdots).
```

闭合圈来自把 $`\bar\Psi`$ 从左边移到右边，多出的 $`(-1)^{2n+1}=-1`$。

## 5. 奇费米子圈

如果闭合圈含奇数个顶点，称为 **odd-fermion-loop**。

odd fermion loop 

![图 83](./images/fig083.png)

这种图要么本身为零，要么与“箭头反向”的伴随图相消：

```math
\boxed{ \text{odd-fermion-loop} + \text{arrow-reversed companion} = 0. }
```

因此可以直接丢弃所有含奇费米子圈的图。

## 6. 光子外线

- 入射光子：$`\epsilon_\lambda^{\mu*}(\hat k)`$；

- 出射光子：$`\epsilon_\lambda^\mu(\hat k)`$。

## 7. T-矩阵元

```math
\boxed{ \langle \text{final}|\text{initial}\rangle = i(2\pi)^4 \delta^4(p_{\text{in}}-p_{\text{out}}) \mathcal T. }
```

$`\mathcal T`$ 等于所有拓扑不等价、不含真空泡的图之和。

---

## 第二部分：光子外线的 LSZ

## 8. 光子场矩阵元

在 $`R_\xi`$ 规范中，

```math
\langle0|A^\mu(x)|0\rangle=0.
```

单光子态：

```math
|k,\lambda\rangle=a_\lambda^\dagger(\mathbf k)|0\rangle, \qquad k^0=|\mathbf k|.
```

光子场矩阵元：

```math
\boxed{ \langle k,\lambda|A^\mu(x)|0\rangle = \epsilon_\lambda^\mu(\hat k)e^{-ikx}. }
```

## 9. 极化矢量

```math
\epsilon_\lambda^\mu(\hat k) = (0,\vec\epsilon_\lambda(\hat k)), \qquad \vec\epsilon_\lambda(\hat k) = \frac{1}{\sqrt2} (\vec u_1-i\lambda\vec u_2), \qquad \lambda=\pm1.
```

其中 $`\vec u_1,\vec u_2`$ 是与 $`\hat k`$ 垂直的两个实单位矢量。

它们满足

```math
\epsilon_\lambda^{\mu*}\epsilon_{\lambda'\mu} = \delta_{\lambda\lambda'}, \qquad \epsilon_\lambda^\mu k_\mu=0.
```

横向投影：

```math
\boxed{ \sum_{\lambda=\pm} \epsilon_\lambda^{\mu*}(\hat k) \epsilon_\lambda^\nu(\hat k) = g^{\mu\nu} - \frac{k^\mu k^\nu}{k^2}. }
```

## 10. 相互作用理论中的单光子态

单光子态仍然归一化为

```math
\langle k,\lambda|k',\lambda'\rangle = 2|\mathbf k|(2\pi)^3 \delta^3(\mathbf k-\mathbf k') \delta_{\lambda\lambda'}.
```

在相互作用理论中，

```math
\langle k,\lambda| \epsilon_\lambda^{\mu*}(\hat k)A_\mu(x) |0\rangle = e^{-ikx}
```

的系数不一定等于 $`1`$。我们可以重新定义 $`A_\mu(x)`$ 的振幅，使这个系数等于 $`1`$。这就是光子的 **on-shell scheme**。

如果不取 on-shell scheme，这个系数会是一个非平凡的常数，所有光子外线都要乘以它。

## 11. $`\langle0|A_\mu(x)|0\rangle=0`$ 的证明

利用电荷共轭：

```math
U(C)^{-1}A_\mu(x)U(C)=-A_\mu(x).
```

真空非简并，所以 $`U(C)|0\rangle`$ 与 $`|0\rangle`$ 只差一个相位。于是

```math
\langle0|A_\mu(x)|0\rangle = \langle0|U(C)^{-1}A_\mu(x)U(C)|0\rangle = -\langle0|A_\mu(x)|0\rangle.
```

因此

```math
\boxed{ \langle0|A_\mu(x)|0\rangle=0. }
```

## 12. $`e^-e^+\to\gamma\gamma`$ 的 LSZ 公式

初态：

```math
e^-(p_1,s_1)+e^+(p_2,s_2) \longrightarrow \gamma(k_1,\lambda_1)+\gamma(k_2,\lambda_2).
```

LSZ 公式：

```math
\begin{aligned} i\mathcal T\, (2\pi)^4\delta^4(p_1+p_2-k_1-k_2) &= \frac{1}{(2m)(-2m)} \int d^4x_1d^4x_2d^4x_1'd^4x_2'\, e^{ip_1x_1+ip_2x_2-ik_1x_1'-ik_2x_2'}\\ &\quad\times (m^2-\partial_1^2) (m^2-\partial_2^2) (-\partial_1'^2) (-\partial_2'^2)\\ &\quad\times \langle0|T\{ (\epsilon_{\lambda_2}^{\nu*}(k_2)A_\nu(x_2'))^\dagger (\epsilon_{\lambda_1}^{\mu*}(k_1)A_\mu(x_1'))^\dagger \bar\Psi(x_1)u_{s_1}(p_1) \bar v_{s_2}(p_2)\Psi(x_2) \}|0\rangle. \end{aligned}
```

注意：

- 费米子外腿给 $`1/(2m)`$；

- 反粒子外腿给 $`1/(-2m)`$；

- 光子外腿用 $`-\partial^2`$，不是 $`(m^2-\partial^2)`$。

---

## 第三部分：$`e^-e^+\to\gamma\gamma`$ 的树图

## 13. 两张图

![图 84](./images/fig084.png)

两张图的外点 $`p_1,p_2,k_1,k_2`$ 的时空位置完全相同。区别只在内部光子线的连接方式：图 (b) 中两条光子线交叉。只有外点相同，才对应相同的初态和末态，两张图才能相加。

注意反粒子的外线动量标为 $`-p_2`$。这是 $`d`$-型外线的约定；振幅中出现的旋量仍然是 $`\bar v_{s_2}(p_2)`$。

## 14. 振幅

```math
\boxed{ \begin{aligned} \mathcal T &= \epsilon_{\lambda_1\mu}^*(k_1) \epsilon_{\lambda_2\nu}^*(k_2) \bar v_{s_2}(p_2) ieC^\nu \hat S(p_1-k_1) ieC^\mu u_{s_1}(p_1)\\ &\quad+ \epsilon_{\lambda_1\mu}^*(k_1) \epsilon_{\lambda_2\nu}^*(k_2) \bar v_{s_2}(p_2) ieC^\mu \hat S(p_1-k_2) ieC^\nu u_{s_1}(p_1) + O(e^4). \end{aligned} }
```

其中

```math
\hat S(q) = \frac{m-i\not q}{q^2+m^2-i\epsilon}.
```

## 15. 截面中的自旋求和

对未极化初态和末态：

```math
\overline{|\mathcal T|^2} = \frac14 \sum_{s_1,s_2} \sum_{\lambda_1,\lambda_2} |\mathcal T|^2.
```

费米子自旋求和：

```math
\sum_s u_s(p)\bar u_s(p)=m-i\not p, \qquad \sum_s v_s(p)\bar v_s(p)=-(m+i\not p).
```

光子极化求和：

```math
\sum_{\lambda=\pm} \epsilon_\lambda^{\mu*}\epsilon_\lambda^\nu = g^{\mu\nu} - \frac{k^\mu k^\nu}{k^2}.
```

代入后可以得到用 trace 表示的截面。由于这里只做树图，具体 trace 的计算留到下一讲。

---

## 第四部分：外费米子置换与闭合圈

## 16. 外费米子置换

若外费米子的动量集合不变，只交换外费米子的排列，则图多一个符号

```math
(-1)^P,
```

其中 $`P`$ 是置换的奇偶性。

fermion permutation 

![图 85](./images/fig085.png)

例如：

- 两条外费米子线不交叉：$`\sigma=+1`$；

- 两条外费米子线交叉一次：$`\sigma=-1`$。

## 17. 闭合费米子圈

每个闭合费米子圈给

```math
(-1)\operatorname{tr}(\cdots).
```

如果闭合圈含奇数个顶点，称为 odd-fermion-loop。它不是“每个图各自为零”，而是与“箭头反向”的伴随图大小相等、符号相反：

```math
X+(-X)=0.
```

因此可以直接丢弃所有含奇费米子圈的图。

odd fermion loop 

![图 86](./images/fig086.png)

**为什么奇圈反向会多一个负号，而偶圈不会？**

设圈有 $`n`$ 个顶点，记

```math
X=\operatorname{tr}\left[ C^{\mu_1}(m-i\not p_1) C^{\mu_2}(m-i\not p_2) \cdots C^{\mu_n}(m-i\not p_n) \right].
```

把箭头反向，等价于把 $`i\not p_j\to -i\not p_j`$，并把矩阵乘积的顺序反过来：

```math
Y=\operatorname{tr}\left[ C^{\mu_n}(m+i\not p_n) \cdots C^{\mu_2}(m+i\not p_2) C^{\mu_1}(m+i\not p_1) \right].
```

利用

```math
(m+i\not p)^T = C^0(-m+i\not p)C^0, \qquad (C^\mu)^T = C^0C^\mu C^0,
```

以及 trace 的循环性，可以得到

```math
\boxed{ Y=(-1)^n X. }
```

因此：

- $`n`$ 为奇数：$`Y=-X`$，两者相加为零；

- $`n`$ 为偶数：$`Y=+X`$，两者相加为 $`2X`$，不会相消。

这就是“奇费米子圈可以丢弃，偶费米子圈不能丢弃”的原因。

## 18. $`\langle0|A_\mu|0\rangle`$ 的单圈图

single-photon tadpole 

![图 87](./images/fig087.png)

这个图只有**一条外光子线**，是一个单圈 tadpole，不是光子自能。它也是奇费米子圈，因此为零。计算也验证：

```math
\langle0|A_\mu(x)|0\rangle \propto \int d^4y\,\Delta_{\mu\nu}(x-y) \operatorname{tr}\left[C^\nu S(y-y)\right].
```

费米子传播子

```math
S(y-y) = \int\frac{-i d^4q}{(2\pi)^4} \frac{m-i\not q}{q^2+m^2-i\epsilon}.
```

其 trace 是

```math
\operatorname{tr}\left[C^\nu(m-i\not q)\right] = -4i q^\nu.
```

于是

```math
\langle0|A_\mu(x)|0\rangle \propto \int\frac{d^4q}{(2\pi)^4} \frac{-4i q^\nu}{q^2+m^2} \int d^4y\,\Delta_{\mu\nu}(x-y).
```

被积函数含 $`q^\nu`$，在 $`q\to -q`$ 下变号，因此这个积分严格为零：

```math
\boxed{ \langle0|A_\mu(x)|0\rangle=0. }
```

这与电荷共轭对称性一致。

---

## 第五部分：光子自能

## 19. 单圈光子自能

![图 88](./images/fig088.png)

注意：图中的圆圈是**费米子圈**，不是 $`\Pi^{\mu\nu}`$。$`\Pi^{\mu\nu}(k)`$ 是整张 1PI 图（去掉外腿）的振幅。

```math
\boxed{ \Pi^{\mu\nu}(k) = (-1) \int\frac{-i\,d^4l}{(2\pi)^4} \operatorname{tr} \left[ i\hat S(l+k) ieC^\mu i\hat S(l) ieC^\nu \right] + O(e^4). }
```

前面的 $`(-1)`$ 来自闭合费米子圈。外光子动量 $`k`$ 从左边流入、右边流出；圈动量是 $`l`$ 和 $`l+k`$。

这张图只是 $`\Pi^{\mu\nu}`$ 的 $`O(e^2)`$ 贡献，完整自能还要加 $`O(e^4)`$：

```math
\Pi^{\mu\nu}(k) = \Pi^{\mu\nu}_{1\text{-loop}}(k) + O(e^4).
```

**为什么没有 **$`e^3`$** 项？**

$`e^3`$ 项来自三个顶点，也就是三个 $`A`$ 场。三个 $`A`$ 的真空期待值为零：

```math
\langle0|T\{A_{\mu_1}A_{\mu_2}A_{\mu_3}\}|0\rangle=0.
```

因此奇数个顶点的项不能把所有 $`A`$ 都收缩掉，贡献为零。

**为什么 **$`e^2`$** 项没有额外的 **$`1/2!`$**？**

微扰展开给出

```math
\frac{1}{2!}(ie)^2 \int d^4y_1d^4y_2\, A(y_1)A(y_2)\cdots.
```

两个 $`A`$ 可以有两种方式与两条外光子线收缩，给出因子 $`2`$。这个 $`2`$ 正好抵消 $`1/2!`$：

```math
2\times\frac{1}{2!}=1.
```

两种收缩方式给出的是**拓扑相同**的图，所以最后只算一次，不带 $`1/2`$。

## 20. Dyson 级数

![图 89](./images/fig089.png)

精确光子传播子：

```math
\hat\Delta_{\mu\nu}(k) = \hat\Delta^{(0)}_{\mu\nu}(k) + \hat\Delta^{(0)}_{\mu\rho}(k) \Pi^{\rho\sigma}(k) \hat\Delta^{(0)}_{\sigma\nu}(k) +\cdots
```

这是几何级数。

## 21. Ward 恒等式

电磁流守恒给出

```math
\boxed{ k_\mu\Pi^{\mu\nu}(k) = k_\nu\Pi^{\mu\nu}(k) = 0. }
```

这是 Ward–Takahashi 恒等式。

因此 $`\Pi^{\mu\nu}`$ 必须具有横向张量结构。由 Lorentz 不变性，

```math
\Pi^{\mu\nu}(k) = f_1(k)g^{\mu\nu} + f_2(k)k^\mu k^\nu,
```

且 $`f_1,f_2`$ 只依赖 $`k^2`$。写成

```math
\Pi^{\mu\nu}(k) = g_1(k^2)g^{\mu\nu} - g_2(k^2)k^\mu k^\nu.
```

代入 Ward 恒等式：

```math
g_1(k^2)k^\nu - g_2(k^2)k^2k^\nu = 0,
```

所以

```math
g_1(k^2)=k^2g_2(k^2).
```

于是

```math
\boxed{ \Pi^{\mu\nu}(k) = \Pi(k^2) (k^2g^{\mu\nu}-k^\mu k^\nu). }
```

## 22. 重求和后的光子传播子

定义横向投影算符

```math
P_{\mu\nu}(k) = g_{\mu\nu} - \frac{k_\mu k_\nu}{k^2}.
```

重求和后：

```math
\boxed{ \hat\Delta_{\mu\nu}(k) = \frac{P_{\mu\nu}(k)} {k^2[1-\Pi(k^2)]-i\epsilon} + \frac{\xi k_\mu k_\nu}{k^2(k^2-i\epsilon)}. }
```

含 $`\xi`$ 的项是纯规范项，物理振幅不依赖 $`\xi`$。

在 on-shell scheme 中，要求光子在 $`k^2=0`$ 的留数与自由传播子一致：

```math
\frac{P_{\mu\nu}(k)}{1-\Pi(0)} = P_{\mu\nu}(k) \quad\Longrightarrow\quad \Pi(0)=0.
```

---

## 第六部分：真空极化的积分

### 22.1 为什么只有三类 UV 发散图

QED 中只有三类基本的 UV 发散图：

1. 光子自能；

2. 费米子自能；

3. 含两条费米线和一条光子线的三点顶点。

它们分别对应拉氏量中的场强重整化、质量重整化和电荷重整化。所有 UV 发散都可以被这三类抵消，因此 QED 是可重整化的，只需要两个物理输入：电子电荷 $`e`$ 和电子质量 $`m`$。

费米子自能的重整化条件，在 on-shell scheme 中写成

```math
\Sigma(\not p=im)=0, \qquad \Sigma'(\not p=im)=0.
```

第一条要求物理质量等于 $`m`$，第二条要求传播子在壳留数为 $`1`$。

## 23. 单圈图

![图 90](./images/fig090.png)

图中两侧光子动量均为 (k)：左侧流入、右侧流出，与单圈光子自能图一致。

## 24. 积分表示

```math
\Pi^{\mu\nu}(k) = (-1) \int\frac{-i\,d^4l}{(2\pi)^4} \operatorname{tr} \left[ \hat S(l+k) ieC^\mu \hat S(l) ieC^\nu \right] + O(e^4).
```

代入

```math
\hat S(q)=\frac{m-i\not q}{q^2+m^2-i\epsilon},
```

得到

```math
\Pi^{\mu\nu}(k) = \frac{e^2}{(2\pi)^4} \int(-i d^4l) \operatorname{tr} \left[ \frac{m-i(\not l+\not k)}{(l+k)^2+m^2} C^\mu \frac{m-i\not l}{l^2+m^2} C^\nu \right] + O(e^4).
```

## 25. Wick 转动

**Wick 转动：**$`k^4=ik^0`$**，**$`l^4=il^0`$**。**

Wick rotation 

![图 91](./images/fig091.png)

令

```math
k^4=ik^0, \qquad l^4=il^0, \qquad C^4=iC^0.
```

在欧氏空间中，

```math
\not l = l^1C^1+l^2C^2+l^3C^3+l^4C^4.
```

并且

```math
\frac12\{C^i,C^j\}=\delta^{ij}, \qquad \operatorname{tr}(C^iC^j)=4\delta^{ij}, \qquad 1\le i,j\le4.
```

## 26. Feynman 参数化

完成 Wick 转动后，

```math
\Pi^{ij}(k) = \frac{e^2}{(2\pi)^4} \int d^4l_E\, \operatorname{tr} \left[ \frac{m-i(\not l+\not k)}{(l+k)^2+m^2} C^i \frac{m-i\not l}{l^2+m^2} C^j \right].
```

用 Feynman 参数化：

```math
\frac{1}{A B} = \int_0^1 dx\, \frac{1}{[xA+(1-x)B]^2}.
```

最后得到

```math
\Pi^{\mu\nu}(k) = (k^2g^{\mu\nu}-k^\mu k^\nu)\Pi(k^2).
```

标量函数 $`\Pi(k^2)`$ 是一个含费米子质量 $`m`$ 的圈积分，需要通过维数正规化计算。

---

## 第七部分：小结

1. 光子外线的 LSZ 用 $`-\partial^2`$，极化矢量满足 $`k_\mu\epsilon_\lambda^\mu=0`$；

2. 光子横向投影

```math
\sum_\lambda\epsilon_\lambda^{\mu*}\epsilon_\lambda^\nu = g^{\mu\nu}-\frac{k^\mu k^\nu}{k^2};
```

3. $`e^-e^+\to\gamma\gamma`$ 的树图由 $`t`$-channel 和 $`u`$-channel 组成，反粒子外线标 $`-p_2`$；

4. 外费米子置换给 $`(-1)^P`$，闭合费米子圈给 $`(-1)\operatorname{tr}`$；

5. 奇费米子圈为零或相消；

6. 光子自能满足 Ward 恒等式

```math
k_\mu\Pi^{\mu\nu}=0,
```

7. 因此具有横向张量结构；

8. 重求和后的光子传播子

```math
\hat\Delta_{\mu\nu}(k) = \frac{P_{\mu\nu}(k)} {k^2[1-\Pi(k^2)]-i\epsilon} + \frac{\xi k_\mu k_\nu}{k^2(k^2-i\epsilon)}.
```

---

## 参考

- 檀时钠：《QFT 笔记》第 105–109 页。

- 2026-12-14 课堂手写笔记。
