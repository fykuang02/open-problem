# B5 命题 R 的独立核查

2026-12-30，北京时间 04:00 后。审查对象为 [原始命题 R](REFEREE.md) 第 4 节及其所依赖的本目录各证明，另核对 [Bai 固定版本](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md) §§3、5 的假设和证明公式。

**结论。** 在下文的 (C) 下，原稿的阈值投影结论和固定探针的估计
$$
 \left\|E_D([\lambda,\lambda+\varepsilon])P_{--}|X\rangle
          -\langle e|X\rangle e\right\|^2
 \le C_X\varepsilon \log^8(2/\varepsilon)
$$
通过本次核查。未发现必须改变幂次或缩小探针范围的反例。下文给出需要在合稿中保留的细节。该估计允许 $\lambda$ 上方有任意近的谱。常数依赖固定探针，不能取全空间单位球上的上确界。

## 1. 对照原始题意和假设

[PC-90691 原题](https://github.com/OpenRSI-Foundation/physics-commons/issues/4790) 要求证明标度极限的存在和酉性，并将所有局部可观测量产生的非零标量原初场在两个内禀扇区分别准确计数，范围 $0<\Delta<3$，每个计数都横跨两类空间宇称。(C) 来自 [Bai §5.1](https://raw.githubusercontent.com/wwwbxy123/physics-commons-solutions/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md)，属于该稿的数学前提。新结果仍然依赖它，只在自旋生成的径向空间内作出结论。

* (C1) 要求同一组正数列 $r_k\to\infty$、$b_k>0$，对每个 $n\ge1$、每个有限的互异点列 $X$ 及任意格点列 $z^{(k)}_i/r_k\to x_i$，乘 $b_k^n$ 的极限均为 $S_n(X)$。各 $S_n$ 在相应无碰撞构型空间连续，$S_0=1$。这推出紧集上的一致逼近。若一致性失败，抽出收敛的坏子列，其余指标用任一趋于同一极限的取整构型补齐即矛盾。
* (C2) 指定共同常数 $c>0,\Delta>0$，两点为 $c|x-y|^{-2\Delta}$。
* (C3) 对完整 Möbius 群及所有像点有限的构型，令 $\ell_g(x)=|\det Dg(x)|^{1/3}$。原式为 $S_n(X)=\prod_i\ell_g(x_i)^\Delta S_n(gX)$，包括空间反射和径向反演。因此后者的权为 $|x|^{-p}$，其中 $p=2\Delta$。

[README](README.md) 中的文字与这些要求相符。不能将 (C1) 弱化为每个点列仅一种取整下的逐点收敛。无需指定收敛速度。命题 R 没有使用 Bai 的 (M)，也未用其余预印本中的完整场论构造。

## 2. 原稿的理论链

**格点和 Wick 分支。** 在 [Bubble](bubble.md) 的预测器变分中，残余系数可以有负值，故所需外场比较必须允许任意符号。最优预测系数为正的点满足 $h_i=0$，在带罚项的极大点必孤立。剩余非负性随后排除全部正可变边权。平面预测用 $P_R=\sum_{j\le R,\ {\rm dyadic}}\chi_j/j+1$ 和 $\chi_l/\chi_R\le C(l/R)^2$，两个上界分别给 $2^{-j}$ 和 $\chi_R/(RP_R)$。取近极小尺度后回传到任意二进尺度的方向正确。有限体积 (5) 先截断 $T$ 并补上边界再估计预测器，取极限的次序避开了需对移动标记分量作弱收敛的问题。(6) 中三种单流外配对分别按含标记一的分量中只有哪两个标签计数，重复标签不会产生重叠计数。混合真空未命中概率 $b$ 满足 $b^2\le1-q_V$，故 $q_V\le2(1-b)$。由此得到四阶累积量上界和非 Wick 时 (L)。投影常数对固定 $\delta$ 最终一致足够，不要求同时控制随 $k$ 变化的 $\delta$。

Wick 分支建议在 Bubble §5 最后一段也直接写双负号情形，与 README 统一。奇粒子数 $m$、总导数次数 $k$ 的 Fock 分量有维数 $m\Delta+k$，两个指定坐标均须出现奇数次，故 $k\ge2$。在 $[\lambda,\lambda+1/8]$ 内仅 $m=1,k=2$ 可能，因为 $\Delta\ge1/2$。相应分量只有混合二阶导数。因此 R 在此分支精确成立。只检查三负号会漏掉轴矢量。

**碰撞和谱。** [Collision](collision.md) 的四颜色分配中，固定总图上的四腿权和按颜色重排保持不变，未要求每项的两个观测集相同。两次访问恒等式的非正修正为 $-G_{ij}\mathbb E[(G_{uv}-G')^2]$。近壳同尺度积分仅用 $2p<3$，异壳的相对残差在 $N^2$ 个有序壳对上合计 $O(N)$。对于 R 中外点 $\iota y$，每条紧邻中心的长边乘 $|y|^{-p}$ 后为 $c(1-2y\cdot u+|y|^2|u|^2)^{-p/2}$。其在 $|u|\le1/4$ 上的正下界、上界和一阶导数界都与 $0<|y|\le\rho<1$ 一致。两外点间并无边出现在该误差估计内。对任意固定的四个互异点先取标度极限，随后使用上述统一的连续估计即可。无需对任意接近的外点事先假设格点收敛速度。

[Spectrum](spectrum.md) §1 中 $--$ 的奇扇区下界在 Bai 的一般表述为 $\min(\Delta+2,3)$。后续非 Wick 分支已由 (L) 保证 $\Delta<3/4$，故这里写 $\lambda=\Delta+2$ 可用。两点投影对中点的平移导数消失用的是 Bai (5.6) 对 $J$ 与 $J-1$ 的移位公式。投影 $p$ 原子从两点传到一般偶列表，需保留固定全图归一化并在第一次放宽限制后仍使保留的 $cd$ 分量避开 $I$。第二次暴露才可对补域中 $I$ 的 Wick 配对保留另一个交叉对。奇扇区底部重数用反对称双副本，未假设谱离散。四点光滑性用 $r/a^2<1$ 的局部几何衰减和 $d\ge\ell$，在共线处使用 $(\operatorname{Im}z)^2$ 与 $\operatorname{Re}z$，没有选择有符号角度的奇异性。

**径向插入和相位。** [Radial](radial.md) 的时零乘法对球面线性场的有界函数成立。由两侧逼近和反演不变性得到商空间收缩，再对有序半径逐个共轭即可。体积重叠须先作角向平滑，同半径两个乘积单独存在后再对半径积分。移位的四点奇性按配对边积掉，近对角线两项用 $2p<3$ 控制。无须假设一般球面重叠或一般有界环带乘法算子存在。[Fourfold](fourfold.md) 的真实几何在第 4 节另作有限精确检验。[Threshold](threshold.md) 中两种替换误差为 $O(t^{12}/\theta)$ 及 $O(\theta t^{-2\lambda})$，$t=\theta^{1/8}$ 时均趋零。由此得到 $4^\lambda\langle e,L_{\sin(\theta Z)}e\rangle$ 的非零线性项，不必假设另一个端点态存在。

## 3. 命题 R 的各个定量环节

1. **(R2)–(R4)。** 对剩余 $j$ 个跨侧标签，跨配对数 $j!$ 被 $2^j d_j^2$ 控制，其中 $d_j$ 是单侧补至最多剩一点的配对数。标识哪些边来自补全的代价至多指数级。径向 Wick 上界和中心化协方差估计都可用 $C^mW_*(X)$。中心化偶列表以 $s=e^{-1/\varepsilon}$ 作谱截断后得 $O(\sqrt\varepsilon)$。在楔积中另取 $|y|=(1+\rho)/2$，单自旋状态在 $(\Delta,\Delta+\varepsilon]$ 上为零，在 $\{\Delta\}$ 上为 $\sigma$。按第一因子落在前一段、第二因子落在后一单点投影，范数至少为 $s^{(2\Delta+\varepsilon)/2}\|\sigma\|$ 乘待估范数，与上界中的 $s^{p/2}$ 正确相消。
2. **(R5)–(R6)。** Bai (5.9) 在同一方向时反对称生成元项为零。对 $d<1$，$E(J-1)$ 消失。若 $E(J)P_i$ 的有界移位估计已在前一区间成立，则用 (5.6) 对偶得到 $E(J-1)K_i$ 的估计，随后递推。对实单位方向作 $j$ 次迭代可取乘积 $2^{j/2}\prod_{\ell=1}^j(d+\ell)$，在所需固定的 $d$ 下被 $C_0^j j!$ 控制。局部特殊共形变换作用于光滑代表元并保持支集在穿孔球内。实中心二阶 Bernstein 代价为 $O(N^2)$，不需要用端点 Markov 的 $O(N^4)$。两次 (5.7) 的负系数离零的距离至少由 $1-\Delta-\varepsilon>1/8$ 控制。旋转平均只取固定角动量的有限矩阵元，绕过了未有先验定义的点向量导数。$K_i$ 必须先作用于光滑域。
3. **(R7)。** 幂级数中第 $N$ 项有 $2N+1$ 个标签。部分匹配补全及删边给数量上界 $2^{2N+1}(2N+1)!!\le C^{N+1}N!$。先对任意固定微小位移估计，配对图每个体积变量度至多二，首点与环带分离，自环边也分离。其余边的积分算子都是 Hilbert–Schmidt，范数因 $2p<3$ 有统一界。角向滤波构造只用来提供有界算子，这里的幂级数可另用普通空间卷积作 $L^2$ 逼近。$\|Z_\delta^N\|_4\le C^N N!$ 保证小固定 $\theta$ 的级数收敛，先去除重叠平滑再去除首点平滑是对的。最后对 $z$ 的二阶导数另费 $\log^2$，所以 $S e$ 的尾界带 $\log^4$。
4. **(R8)–(R11)。** 低于 3 的 $2^-$ 由 (5.7) 排除，因为 $K_i$ 落入 $1^+,2^+,3^+$ 后在低于 2 处无谱。低于 3 的 $2^+$ 双负号投影已在 $G$ 内。对 $Q$ 的低谱部分，$g_*$ 固定赝标量和第三轴的轴矢量分量，所以 $PSP=0$。这一步在全空间先作旋转，未用 $g_*$ 保持双负号的错误命题。$K_\pm$ 保持的是未压到端点的正锥。对锥内向量 $v$，$\|Gv\|^2\ge\|v\|^2/4$ 给 $\|Qv\|\le\sqrt3\|Gv\|$。有序展开中两次 $S$ 之间的 $P$ 部分消失，仅余 $b^{k-j-1}$。该项归一化总和为 $O(1/n)$。在 $e$ 上纯标量部分为 $(1-a^2)e/n$。即使 $S$ 非自伴、$w$ 含任意非零高谱部分，其余项也由 $\sum_{i<n}h_4(i)\le C n h_4(n)$ 控制。取 $n=\lfloor1/\varepsilon\rfloor$ 时 $4^{-3n\varepsilon}\ge4^{-3}$，平方后正得 $\varepsilon\log^8(2/\varepsilon)$。
5. **恢复点列。** 对撞轨或落在反射平面上的点列不能仅用稠密性传递常数。三个一般位置旋转后轴的第三方向向量构成一组基，固定三维逆矩阵与重数空间的恒等算子张量积仍有界。这追回完整 $1^+$ 分量，$0^-$ 由旋转不变性直接追回。其余 $2^+$ 由 (R5) 控制，端点已经识别。令 $s=\log(1/t)$，按谱偏移 $[0,1/s]$ 和 $(2^j/s,2^{j+1}/s]$ 求和，后一段有 $e^{-2^j}$ 吸收增长，得到所陈述的径向推论。

## 4. 两组独立的精确检验

以下两段均使用标准 Python，可分别运行。第一段在四个变量各自平方为零的商环中直接计算 **未删去交叉项** 的实际几何。变量依次为 $z_1,z_2,w_1,w_2$。采用平方零是为抽出各出现一次的混合导数。特别保留 $z\cdot w$。将 $n=(1,0,0)$ 换成 $(3/5,4/5,0)$，单个谱分量除去 $c^2(r_0/a_0^2)^d$ 后，预测的差为 Fourfold (3) 右侧乘 $72/625$。该检验包含若干超出物理扇区的代数测试参数，所有运算在 $\mathbb Q(\sqrt2)$ 中。30 组均一致。

~~~python
from fractions import Fraction as F
from math import factorial
from itertools import product
# Scalars in Q(sqrt 2), four square-zero variables as bit masks
def lift(a): return tuple(map(F,a)) if isinstance(a,tuple) else (F(a),F(0))
def add(a,b):
    x,y=lift(a);u,v=lift(b)
    return x+u,y+v
def mul(a,b):
    x,y=lift(a);u,v=lift(b)
    return x*u+2*y*v,x*v+y*u
def inv(a):
    x,y=lift(a);d=x*x-2*y*y
    return x/d,-y/d
class P(dict):
    def __init__(self,x):
        super().__init__(x if isinstance(x,dict) else {0:lift(x)})
    def __add__(self,x):
        d=P(self)
        for k,v in P(x).items(): d[k]=add(v,d.get(k,0))
        return d
    __radd__=__add__
    def __mul__(self,x):
        d=P({})
        for i,a in self.items():
            for j,b in P(x).items():
                if not i&j: d[i|j]=add(d.get(i|j,0),mul(a,b))
        return d
    __rmul__=__mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,x): return self+-P(x)
    def __rsub__(self,x): return P(x)+-self
    def unit_power(self,a):
        if self[0]!=lift(1): raise ValueError(self)
        h=P(1); t=P(1)
        for j in range(4):
            t=t*(self-1)*F(a-j,j+1); h=h+t
        return h
z,x,w,y=[P({1<<i:lift(1)}) for i in range(4)]
def geometry(a,b):
    # No simplification of the angular degree. Cross-pair terms remain.
    V=(1-2*(a*z+b*x))*(1+2*(a*w+b*y))
    W=(1+2*(a*z+b*x))*(1-2*(a*w+b*y))
    U=1-2*(z*w+x*y)
    h=F(1,2)
    S=2*U.unit_power(h)+W.unit_power(h)
    den=S+P((0,2))*((S*S-V)*F(1,8)).unit_power(h)
    rn=V.unit_power(h)*(den*P(inv((3,2)))).unit_power(-1)
    C=(2*U.unit_power(h)-W.unit_power(h))*V.unit_power(-h)
    # radial prefactor (r0/a0^2)^d suppressed identically in both samples
    return V,rn,C
def response(G,p,d,l):
    V,r,C=G
    A=P(1); B=C
    for k in range(l): A,B=B,((2*k+3)*C*B-(k+1)*A)*F(1,k+2)
    return (V.unit_power(-p/2)*r.unit_power(d)*A)[15]
g0=geometry(F(1),F(0)); g1=geometry(F(3,5),F(4,5))
cnt=0
for p,l,d0 in product((F(1),F(11,10),F(7,5)),range(5),(F(0),F(5,2))):
    d=l+d0
    a,b=response(g0,p,d,l),response(g1,p,d,l)
    s=P((-p,d))
    L=l*(l+1)
    t=s*s-s+p-L
    expected=((2*t*t+L*L+4*(2*p-1)*L)*F(72,625))[0]
    if add(b,mul(-1,a))!=expected:raise ArithmeticError((p,l,d,a,b,expected))
    cnt+=1
print("full geometry cases",cnt)
~~~

第二段把 $A_n$ 视为 $[(T+S)e^z/2+(T-S)e^{-z}/2]^n$ 在原点的零至二阶导数组合，以矩阵乘法递推后，和 (R10) 每个插入位置逐项求和对比。$G$ 块取 $Se$ 有非零正交分量的例子，$Q$ 块取 $PSP=0$、$S$ 非自伴的例子。分母、插入次序、两个边界因子及两个分块的有限上界均核对，24 组通过。有限例无法证明一般谱测度估计。

~~~python
from fractions import Fraction as F
def add(A,B): return tuple(x+y for x,y in zip(A,B))
def scale(a,A): return tuple(a*x for x in A)
def mul(A,B):
    a,b,c,d=A;e,f,g,h=B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h
def M(a,b,c,d): return tuple(F(x) for x in (a,b,c,d))
I=M(1,0,0,1);Z=M(0,0,0,0)
def pw(T,n): return M(T[0]**n,0,0,T[3]**n)
def filter(S,T,n,a):
    # Keep coefficients through degree 2 in ((T+S)e^z/2+(T-S)e^-z/2)^n
    # Entries B and C are derivatives at zero.
    A,B,C=I,Z,Z
    for i in range(n):
        A,B,C=mul(T,A),add(mul(S,A),mul(T,B)),add(mul(T,add(A,C)),scale(2,mul(S,B)))
    D=add(add(scale(a*a,A),scale(-2*a/n,B)),scale(F(1,n*n),C))
    return mul(mul(pw(T,n),D),pw(T,n))
def expanded(S,T,n,a):
    A=scale(a*a+F(1,n),pw(T,n))
    V=[pw(T,k) for k in range(n+1)]
    for k in range(n):
        A=add(A,scale(-2*a/n,mul(mul(V[n-k-1],S),V[k])))
        for j in range(k):
            A=add(A,scale(F(2,n*n),mul(mul(mul(mul(V[n-k-1],S),V[k-j-1]),S),V[j])))
    return mul(mul(V[n],A),V[n])
a=F(-1,3)
tests=0
for L in (2,3,4,6):
    r=F(L*L-1,L*L)
    for n in (1,L,L*L):
        for T,S in [(M(1,0,0,r),M(a,F(1,7),F(1,5*L),F(1,8))),
                    (M(r,0,0,F(1,2)),M(0,F(1,4),F(-1,3),F(1,6)))]:
            V=filter(S,T,n,a)
            if V!=expanded(S,T,n,a): raise ArithmeticError("ordered expansion")
            if S[0]==0:
                E=add(V,scale(-a*a,pw(T,3*n)))
                if max(map(abs,E))*n>2:raise ArithmeticError("Q estimate")
            else:
                if n*(V[0]**2+V[2]**2)>4:raise ArithmeticError("e estimate")
            tests+=1
print("ordered operator cases",tests)
~~~
