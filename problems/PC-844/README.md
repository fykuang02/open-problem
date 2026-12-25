# The localization class of every Hertzian dimer wave

**PC-844 · partial result on the localization condition.** [Krutikov #731](https://github.com/OpenRSI-Foundation/physics-commons/issues/731) already gives an existence certificate, including upper tail bounds for that witness. [Review #1991](https://github.com/OpenRSI-Foundation/physics-commons/issues/1991) refines its enclosures. Here I prove a necessary two-sided tail law for **every** nonconstant solution of the profile system satisfying only the stated vanishing limits. In particular these limits already force finite energy. No profile symmetry, unimodality, sign assumption on the overlaps, a priori energy estimate or specific mass window is needed. This result does not certify another mass.

Use the unit speed and masses $m_0=1$, $m_1=\eta\in(0,1)$ of the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/88). With indices modulo two set
$$
 p=3/2,\quad v_j=-Q'_j,\quad
 D_j(x)=Q_j(x)-Q_{1-j}(x+1),\quad
 F_j=(D_j)_+^p,\quad B=(D_0)_++(D_1)_+ .
$$
There are constants $c,C>0$ and a finite $L>0$, possibly solution dependent, such that for $\sigma=\pm1$ and all large $x$,
$$
 e^{-C p^x}\ \le \int_0^L B(\sigma(x+t))\,dt
 \le\int_0^\infty B(\sigma(x+t))\,dt\le e^{-c p^x}.          \tag{1}
$$
The velocities, signed overlaps and deviations of $Q_j$ from their respective end limits have the same type of upper bound. In particular the slope of the double logarithm of the inverse integrated compression is exactly $\log(3/2)$ when divided by distance. Compression cannot terminate on either side. The lower bound is a window statement and does not require individual bond positivity.

## 1. Two exact local currents

Assign the forward bond to each site, and write
$$
 e(x)=\sum_{j=0}^1\left(\frac{m_j}2v_j^2+\frac{(D_j)_+^{p+1}}{p+1}\right),
 \quad J(x)=\sum_jF_j(x)v_{1-j}(x+1).
$$
The derivative of the bond term is $F_j(-v_j(x)+v_{1-j}(x+1))$. Adding the kinetic derivative using $m_jv'_j=F_j(x)-F_{1-j}(x-1)$ gives $e'=J(x)-J(x-1)$. Likewise $P=\sum m_jv_j$ has derivative $F(x)-F(x-1)$ with $F=F_0+F_1$. The limits at infinity kill both integration constants. Thus
$$
 e(x)=\int_{x-1}^{x} J(t)\,dt,\qquad
 P(x)=\int_{x-1}^{x} F(t)\,dt.                                 \tag{2}
$$
These are finite-interval identities. No primitive extending to infinity is needed.

Put $H(x)=\sup_{y\ge x} e(y)$. On each integration interval in (2), forces are bounded by a constant times $H(x-1)^{p/(p+1)}$ and the shifted velocities by a constant times $H(x-1)^{1/2}$. Hence
$$
 H(x)\le C_1 H(x-1)^{11/10}.
$$
Since $H(x)\to0$, iteration gives decay faster than every exponential, by taking $C_1^{10}H(x_0)<1$ first. The signed overlaps are also bounded in modulus by $B$ evaluated nonlocally as follows. Integrate
$$
 D_j''(x)=F_{1-j}(x-1)/m_j+F_{1-j}(x+1)/m_{1-j}
               -(1/m_j+1/m_{1-j})F_j(x)
$$
twice from $+\infty$. This is legitimate by the preceding force bound and $D_j,D'_j\to0$.

## 2. The sharp upper base

Let $U(x)=\sup_{y\ge x} e^{y-x}B(y)$, finite and tending to zero by Section 1. For $y\ge x+1$,
$$
 |D_j(y)|\le C_2 U(x)^p e^{-p(y-1-x)}
                    \int_0^\infty t e^{-pt}\,dt .
$$
In particular $U(x+1)\le C_3 U(x)^p$. Iteration after a fixed starting point gives $U(x)\le e^{-c_1p^x}$ at all large real $x$. This gives the integrated upper bound and its signed counterpart. Integrating the acceleration once and twice gives the velocity and displacement estimates. At each end the limits of the two profiles agree because the overlaps vanish.

## 3. A positive lower recursion despite signed strains

An unweighted sum of the two overlap equations does not give the monatomic triangle identity at unequal masses. Instead, integrate the second current in (2) over two steps:
$$
\begin{aligned}
 B(y)+B(y+1)
 &\ge D_0(y)+D_1(y+1)+\eta(D_1(y)+D_0(y+1))\\
 &=\int_y^{y+2}P(t)\,dt
 =\int_{-1}^{2} W(a)F(y+a)\,da ,
\end{aligned}
$$
where $W(a)=|[0,2]\cap[a,a+1]|$ and $F\ge2^{1-p}B^p$.

Write $M(x)=\int_0^\infty e^{-t}B(x+t)\,dt$. For $0<\delta\le1/2$, integrate the last inequality at $y=x+t$ against $e^{-t}dt$ for $t\ge0$. The left side is at most $(1+e)M(x)$, where here $e$ is Euler's number. Restrict the right side to $-1+\delta/2\le a\le-1+\delta$, on which $W\ge\delta/2$. In its inner integral set $v=t+a+1-\delta$ and retain $v\ge0$. Then $e^{-t}\ge e^{-1}e^{-v}$. Jensen's inequality yields
$$
 M(x)\ \ge\ c_2\delta^2 M(x-1+\delta)^p,\qquad
 c_2=\frac{2^{1-p}}{4e(1+e)}.                                \tag{3}
$$
If $B$ vanished identically the accelerations would vanish, leaving only constant solutions by the limits. Thus $M$ is initially positive somewhere, and by (3) at arbitrarily large points. Its definition implies positivity everywhere.

Take $\delta_j=2^{-j-2}$ and $x_{j+1}=x_j+1-\delta_j$, starting far enough out that $M<1$. Then $x_j=x_0+j+O(1)$. Dividing the logarithmic inequality (3) by $p^{j+1}$ shows
$$
 \frac{-\log M(x_j)}{p^j}
 \le -\log M(x_0)+\sum_{i\ge0}\frac{-\log c_2+(2i+4)\log2}{p^{i+1}}<\infty .
$$
Between points use $M(x)\ge e^{x-x_{j+1}}M(x_{j+1})$ for $x\le x_{j+1}$. This proves $M(x)\ge e^{-C_4p^x}$. Pick $L$ so $c_1p^L>C_4+1$. The part after $L$ is negligible by Section 2, giving the lower bound in (1) with a slightly larger $C$.

For the left side apply the argument to $\widehat Q_j(x)=-Q_j(-x)$, also a solution. Its overlaps are $D_{1-j}(-x-1)$, so the one-unit translation only changes constants. The mechanical energy series in the question now converges uniformly on bounded time intervals. The current identity or telescoping the differentiated series makes it constant. Zero energy would imply vanishing forces and velocities at all times and hence constant profiles.

## 4. An offset required of the force profiles

Integrating the two acceleration equations gives $\int F_0=\int F_1=I>0$. The first moment of $D_0''$ vanishes by the tail bounds. With $c_j=\int x F_j(x)\,dx/I$, this reads
$$
 (c_1+1)+(c_1-1)/\eta-(1+1/\eta)c_0=0,\qquad
 c_1-c_0=(1-\eta)/(1+\eta).
$$
Thus a common-centered ansatz for the two force profiles in the stated site coordinates cannot be exact for unequal masses.

This moment constraint agrees with the mass recovery in the second certificate of [#731](https://github.com/OpenRSI-Foundation/physics-commons/issues/731). The two-sided tail bounds above justify taking these moments for arbitrary profiles under the vanishing limits alone.

For related settings see the [review of granular chains](https://www.math.ucla.edu/~mason/papers/granular-crystal-review-published.pdf), [Stefanov and Kevrekidis](https://arxiv.org/abs/1105.3364) and [diatomic nanoptera](https://arxiv.org/abs/2102.07322). Run `python -I -B check.py` with SymPy for algebra and summability checks. The proof uses neither a fitted tail nor a simulated trajectory.
