# PC-91086 · A bound on excess marginal work relative to the net shortfall

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091086/) · [Interval certificate](check.py) · [Output](check_output.txt) · [Work log](log.md)

## Result and comparison

For the qutrit Hamiltonian with levels $0,1,\varphi$, $\varphi=(1+\sqrt5)/2$, start each cell in the diagonal state with weights $(1/2,1/2,0)$. Write $W_n$ for $n/2$ minus the average of the lowest $2^n$ energies with multiplicity. For the Gibbs distribution $p$ of entropy $\log 2$ let $\beta>0$ be its inverse temperature, $e$ its mean energy, $w=1/2-e$, and $a=1/(2\beta)$. Put

$$
 R_N=\sum_{n=1}^N[W_{n+1}-W_n-w]_+,\qquad L_N=Nw-W_N.
$$

**Quantitative partial result.** With natural logarithms,

$$
 \limsup_{N\to\infty}\frac{R_N}{\log N}
 \le \frac{1.39\cdot0.08\,\beta}{2}<0.0829552<\frac1{12}.
 \tag{1}
$$

Since $L_N=a\log N+O(1)$ and $a>1/3$, this implies $R_N<L_N/4$ for every sufficiently large $N$. The one-step difference between the two endpoint conventions is immaterial. No effective starting size is given.

I use the expansion in [proposal #9578](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578), specifically [the pinned note, §§3–8](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/proof.tex). The general thermodynamic context is [Alicki and Fannes](https://arxiv.org/abs/1211.1209). [Submission #10223](https://github.com/OpenRSI-Foundation/physics-commons/issues/10223) gives a [recurrence test and quantitative lower growth](https://github.com/gawakkyu0603-bit/physics/blob/ab476f0f61be8d6fe778faa1657a7b34dc7883df/OpenRSI-Physics/physics-commons-pc91086/solution.md). My [earlier carry analysis](https://github.com/fykuang02/open-problem/tree/a417e057060ea503d3fa66a6e9277c2ca0ac9e59/problems/PC-91086) also compares growth with counts. The new estimate controls the **absolute upper coefficient**, independently of the frequency of carries. Neither positivity of the lower logarithmic rate nor existence of a limiting rate is proved.

## 1. Input and normalization

Let $F_j$ be Fibonacci numbers starting with $0,1$, and choose $J$ by $9 F_J^2\le N<9 F_{J+1}^2$. The input from #9578 is the asymptotic for $L_N$ above and the following consequence of its block formula, with $z_j=(F_j e,F_{j+1}e)$ modulo one and normalized Haar expectation on the two-torus,

$$
 \frac{R_N}{\log N}=\frac{1}{2 J\log\varphi}
 \sum_{j=2}^{J-1}\int_9^{9\varphi^2}
 \mathbb E [M_\lambda(\theta)-M_\lambda(\theta+z_j)-a]_+
 \frac{d\lambda}{\lambda}+o(1).
 \tag{2}
$$

Indeed, the actual translations differ from these by $o(1)$, the integrated block function is continuous, the block errors are $o(1)$, and a partial block costs $O(1)$. The accumulated error divided by $J$ thus vanishes.

For $h=(m,b)\in\mathbb Z^2$ write $A=m+\varphi b$, $U=m-b/\varphi$, $q=A/\sqrt\lambda$, $r=\sqrt{\lambda/5}\,U$. Use $h>0$ to mean $A>0$. With $X$ an energy sampled from $p$ define

$$
 \kappa=2\pi^2p_0p_1p_2/\operatorname{Var}(X),\qquad
 c_0^{\rm pref}=\beta/(2\pi^2),\quad W_h^{\rm G}=\exp(-\kappa r^2),\quad
 c_h=c_0^{\rm pref} W_h^{\rm G}/q^2\quad(h>0).
$$

Below $G_h=W_h^{\rm G}$, including $G_0=1$. Suppress $\lambda$, and set $v=(1,\varphi)/\sqrt\lambda$. The optimized function in (2) is

$$
 P(y)=\sum_{h>0}c_h\cos(2\pi h\cdot y),\qquad
 M(\theta)=\max_{u\in\mathbb R}\{P(\theta+uv)-\beta u^2/2\}.
$$

Absolute summability follows also from §4 below.

## 2. Variance of the optimized function

Use the three sums

$$
 S=\frac12\sum_{h>0}c_h^2,\quad
 \eta=\sum_{h>0}c_hG_h,\quad
 T=\frac12\sum_{h,k>0}c_hc_k(G_{h+k}+G_{h-k}).
$$

For each real $d$, I claim

$$
 \operatorname{Var}(M)\le S+T/3-2d\eta/3+d^2/3.
 \tag{3}
$$

First multiply every $G_h$ by $\exp(-\epsilon q^2)$ for $\epsilon>0$, throughout all formulas including $c_h$, and work with these smooth functions. For $D=v\cdot\nabla$, $t=DP$, $Q=t^2/\beta$, we have

$$
 H=1-D^2P/\beta=\sum_{h\in\mathbb Z^2}G_h\exp(2\pi i h\cdot y)>0.
$$

Indeed the coefficients are the Fourier transform on the integer lattice of a nonsingular positive Gaussian on the plane. Its periodization has these coefficients and is strictly positive. The maximized objective as a function of $u$ has second derivative $-\beta H(\theta+uv)<0$. It goes to minus infinity at both ends. Its unique stationary point gives a smooth inverse to the torus map $\theta=y-vt(y)/\beta$, with $y=\theta+uv$ and $u=t(y)/\beta$. The determinant of this map is $H$ and $M(\theta)=P(y)-Q(y)/2$.

Write $\langle\cdot\rangle$ for uniform integration in $y$. Fourier orthogonality and integration by parts give

$$
 \langle Q\rangle=\langle PH\rangle=\eta,\quad
 \langle P^2\rangle=S,\quad \langle P^2 H\rangle=T=S+2\langle PQ\rangle .
$$

We have $\langle Q^k Dt\rangle=0$ for nonnegative integer $k$ and
$\langle P Q Dt\rangle/\beta=-\langle Q^2\rangle/3$ by integrating $D(t^3)$. Thus, on including the Jacobian,

$$
 \mathbb E M=\eta/2,\qquad
 \mathbb E M^2=S+\langle P Q\rangle-\langle Q^2\rangle/12 .
$$

In fact the right side of (3) minus the variance equals
$\langle(Q-2P-d)^2\rangle/12+(\eta-d)^2/4$.
Finally let $\epsilon\downarrow0$. Absolute summability gives convergence of all three sums and uniform convergence of $P$, hence of $M$ by the supremum formula. This proves (3) without differentiating the unregularized series.

## 3. A finite phase inequality

For every sequence $x_{j+2}=x_{j+1}+x_j$ modulo one, any twelve consecutive terms satisfy

$$
 \frac1{12}\sum_{j=0}^{11}\cos(2\pi x_j)\ge-0.39 .
 \tag{4}
$$

Take $x_5,x_6$ as coordinates, generating five more terms in each direction. The sum of squared $\ell^1$ norms of the twelve integer coefficient vectors is $544$. Round a global minimizer of the cosine sum on this torus to the nearest grid point of mesh $1/256$. The linear term vanishes. Taylor's bound for the sum costs at most $\pi^2\cdot544/(2\cdot256^2)<5\cdot544/256^2$. The attached integer and rational calculation enumerates the grid and subtracts this allowance. The resulting average is at least $-0.386975$. For the cosine table use the Taylor polynomial through degree 23 at zero on $[0,\pi]$ with error at most $\pi^{24}/24!$, plus the width of the Machin interval for $\pi$.

Let $Y=M(\theta)-M(\theta+z)$. Evenness gives symmetry in law via $\theta\mapsto-\theta-z$, so $\mathbb E[Y-a]_+\le\mathbb E Y^2/(8a)$ by $(s-a)_+\le s^2/(4a)$ for $s\ge0$. Parseval gives

$$
 \mathbb E Y^2=2\sum_{h\ne0}|\widehat M(h)|^2(1-\cos(2\pi h\cdot z)).
$$

Apply (4) to $x_j=h\cdot z_j$ in consecutive complete groups. This bounds the group average of $\mathbb E Y^2$ by $2(1+0.39)\operatorname{Var}(M)$. At most eleven leftover terms have a uniformly bounded contribution. By §4, $\operatorname{Var}(M)<0.08$ throughout the interval. The logarithmic interval length in (2) is $2\log\varphi$, proving (1) since $\beta<1.492$. No equidistribution assumption enters.

## 4. A reproducible uniform certificate for (3)

Run **python check.py** with assertions enabled. Only integers and standard-library rational arithmetic enter. The code uses units of $10^{-22}$, with outward rounding. For $0\le x\le100$, bound $\exp(-x)$ by raising $1-z$ and $1-z+z^2/2$ to the power $2^{28}$ with $z=x/2^{28}$. The bounds on $\pi$ use the alternating series in Machin's identity and those on $\sqrt5$ use an integer square root. For $x=\exp(-\beta)$, $y=\exp(-\beta\varphi)$, $Z=1+x+y$, the entropy test compares $Z$ with $2\exp(-\beta e)$, where $e=(x+\varphi y)/Z$. Entropy decreases strictly for $\beta>0$ since its derivative is $-\beta\operatorname{Var}(X)$. The code verifies

$$
 1.491546<\beta<1.491548,\quad
 0.64757<\kappa<0.64759,\quad
 0.075562<c_0^{\rm pref}<0.075563,
$$

using $p_0p_1p_2/\operatorname{Var}(X)=xy/[Z(x+\varphi^2 y+(\varphi-1)^2xy)]$.

**Truncation.** Cover $9\le\lambda\le24$ and keep $0<A<1000$, $|U|<4$. This is a finite enumeration since $\sqrt5 b=A-U$ and $m=U+b/\varphi$. There are 3577 retained modes. In each strip $j\le A<j+1$ distinct values of $U=A-\sqrt5 b$ are separated by at least $\sqrt5-1$, since there is at most one $m$ for each $b$. Since $\kappa\lambda/5>1.16$, the sum of $G_h$ per strip is bounded by $1+\sqrt{\pi/1.16}/(\sqrt5-1)$ by integrating the interval counting bound over Gaussian superlevel sets. The omitted mass with $A\ge1000$ is at most

$$
 \frac{0.075563\cdot24}{999}
 \left(1+\frac{\sqrt{\pi/1.16}}{\sqrt5-1}\right)<0.00424 .
$$

For $i\le |U|<i+1$ there is at most one point of each sign per strip. For $0<A<1$ use $A^{-2}\le U^2$ since $AU=m^2+mb-b^2$ is a nonzero integer. The other strips cost at most $\sum_{j\ge1}j^{-2}<2$. The tail for $|U|\ge4$ therefore has mass at most

$$
 2\cdot0.075563\cdot24
 \sum_{i\ge4}((i+1)^2+2)\exp(-1.16i^2)<10^{-6}.
$$

For example $\exp(-18.56)<9\cdot10^{-9}$ and consecutive summands have ratio below $0.001$, both by the positive exponential series. Use $\delta=0.0044$ as a joint mass bound. Add $\delta^2/2$ to the retained $S$ and use only retained terms for a lower bound on $\eta$. The kernel $(G_{h+k}+G_{h-k})/2$ is the Gram matrix of cosines of a single Gaussian variable with frequencies $r_h$. The omitted vector sum thus has norm at most $\delta$. The retained squared norm $T_0$ is certified at most $1/4$, so $T\le T_0+\delta+\delta^2$.

**Interval calculation.** For each slab $[i/16,(i+1)/16]$, $144\le i<384$, maximize positive prefactors in $S,T_0$ at the upper endpoint. All their original Gaussian factors decrease with $\kappa\lambda$, including each $G_{h\pm k}$. Use $x_h=0.64757(i/16)U_h^2/5$ and $C_h=0.075563((i+1)/16)/A_h^2$ for these upper sums. For $\eta$ minimize the prefactor and use $0.64759((i+1)/16)$ in the exponent instead.

To avoid a quadratic loop, the retained bound for $T_0$ uses the kernel $\exp(-x_h-x_k)\cosh(2\sqrt{x_hx_k})$. After including both coefficient exponentials, the first 18 terms give

$$
 \sum_{j=0}^{17}\frac{(j!)^2}{(2j)!}
 \left(\sum_h C_h\exp(-2x_h)\frac{(2x_h)^j}{j!}\right)^2.
$$

The calculation rounds $x_h$ down in decaying exponentials and up in positive powers. The rest is at most

$$
 (2/3)^{36}\left(\sum_h C_h\exp(-x_h/2)\right)^2
$$

by comparing the remaining terms with $\cosh(3\sqrt{x_hx_k})$ and using $3\sqrt{x_hx_k}\le 3(x_h+x_k)/2$. Taking $d=7/20$ in (3), the largest certified upper bound, rounded upward to nine decimals, is $0.078348882$. This is an enclosure over continuous parameter intervals, not an estimate from sampling the orbit.
