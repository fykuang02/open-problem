# PC-90782 · Quenched high-temperature pressure and an equal-time overlap central limit theorem

**Partial progress on the first milestone.** For the actual noncommuting Gaussian exchange model I obtain a thermodynamic pressure with error $O(1/N)$ and a quenched susceptibility limit throughout $0\le\beta\le1/200$. The interval is deliberately small. This leaves both the low-temperature question and existence of the pressure for arbitrary temperature open.

Write $A_{ij}=\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j/4$, $H=\sum_{i<j}g_{ij}A_{ij}/\sqrt N$ for independent standard normal $g_{ij}$, $\tau$ for the normalized trace and $Z=\tau e^{-\beta H}$. In two copies with the **same** couplings put $R=\sum_i \sigma_i^{z,1}\sigma_i^{z,2}$. Brackets on replicated observables use the product Gibbs state at fixed $g$. Rotational invariance gives exactly
$$
 B=\langle R^2/N\rangle=1+\frac{16}{9}(N-1)q_N .
$$
I prove the following statements for fixed real $\beta$ in the interval.

* $N^{-1}\mathbb E\log\operatorname{Tr} e^{-\beta H}=\log 2+f(\beta)+O(N^{-1})$.
* The spectral law of $R/\sqrt N$ in the product Gibbs state converges weakly in disorder probability to the centered normal with variance $V(\beta)$. Also $B\to V$ in $L^1$ of disorder. Thus $\lim_N(N-1)\mathbb E q_N=9(V-1)/16$.
* The even functions $f,V$ are analytic near this interval and
$$
 f=\frac{3\beta^2}{64}-\frac{\beta^4}{512}+O(\beta^6),\qquad
 V=1+\frac{\beta^2}{16}-\frac{5\beta^4}{768}+O(\beta^6).
$$

The proof uses finitely many copies, a tree cancellation and a lower-tail estimate for $Z$. No imaginary-time positivity or continuation of replica number is used. [Crawford](https://arxiv.org/pdf/math-ph/0610031) proves concentration and universality for quantum models and obtains existence for transverse SK. The [ordered-phase calculations of Kavokine et al.](https://arxiv.org/pdf/2312.14598) motivate the observable. I do not assume their saddle or infer a transition from this series.

## 1. Analytic control including the bounded-order correction

Take $r=1,2,4$ copies. For the disjoint pairs $a=(1,2),(3,4)$ present among these copies insert the corresponding $R_a$ **on the right**,
$$
 F_r(\beta,t)=\mathbb E\,\tau_r\left(e^{-\beta\sum_\alpha H^\alpha}
                       e^{\sum_a t_a R_a}\right).
$$
In particular $F_r(\beta,0)=\mathbb E Z^r$. Moving the source into the Hamiltonian would change its derivatives. I first show
$$
 \log F_r=N f_r(\beta,t)+O(1) \tag{1}
$$
analytically on compact subsets of $|\beta|<1/100,\ |t_a|<1/10$, with the log continued from the origin. Bounds on derivatives of the remainder follow on smaller disks.

Divide $F_r$ by $(\prod_a\cosh t_a)^N$. The resulting source-weighted trace factors over sites and each local functional has norm at most 2, since $e^{\sum_a |t_a|}/\prod_a|\cosh t_a|\le2$. The corresponding bound on a support of size $v$ is $2^v$ by trace-norm multiplicativity. Expand the thermal exponential in ordered bond words. Gaussian averaging requires even multiplicity $2m_e$ on every bond $e$. Absolute convergence at finite $N$ follows already by Gaussian exponential integrability. Words factor over connected components on the touched sites, since operators on disjoint supports commute and the interleavings cancel the factorial. This gives a gas of disjoint subsets $S$, $|S|\ge2$, with activity $z_S$ the sum of connected words supported exactly on $S$.

Each bond operator summed over copies has norm at most 3. After counting orders, the bound per edge with multiplicity $2m$ is $(9|\beta|^2/(2N))^m/m!$, using the Gaussian even moment. Thus the total positive edge weight is at most $\delta/N$ with $\delta=10^{-3}$. Summing spanning trees and bounding extra edges independently gives
$$
 |z_S|\le 2^v v^{v-2}(\delta/N)^{v-1}e^{\delta v/2},\qquad v=|S|.
$$
Using $v^{v-2}/(v-1)!\le e^v$ we have
$$
 \sum_{S\ni i}|z_S|e^{|S|-1}
 \le\sum_{v\ge2}2^v e^{2v+\delta v/2}\delta^{v-1}
 <0.223<1-e^{-1}.
$$
Indeed if $D(U)$ is the disjoint-set partition function restricted to $U$ at the original $N$, then
$$
 \frac{D(U)}{D(U\setminus\{i\})}
 =1+\sum_{S\subseteq U,\ i\in S}z_S
   \frac{D(U\setminus S)}{D(U\setminus\{i\})}.
$$
Inductively the last ratio costs at most $e^{|S|-1}$ by single deletions. Every ratio on the left therefore has an analytic log of modulus at most 1 by the power series around 1. Telescoping and restoring the source factor bounds $N^{-1}\log F_r$ uniformly.

For $m\ge1$ its coefficient of $\beta^{2m}$ is a polynomial $P_m(1/N,t)$ of degree at most $m$. To see this, regard activities as indeterminates in the formal log. Only overlap-connected lists survive, since for a list split over disjoint site sets the restricted gas factors and its log has no mixed term. Repeated activities are allowed. The union of the bond supports is connected with at most $m$ distinct edges. Each pattern on $v\le m+1$ sites contributes a constant depending on $t$ times
$$
 N(N-1)\cdots(N-v+1)/N^{m+1}.
$$
This counting holds even at small $N$ where the falling factorial can vanish. The degree-zero-in-$\beta$ term is exactly $\sum_a\log\cosh t_a$.

The finite-size error needs some care because coefficient bounds are initially only on $x=1/N$. There $|P_m|\le C100^{2m}$ by Cauchy's inequality, also at $x=0$ by continuity. On $[0,a]$ with $a=1/(8m^2)$ the mesh spacing is at most $a^2$. Markov's polynomial inequality gives $\|P_m'\|_\infty\le 2m^2\|P_m\|_\infty/a$ there (rotate phases for complex coefficients). Hence the sup is at most twice the mesh bound. Applying the derivative bound again yields
$$
 |P_m(1/N,t)-P_m(0,t)|\le C' m^4 100^{2m}/N,
$$
also for $1/N>a$ by the mesh bound alone. Summing proves (1), with $f_r$ given by the coefficients at $x=0$.

## 2. Copy separation on leading trees

At $x=0$ only trees on $m+1$ sites remain. Each edge occurs exactly twice in total, within one word of the activity list. If there are no sources and an edge is split between two copies, cut that edge in the tree. In one copy a side has a single free spin-vector insertion from the cut and otherwise only invariant scalar products. Its trace vanishes by rotating all spins on that side. Interspersed factors on the other side commute with it, so this test respects the order inside the word. The same argument works for an edge split between an unsourced pair of copies and the other pair, even when the latter has a nonzero source.

Thus on leading trees one may replace shared disorder by independent disorder between the indicated groups. The exact independent-group partition functions factor. With $f=f_1$ this gives
$$
 f_r(\beta,0)=r f(\beta),\qquad
 f_4(\beta,t,0)=f_2(\beta,t)+f_2(\beta,0).
$$
For real $\beta$ put $X=Z/\mathbb E Z$. Equation (1) gives uniformly bounded $\mathbb E X^2,\mathbb E X^4$. Rotation by $\pi$ around the $x$ axis in a single copy makes each source separately even, including in the bounded log remainder. Put $V=\partial_t^2 f_2(\beta,0)$ and $M_g(u)=\langle e^{uR/\sqrt N}\rangle$. Taylor expansion on compact complex $u,v$ sets yields
$$
 \mathbb E[X^4 M_g(u)M_g(v)]
 =(\mathbb E X^4)\left\{e^{V(u^2+v^2)/2}+O(N^{-1})\right\}.
$$
In particular $\mathbb E[X^4 |M_g(u)-e^{Vu^2/2}|^2]=O(N^{-1})$ by using $v=\bar u$ and zero arguments. The same estimate holds for each fixed derivative at zero by differentiating the analytic two-variable covariance expression.

## 3. Removing the disorder weight

For real $u$, (1) and separate evenness imply $\mathbb E[X^2 M_g(u)]\le C e^{C u^2}$ for $|u|\le c\sqrt N$ with small fixed $c>0$. For larger $|u|$ use $M_g(u)\le e^{|u|\sqrt N}$. Gaussian integration in $u$ now gives, for a sufficiently small fixed $a>0$,
$$
 T=X^2\langle e^{aR^2/N}\rangle,\qquad \mathbb E T\le C.
$$
Let $Y=-\log X$, $d=\mathbb E Y\ge0$. Jensen first in the spectral law and then in disorder gives $aB\le\log T+2Y$ and $a\mathbb E B\le\log C+2d$. By Gaussian Poincaré and cyclicity under trace,
$$
 \operatorname{Var} Y\le\frac{\beta^2}{N}\sum_{i<j}\mathbb E\langle A_{ij}\rangle^2
 =\frac{9\beta^2}{32}\mathbb E(B-1).
$$
Paley–Zygmund gives $\Pr(Y\le\log2)\ge 1/(4\mathbb E X^2)\ge c_0>0$. Therefore $d\le\log2+\sqrt{\operatorname{Var}Y/c_0}$. These inequalities imply bounded $d,\mathbb E Y^2$ and then bounded $\mathbb E B^2$, since $(\log^+ T)^2\le C'T$.

In particular $X$ is bounded away from zero in probability. The weighted squared errors imply ordinary convergence in probability by first restricting to $Y\le K$ and then sending $K$ to infinity. All fixed moments converge in probability. This gives weak convergence in probability by extracting almost surely moment-convergent subsequences and using Gaussian moment determinacy. Uniform integrability gives the claimed $L^1$ convergence of $B$, in particular $V\ge1$. Finally $\mathbb E\log Z=\log\mathbb E Z-d$ proves the pressure estimate.

## 4. Coefficients and checks

For the pressure $\tau A_{12}^2=3/16$. At fourth order the two alternating orders of adjacent distinct bonds have trace $-3/256$ each, where the factored value is $9/256$. After the log subtraction the difference is $-24/256$ per unordered adjacent pair, with $N(N-1)(N-2)/2$ such pairs and overall divisor $4!N^3$. Repeated single edges are subleading. For $V$ differentiate $\log F_2/N$ twice at zero source, giving
$$
 1+(N-1)\frac{\mathbb E\left[\tau(e^{-\beta H}\sigma_1^z\sigma_2^z)^2\right]}{\mathbb E Z^2}.
$$
At $N=1$ take this as 1. Its $\beta^2$ coefficient is $(N-1)/(16N)$. At $\beta^4$ the coefficients at $N=1,2,3$ are $0,7/1024,1/216$, respectively, from the exact finite sums below. Quadratic interpolation in $1/N$ at zero gives $-5/768$.

[check.py](check.py) uses $4A=2\,\mathrm{Swap}-I$ on the full spin basis. For each ordered word of length $2m$ give it the product of Gaussian moments of its multiplicities. For a two-trace numerator sum over all splits after $j$ letters with multiplier $\binom{2m}{j}$, inserting the spin observable separately in each trace. Divide by $(2m)!(16N)^m$ and the trace dimensions. This is a finite rational calculation through $m=2$. [The output](check_output.txt) includes two sizes held out from the polynomial fit. These checks test the noncommuting trace orders and source coefficients. No finite-size extrapolation is used to establish the analytic domain or the large-$N$ limits.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
