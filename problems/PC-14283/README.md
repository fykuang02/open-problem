# A first-difference criterion for a continuum current large-deviation principle

I treat [PC-14283](https://openrsi.foundation/openrsi-physics/commons/p/PC-014283/) for the unmodified preparation $\eta=0$ and the spinless free Schrödinger gas on the line, $E(p)=p^2/2$. The initial state is homogeneous even quasi-free, including nonstationary paired states. The observable is the **single integrated current operator**, with a momentum cutoff removed before sending time to infinity. The two-projective-measurement protocol is outside this result.

The motivating short-distance hypotheses are discussed around Eq. (91) of [Horváth, Doyon and Ruggiero](https://arxiv.org/pdf/2507.05954). The ballistic counting function has a familiar form. The result here is a sufficient spatial condition for its derivation at unbounded velocity, an estimate eliminating the anomalous covariance from the extensive term, and a failure example at the regularity boundary.

## Statement

Write $C(x)=\int e^{ipx}n(p)\,dp/(2\pi)$ for the normal two-point function, with finite density, $0\le n\le1$. Assume
$$
 \int_0^1\frac{C(0)-\operatorname{Re}C(x)}{x^2}\,dx<\infty . \tag{1}
$$
No extra spatial decay or differentiability is required of the anomalous covariance. Wick's rule fixes all higher field correlations. By positivity, Tonelli's theorem and $\int_0^\infty(1-\cos u)u^{-2}\,du=\pi/2$, (1) is equivalent to
$$
 \int_{\mathbb R}(1+|p|)n(p)\,dp<\infty .
$$
For example $C(0)-\operatorname{Re}C(x)=O(|x|^{1+\alpha})$ for any $\alpha>0$ suffices.

For every real $\chi$ there is a finite limit
$$
 \Lambda(\chi)=\lim_{T\to\infty}T^{-1}\log\langle e^{\chi J_T}\rangle
 =\int_{\mathbb R}\frac{|p|\,dp}{2\pi}
   \log[1+n(p)(e^{\chi\operatorname{sgn}p}-1)]. \tag{2}
$$
The laws of $J_T/T$ obey a large-deviation principle at speed $T$ with good rate $I(j)=\sup_{\chi\in\mathbb R}[\chi j-\Lambda(\chi)]$.

## 1. The cutoff and the ultraviolet estimate

Let $P$ be the right half-line projection. By the continuity equation the one-particle transfer is $D=e^{iTE}Pe^{-iTE}-P$, a self-adjoint contraction. In momentum space with Lebesgue measure its kernel is
$$
 D(p,q)=\frac{e^{iT(p^2-q^2)/2}-1}{2\pi i(p-q)}
       =\frac{1}{2\pi}\int_0^{T(p+q)/2} e^{ix(p-q)}\,dx .
$$
Write $D_R=1_{[-R,R]}D1_{[-R,R]}$ and $J_{T,R}=d\Gamma(D_R)$. This is precisely the integrated current using fields truncated to this momentum interval, as seen by integrating the current kernel $(p+q)e^{it(E(p)-E(q))}/(4\pi)$ in time. On the compact square the kernel has an absolutely summable separable power series, hence the compression is trace class and its trace against bounded multipliers is given by the diagonal.

Uniformly in $p$,
$$
 \int |D(p,q)|^2\,dq\le C_0(T|p|+\sqrt T). \tag{3}
$$
For $h=q-p$ use the sum of $C\min(|h|^{-1},T|p|)$ and $C\min(|h|^{-1},T|h|)$ and integrate their squares. Thus $D_R m$ and $m D_R$ converge in Hilbert–Schmidt norm as $R\to\infty$ whenever $\int (1+|p|)|m|^2<\infty$. This applies to $m=\sqrt n$ and the same estimates hold with $D$ complex conjugated.

## 2. Counting determinant and removal of the cutoff

Use the particle and reversed-momentum hole basis. The multiplication covariance and an auxiliary matrix are
$$
 G=\begin{pmatrix}n&f\\\bar f&1-n_-\end{pmatrix},\quad
 0\le G\le I,\quad n_-(p)=n(-p),\qquad
 M=\begin{pmatrix}n&f\\-\bar f&n_-\end{pmatrix}.
$$
Here $G_{ij}=\langle u_j^\dagger u_i\rangle$ for the column of annihilators and reversed creators. In particular $|f|^2\le\min(n,n_-)$ and $\|M\|\le1$ by subtracting the hole projection from $G$ and flipping the second row. Put
$$
 K_R=\operatorname{diag}(e^{\chi D_R}-I,e^{-\chi\overline{D_R}}-I)\,M .
$$
Then, with the branch from zero,
$$
 2\log\langle e^{\chi J_{T,R}}\rangle=\log\det(I+K_R). \tag{4}
$$
To see the signs, diagonalize the one-body current at finite rank and expand the product of $1+(e^{\chi\lambda_i}-1)c_i^\dagger c_i$ over eigenmodes. Wick gives a Pfaffian, whose square is
$$
 e^{\chi\operatorname{Tr}D_R}
 \det[I+(\mathcal E-I)G],\qquad
 \mathcal E=\operatorname{diag}(e^{\chi D_R},e^{\chi\overline{D_R}}).
$$
Indeed in the eigenbasis put $Z=\operatorname{diag}(e^{\chi\lambda_i})$. In interleaved creation and annihilation order the Pfaffian matrix is the direct sum of unit antisymmetric pairs plus the antisymmetrized Wick contractions weighted on both sides by $\sqrt{Z-I}$ on each type of index. Here the creation-annihilation entry of the Wick matrix is the normal occupation and its reversed entry is fixed by antisymmetry. Squaring and grouping by type gives the above formula with blocks $Z,Z^{-1}$, by factoring $Z$ from the hole rows. Equivalently one may use the [paired-fermion counting identity of Klich](https://arxiv.org/abs/1403.7824). In reversed momentum $-D_R(-q,-p)=\overline{D_R(p,q)}$. Left multiplication by $\operatorname{diag}(I,e^{-\chi\overline{D_R}})$ removes the scalar prefactor and gives (4). Trace-norm approximation proves the trace-class version.

Here are details ensuring that (4) has a limit without a determinant of the infinite sea. On compact subsets of the strip $|\operatorname{Im}\chi|<\pi/2$, both $K_R$ and $K_R'$ converge in Hilbert–Schmidt norm with norms bounded by $C(T+\sqrt T)^{1/2}$ using (3). In fact each exponential difference has a factor $D_R$ or its conjugate, and the remaining functions converge strongly with uniform bounds. Further, $\operatorname{Tr}K_R$ converges with bound $C(T+\sqrt T)$. The terms linear in $\chi$ use the diagonal $Tp/(2\pi)$ and (1). Higher terms have two factors of the current, which can be placed beside the two halves of $n$ or $n_-$ by cyclicity, and (3) applies to both.

The inverses $(I+K_R)^{-1}$ are bounded locally uniformly on this strip, independently of $R,T$. Indeed $I+G^{1/2}(\mathcal E-I)G^{1/2}$ has uniformly positive real part there by the spectral theorem for contractions. The identity for $(I+AB)^{-1}$ in terms of $(I+BA)^{-1}$ transfers this bound to the determinant before the hole-row multiplication. That multiplication and its inverse are uniformly bounded as well. The derivative of the remaining log determinant after subtracting the linear trace is
$$
 -\operatorname{Tr}\big[(I+K_R)^{-1}K_R K_R'\big].
$$
It converges locally uniformly by the two Hilbert–Schmidt bounds. Integration from zero yields a holomorphic limit $2L_T(\chi)$ in (4), of size $O(T+\sqrt T)$ on compact substrips of bounded real part. For fixed $T$ the cutoff laws are tight by their bounded exponential moments of both signs. Any weak limit has the stated moments by uniform integrability at larger real fields, and is unique by its moment generating function. This defines the law of $J_T$ used here.

## 3. Leading traces by freezing the velocity

It suffices to evaluate the Taylor coefficients at zero of $L_T/T$. At fixed order the log series in (4) contains finitely many cyclic traces. Each is a word of current factors $D,\overline D$ and bounded multiplication entries of $M$, with at least one current between successive multipliers. For total degree one the answer is the diagonal integral. For degree at least two the following replacements give the limit.

* Each multiplier can first be truncated to a compact momentum interval and approximated by bounded step functions on a common partition. The trace error divided by $T$ for $T\ge1$ is controlled by a constant times the errors in $L^2((1+|p|)dp)$. Indeed two distinct current-multiplier factors supply the two Hilbert–Schmidt norms by (3), all other factors are bounded. In a word with only one multiplier it is $n$ or $n_-$. Split it into two square roots next to the two current factors and approximate the roots in this weighted norm.
* For fixed support and partition, restrict all intermediate momenta to this compact interval and keep only within-cell products. Across a cell boundary the squared Hilbert–Schmidt norm of the kernel from the cell to its exterior is $O(1+\log T)$. For separations $|h|<1$ use $C\min(T,1/|h|)$ on the enlarged compact interval and a crossing length at most $2|h|$. Larger separations are square integrable. In a closed word leaving a cell requires returning. Inserting cell projections and their complement thus costs $O(1+\log T)$ per crossing word by the two Hilbert–Schmidt factors. This step is taken with the partition fixed.
* On a cell $I$ of width at most $\delta$ choose $v_I\in I$ and replace the upper limit in the kernel by $T v_I$. The resulting operator is the compression of a signed Fourier projection $Q_I$ onto the interval between $0$ and $Tv_I$, times the sign of $v_I$ if the projection is taken unsigned. The squared Hilbert–Schmidt error is bounded by $C|I|T\delta$, by integrating $C\min(T\delta,1/|h|)^2$. Summing over the compact support gives normalized trace error $O(\sqrt\delta)$ by telescoping with a second current factor in Hilbert–Schmidt norm. The block operators remain contractions.
* For products on one cell remove internal compressions between the frozen projections. The same boundary estimate gives error $O(1+\log T)$, since each excursion has two crossings. The Fourier supports of a frozen current and its complex conjugate are disjoint except for an endpoint. A mixed product therefore has zero leading trace. A product of $k$ copies of just one type has leading trace $|I|T|v_I|\operatorname{sgn}(v_I)^k/(2\pi)$.

These estimates also apply before cutoff removal for sufficiently large $R$, with the exterior grouped into one complement. Take $T\to\infty$ at fixed partition, then refine it on the compact support, finally remove the support restriction. Step averages converge in the required norms, and the resulting integrals converge by the same two-factor bounds. Every cyclic word using an anomalous entry switches particle and hole sectors, so it must contain both types of current and drops out at order $T$.

The particle block therefore yields the Taylor series of the right side of (2). The hole block has the opposite counting field and $n_-$, giving the same integral after $p\mapsto-p$. The factor two in (4) cancels. Since $L_T/T$ is locally bounded on the strip for $T\ge1$, analytic compactness and uniqueness from these Taylor coefficients give convergence throughout the strip. The right side of (2) is holomorphic there by (1) and positivity of the real part inside the log. This proves (2) for every real field.

The differentiable, everywhere finite limiting log moment generating function gives the stated large-deviation principle by the Gärtner–Ellis theorem. Exponential tightness also follows directly by Markov's inequality at two opposite nonzero fields.

## 4. A failure at finite density

Let $f=0$, $n$ even, $n\le1-\rho$ for some $\rho>0$ and $\int |p|n(p)\,dp=\infty$ at finite density. Wick's rule gives
$$
 \operatorname{Var} J_{T,R}
 =\operatorname{Tr} nD_R(1-n)D_R
 \ge \rho\operatorname{Tr} n D_R^2 .
$$
For large $|p|<R/2$ restrict $|q-p|\le c/(T|p|)$. The kernel has magnitude at least $c'T|p|$ there for small fixed $c$. Thus the variance diverges as $R\to\infty$ for every fixed $T>0$. Reflection symmetry makes the cutoff law symmetric, so its exponential moment is at least $1+\chi^2\operatorname{Var} J_{T,R}/2$ for real $\chi$. Taking $n(p)=a/(1+p^2)$ with $0<a<1$ even gives exponential spatial decay of $C$ but a cusp at zero. The cutoff moments blow up at every nonzero real field. This obstruction concerns the finite moment criterion and does not rule out all possible large-deviation statements without that criterion.

The result leaves initially biased, non-Gaussian and interacting quenches open. [check.py](check.py) verifies (4) against a finite paired Fock state and tests the subleading anomalous variance numerically. See [output](output.txt).

Run **python -I -B -X utf8 check.py** with NumPy and SciPy to reproduce the [local checks](output.txt).
