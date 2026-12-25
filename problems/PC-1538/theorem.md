# Spin correlations at all positive temperatures in the triangular Ising antiferromagnet

**Theorem (answer to [Physics Commons PC-1538](https://openrsi.foundation/openrsi-physics/commons/p/PC-001538/)).** Give each equal-spin edge weight $e^{-\beta}$ and each opposite-spin edge weight one, with $0<\beta<\infty$ and no field. For every periodic subsequential limit,
$$
 \boxed{\displaystyle
 |\langle\sigma_0\sigma_v\rangle|
    \le \exp[-a_\beta\,\operatorname{dist}(0,v)] .}             \tag{14}
$$
The distance is the nearest-neighbor graph distance. With $u=e^{-\beta}$ the following strictly positive exponent works:
$$
 m^2=\frac{u^2(3+u^2)}{1-u^2},\qquad
 a_\beta=\begin{cases}
 \operatorname{arsinh} m,&m^2\le3,\\[2mm]
 \operatorname{arcosh}((5+m^2)/4),&m^2\ge3 .
 \end{cases}                                                     \tag{15}
$$
In particular $a_\beta\sim\sqrt3\,e^{-\beta}$ at low temperature. The periodic limit is independent of aspect ratio. In fact the same limit holds for general period lattices whose shortest nonzero period tends to infinity. We make no assertion about arbitrary nonperiodic boundary conditions.

The exponent is the isotropic specialization of the twist exponent in [Kanazawa, Lemma 6 and Theorem 6](https://arxiv.org/pdf/0808.3442#page=28). We compute the odd-sector spectral radius on the cylinder directly. Normality of the row transfer matrix then controls absolute correlations for **all** offsets between two rows. To pass to every periodic limit we prove a separate comparison of the four Pfaffians even for arbitrarily elongated tori. This distinction matters because small free-energy errors per site can lead to exponentially large relative errors in partition functions. See [the literature comparison](sources.md).

## 1. Ingredients and order of limits

Use triangular lattice coordinates with horizontal vector $(1,0)$ and second vector $(0,1)$ at angle 60 degrees to it. The diagonal direction is $(-1,1)$. Work on an $N$-site row with $M$ rows, both periodically identified. Put
$$
 x=-\tanh(\beta/2),\qquad c=-x(1-x^2)^2>0.
$$
We use the following facts proved within the submission.

* [Signs, sections 1–2](signs.md) give the four-Pfaffian formula $Z=(-P_{00}+P_{01}+P_{10}+P_{11})/2$ for the partition function with the positive common factor $[2((1+u)/2)^3]^{NM}$ removed. Its derivation uses only the high-temperature expansion and the signs of chord pairings. The indices mark the horizontal and vertical twists of the matrix.
* [The six-by-six symbol, Eq. (6)](solution.md) gives $P_{ij}^2$ as the product over $z^N=(-1)^i,w^M=(-1)^j$ of
  $$
  D(z,w;x)=c\big[m^2+(1+z+w)(1+z^{-1}+w^{-1})\big].
  $$
  Indeed $m^2=(1+x)^4(1-x+x^2)/c$, giving (15). Since $D>0$ on the real Fourier torus, all four Pfaffians are positive by continuity from zero coupling.
* [The periodic-limit argument](periodic.md) proves convergence of all local observables as both periods tend to infinity, independently of the geometry. Thus we may compute the limit by sending $M\to\infty$ first at fixed $N$, then $N\to\infty$. Specifically, for each $N$ one can choose a multiple of $2N$ for $M$ sufficiently large to approximate a given cylinder correlation to within $1/N$. All these tori converge locally to the same limit. The existence of the cylinder correlation follows below.

Only the bulk part of [the other decay proof](solution.md) is required here. Sections 2–3 there instead use complex coupling and give an independent qualitative argument for rectangular tori.

## 2. Transfer matrix and spin reversal

For spin rows $r,t$ indexed modulo $N$ write $f(b,d)=e^{-\beta\mathbf1_{b=d}}$. Define the real matrix
$$
 T_{r,t}=\prod_j
 \sqrt{ f(r_j,r_{j+1}) f(t_j,t_{j+1}) }\,
 f(r_j,t_j)\,f(r_j,t_{j-1}).
$$
The trace of $T^M$ is the physical partition function. If $S|t\rangle=|t'\rangle$ with $t'_j=t_{j+1}$, then $T^T=TS$ by reindexing the two inter-row factors, and $T$ commutes with $S$. In particular $T$ is normal. The global spin reversal $F|t\rangle=|-t\rangle$ commutes with both. The Perron root $\lambda_N$ is simple, strictly dominant and has a positive even unit eigenvector $v_N$ by positivity of all matrix entries. Let $r_N$ be the spectral radius on the odd subspace. On a common eigenvector of $T,S$ with eigenvalues $\lambda,s$ we have $\bar\lambda=\lambda s$ and $s^N=1$. It follows that $\lambda^{2N}=|\lambda|^{2N}$, including at zero.

The trace $\operatorname{Tr}FT^M$ inserts an antiperiodic spin seam between the last and first rows, reversing the signs of $x$ for bonds crossing that seam. Thus in (4) it exchanges $P_{i0}$ with $P_{i1}$. Subtracting and adding the antiperiodic trace to the periodic trace gives, with $C_N=[2((1+u)/2)^3]^N$,
$$
 \operatorname{Tr}_{\rm odd}T^M
    =\tfrac12 C_N^M(P_{01}-P_{00}),\qquad
 \operatorname{Tr}_{\rm even}T^M
    =\tfrac12 C_N^M(P_{10}+P_{11}).                              \tag{16}
$$
This use of a **spin** seam to exchange **matrix** twists fixes the signs in the sector calculation.

## 3. Exact odd-to-even spectral ratio

For $|z|=1$ define
$$
 R=|1+z|,\quad A=1+m^2+R^2,\quad
 L(z)=\tfrac12(A+\sqrt{A^2-4R^2}),\quad
 b_z=(1+z^{-1})/L(z),\quad q_z=|b_z|.
$$
Here $A>2R$ so $q_z<1$, with $q_{-1}=0$. The factorization
$$
 D=cL(z)(1+b_z w)(1+\overline{b_z}/w)
$$
uses $L+R^2/L=A$. Put $B_i=\prod_{z^N=(-1)^i}\sqrt{cL(z)}$.

Take $M=2Nk$ for positive integers $k$. The product over $w^M=(-1)^j$ of $1+b_z w$ is $1-(-1)^j b_z^M$. For $z=e^{i\theta}$ the number $1+z^{-1}$ has phase $-\theta/2$ modulo $\pi$ when nonzero. Hence $b_z^M=(-1)^{ik}q_z^M$ for $z^N=(-1)^i$, valid at zero as well. Taking the positive square root of the product of determinants gives
$$
 P_{ij}=B_i^M\prod_{z^N=(-1)^i}(1-(-1)^{j+ik}q_z^M).
$$
In (16) the difference selects odd subsets of the periodic horizontal modes, and the sum selects even subsets of the antiperiodic modes. Explicitly
$$
 \begin{split}
 \operatorname{Tr}_{\rm odd}T^M
  &=(C_NB_0)^M\sum_{\substack{I\subset\{z:z^N=1\}\\|I|\ {\rm odd}}}
      \prod_{z\in I}q_z^M,\\
 \operatorname{Tr}_{\rm even}T^M
  &=(C_NB_1)^M\sum_{\substack{I\subset\{z:z^N=-1\}\\|I|\ {\rm even}}}
      \prod_{z\in I}q_z^M .
 \end{split}
$$
All eigenvalue powers contributing to these traces are nonnegative. Taking $M$-th roots at fixed $N$ as $k\to\infty$ yields
$$
 \lambda_N=C_N B_1,\qquad
 \frac{r_N}{\lambda_N}=\frac{B_0}{B_1}\max_{z^N=1}q_z.             \tag{17}
$$
This step allows any multiplicity of maximizing modes.

The function $\log(cL(e^{i\theta}))$ extends analytically to a narrow strip because $R^2=2+2\cos\theta$ there by continuation, and the discriminant and $L$ are strictly positive on the real line. Exponential decay of Fourier coefficients gives $\log(B_0/B_1)=O_\beta(N e^{-c_\beta N})$ for some $c_\beta>0$, by keeping only frequencies divisible by $N$ in each sum. The roots of unity become dense. For $R>0$,
$$
 -\log q_z=\operatorname{arcosh}\left(\frac{1+m^2+R^2}{2R}\right).
$$
The minimum on $0<R\le2$ occurs at $R=\min(\sqrt{1+m^2},2)$. This proves $r_N/\lambda_N\to e^{-a_\beta}$ with (15).

## 4. Passing from sectors to all directions

Let $D_j$ be the diagonal spin on row site $j$. It has norm one and interchanges the two reversal sectors. For separation $(j,n)$ with $n\ge0$, the torus correlation is
$$
 \frac{\operatorname{Tr}(D_0 T^n D_j T^{M-n})}{\operatorname{Tr}T^M}
 \ \longrightarrow\
 \langle v_N,D_0(T/\lambda_N)^n D_j v_N\rangle .
$$
The limit uses strict Perron dominance and normality. Since $D_j v_N$ is odd and the norm of the $n$-th power on this subspace is $r_N^n$, the absolute value is at most $(r_N/\lambda_N)^n$ independent of $j$. Sending $N\to\infty$ as justified above gives $e^{-a_\beta |n|}$, using translation and inversion for negative $n$. By the rotational symmetries of the common limit we can use $|j|$ and $|j+n|$ as well. The maximum of these three integers is the graph distance. Each step changes each coordinate form by at most one, and a path of that length uses axial steps for equal signs and as many diagonal steps as possible for opposite signs. This proves (14).

The odd spectral ratio is exact. Converting it to (14) uses a norm bound. To prove the rate is attained one must still control the limiting weight of those modes in spin correlations. The [sharpness argument](sharp.md) does so and proves equality in the exponential rate perpendicular to a lattice axis. The [amplitude calculation](amplitude.md) further determines the algebraic factor in that direction and a uniform absolute error in all directions.
