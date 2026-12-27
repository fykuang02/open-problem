# H17 · The largest long-wavelength density mode at vanishing excess energy per site

This result relates a measurable density mode to the affine intervals of the thermodynamic energy. It holds at every fixed finite $U\ge0$. No spatial profile or phase separation theorem is assumed.

## 1. The sharp bound and the energy window

Use the centered Hamiltonian on the periodic square lattice $\Lambda$ of even side $L\ge4$ and volume $V=L^2$,
$$
 H^c=\frac U2\sum_x(n_x-1)^2-
 \sum_{\langle xy\rangle,\sigma}
 (c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma}).
$$
The net deficit on a region $R$ is $Q_R=\sum_{x\in R}(1-n_x)$. Work at fixed $Q_\Lambda=h$, minimizing over spin. Let $E_L(h)$ be the minimum and set $K=H^c-E_L(h)$ on this sector. Write $e(d)$ for the thermodynamic energy per site at deficit density $d$. We use the construction through (3) in [CRITERION.md, Section 2](CRITERION.md). That construction, convexity, the Lipschitz constant $4+U/2$ and the open-rectangle tiling bound hold for all $U\ge0$. No positive lower bound for the adjacent charge gap is required.

Let $h/V=\delta_L\to\delta$ with $-1<\delta<1$. Choose any affine supporting line $\ell$ of $e$ at $\delta$ and let $[a,b]$ be its entire contact interval in $[-1,1]$. Define
$$
 \mathcal M(\delta)=
 \begin{cases}
 \displaystyle\frac{b-a}{\pi}\sin\!\left(\pi\frac{\delta-a}{b-a}\right),&a<b,\\
 0,&a=b .
 \end{cases}
 \tag{W1}
$$
If $\delta$ is in the interior of a nontrivial contact interval, the supporting line is unique. In all other cases every supporting line gives zero in (W1). Adding a linear function to the energy leaves the contact intervals unchanged, so the formula also uses the ordinary Hubbard energy without centering.

For each $L$ take any nonzero torus momentum $q=q_L$ represented in $[-\pi,\pi)^2$ with $|q|\to0$. Thus $q\in(2\pi/L)\mathbb Z^2$. Put
$$
 A(q)=V^{-1}\sum_x e^{iq\cdot x}(1-n_x)
     =-V^{-1}\sum_x e^{iq\cdot x}n_x .
$$
The equality uses nontriviality of the character. The root mean square amplitude in a unit vector $\psi$ is $\|A(q)\psi\|$. Since $|1-n_x|\le1$, the operator norm is at most one.

For every sequence of states with $\langle K\rangle=o(V)$,
$$
 \limsup_{L\to\infty}\sqrt{\langle A(q)^\dagger A(q)\rangle}
 \le\mathcal M(\delta).
 \tag{W2}
$$
Conversely there is a finite constant $C_U$ depending only on $U$ such that
$$
 \boxed{\quad
 \lim_{L\to\infty}\left\|A(q)\,\mathbf1_{[0,C_U V|q|]}(K)\right\|
 =\mathcal M(\delta).
 \quad}
 \tag{W3}
$$
The norm restricts the **input** to the spectral window. The bound is attained in the limit by pure states, which can also be chosen to have a definite crystal momentum. For a first reciprocal vector the total window width is $O_U(L)$. The value is positive precisely when $e$ is affine on a neighborhood of $\delta$. The lower bound constructs states in a subextensive energy window. It makes no assertion that exact ground states attain the bound or have a particular domain shape.

## 2. The upper bound from local counts

Choose integer $l\to\infty$ with $l|q|\to0$. Then $l/L\to0$ since $|q|\ge2\pi/L$. Tile all but $O(lL)$ sites by disjoint $l$-squares. In an occupation measurement $X$ write $t_x=1-n_x(X)$ and let $d_x$ equal the mean of $t$ on the square containing $x$. On leftover sites put $d_x=t_x$. Thus $V^{-1}\sum_x d_x=\delta_L$ exactly.

Cutting bonds between squares and isolating the leftover sites costs $O(V/l+lL)$ in norm. The cut Hamiltonian preserves the individual square counts. In every count block each open square of area $l^2$ and deficit $k$ costs at least $l^2 e(k/l^2)$ by repeating that square on larger tori. Leftover terms have bounded cost per site. Consequently
$$
 \frac1V\mathbb E\sum_x \big(e(d_x)-\ell(d_x)\big)
 \le \frac{\langle H^c\rangle}{V}-\ell(\delta_L)+O_U(1/l+l/L)
 \longrightarrow 0 .
$$
Every summand is nonnegative. Away from any fixed neighborhood of $[a,b]$ it has a strictly positive minimum whenever that complement is nonempty. Let $p_x$ be $d_x$ clipped to $[a,b]$. We obtain
$$
 \mathbb E\!\left[\frac1V\sum_x|d_x-p_x|\right]\to0,
 \qquad \frac1V\sum_xp_x\longrightarrow\delta\quad\text{in }L^1 .
 \tag{W4}
$$
On a full square the sum of $t_x-d_x$ vanishes and the variation of the phase is at most $\sqrt2 l|q|$. Thus replacing $t_x$ by $d_x$ in the Fourier amplitude costs at most $2\sqrt2 l|q|$. Replacing $d_x$ by $p_x$ then costs $o(1)$ in $L^1$. These errors are bounded and hence also tend to zero in $L^2$. For $a=b$ the clipped amplitude vanishes, proving (W2) in that case.

For $a<b$ let $\lambda=(\delta-a)/(b-a)$, $c=\cos(\pi\lambda)$ and $y_x=(p_x-a)/(b-a)\in[0,1]$. The mean of $y_x$ tends to $\lambda$ in $L^1$. For any phase $\theta$,
$$
 \frac1V\sum_x y_x\cos(q\cdot x-\theta)
 \le \frac1V\sum_x(\cos(q\cdot x-\theta)-c)_+
       +\frac cV\sum_x y_x .
 \tag{W5}
$$
Let $m$ be the order of the character. Its values are the $m$th roots of unity with equal multiplicities since all fibers are cosets of its kernel. Also $m|q|\ge2\pi$, so $m\to\infty$. The first sum on the right of (W5) differs from the circle average by $O(1/m)$ uniformly in $\theta$, by the Lipschitz bound of one on the integrand. That average equals
$$
 \frac1{2\pi}\int_{-\pi\lambda}^{\pi\lambda}(\cos t-c)\,dt
 =\frac{\sin(\pi\lambda)}{\pi}-c\lambda .
$$
Maximizing in $\theta$ separately for each configuration gives the modulus of the Fourier amplitude of $y$. The constant $a$ contributes zero at $q$. It follows that the positive part of $|A(q)(X)|-\mathcal M(\delta)$ tends to zero in $L^1$ and hence in $L^2$ by boundedness. This proves (W2), including mixed states. It also proves the upper bound in (W3) for every fixed window constant.

## 3. A regional energy bound at the exact integer count

For any nonempty induced region $R\subseteq\Lambda$ let $N=|R|$, let $p$ count the unoriented torus bonds crossing from $R$ to its complement and let $E_R(k)$ be the centered minimum at deficit $k$. We prove, uniformly over all such regions and feasible integers,
$$
 E_R(k)\le N e(k/N)+O_U(L+p).
 \tag{W6}
$$
This estimate allows a region with many components. It keeps the surface scale even when the density lies on a long affine interval. The proof first uses the lower convex envelope $g_R$ of the points $(j,E_R(j))$ in **total** charge and energy. We then recover the exact count by exchanging a subset of two copies.

### Convexified energy

Cut the torus along two seams, removing at most $2L$ internal bonds from $R$. Regard the resulting subset of an open $L$-square as a subset of an arbitrarily large even torus. There take a minimizing state of deficit density tending to $k/N$, averaged over translations. The expected deficit in the subset tends to $k$. Its onsite expectation is exactly $N$ times the bulk onsite expectation per site. In each positive coordinate direction the number of retained internal bonds differs from $N$ by at most $p+2L$. Each bond term has norm at most two. Thus the expected regional energy, including an error of at most $4L$ to restore the original seams, is at most $N$ times the bulk energy per site plus $O(p+L)$. A regional state of mean deficit $u$ has energy at least $g_R(u)$ by splitting into count sectors and applying convexity. Taking the large torus limit at fixed $R$ proves
$$
 g_R(k)\le N e(k/N)+O(p+L).
 \tag{W7}
$$

### Changing the count by one

For adjacent feasible integers,
$$
 |E_R(j+1)-E_R(j)|\le 4+U/2 .
 \tag{W8}
$$
Indeed start from a minimizing vector and sum the energy numerators relative to its eigenvalue over trials obtained by creating one electron in each spin orbital $i$. Each numerator is the expectation of $c_i[H_R^c,c_i^\dagger]$. Writing $T$ for the one-particle hopping matrix and $\Gamma_{ij}=\langle c_j^\dagger c_i\rangle$, the kinetic sum is $\operatorname{Tr}(T(I-\Gamma))$. For removal trials it is $-\operatorname{Tr}(T\Gamma)$. The corresponding total norm squares are $\operatorname{Tr}(I-\Gamma)$ and $\operatorname{Tr}\Gamma$. They are positive in each feasible direction. The kinetic contribution is bounded above by four times the relevant norm sum since $0\le\Gamma\le I$ and $\|T\|\le4$. Adding or removing one electron changes the centered onsite energy at its site by $\pm U/2$, giving at most $U/2$ times the norm sum. Taking the weighted mean of the trial quotients proves the upper comparison in each direction. Applying it from both neighboring minima gives (W8).

### Exchanging part of two copies

Choose integer contact counts $k_1\le k\le k_2$ realizing $g_R(k)$ on a chord and an affine supporting line $\ell_R$ through both contact points. Its slope can be chosen of modulus at most $4+U/2$ by (W8). If $k$ itself is a contact count there is nothing to prove. We may also assume $N\ge L$ and $L\ge16$, since otherwise the norm bound $O_U(N)$ suffices for an $O_U(L)$ error.

On two copies define
$$
 D_i=H^c_{R,i}-\ell_R(Q_{R,i})\ge0,\qquad D=D_1+D_2 .
$$
The product $\Omega$ of the two minimizing vectors at $k_1,k_2$ has $D\Omega=0$. All products and exchanges can be implemented in fermionic Fock space by fixing an order of the modes. The regional operators and all count cutoffs are even.

Order the sites of $R$ row by row in the $L$-square. Let $W_j$ consist of the first $j$ sites, $0\le j\le N$. The number of internal bonds of $R$ crossing this cut is at most $2L+2$. Indeed a prefix in the full square has at most two row transitions in each column including the periodic seam, and at most one partial row. Intersecting with $R$ keeps only internal bonds. Put
$$
 X_j=Q_{W_j,1}-Q_{W_j,2},\qquad
 f_j=\big(1-|X_j-(k-k_2)|/L\big)_+ .
$$
On every configuration of $\Omega$, $X_j$ starts at zero and ends at $k_1-k_2$. Its increments have magnitude at most two. Some index therefore comes within two of $k-k_2$. For all indices within $\lfloor L/8\rfloor$ of this index the distance is at most $2+L/4\le L/2$. At least $\lfloor L/8\rfloor+1$ such indices lie in $[0,N]$. In particular
$$
 \sum_{j=0}^N\|f_j\Omega\|^2\ge L/32 .
$$
On a single hopping move $f_j$ changes by at most $1/L$ and only on crossing bonds in either copy. The absolute row sum of the hopping entries on these bonds is at most $4(2L+2)$ since each spin permits at most one direction per bond in a configuration. Thus
$$
 \langle f_j\Omega,Df_j\Omega\rangle
 =\tfrac12\langle\Omega,[f_j,[D,f_j]]\Omega\rangle
 \le 2(2L+2)/L^2 .
$$
The double commutator multiplies each off-diagonal entry by minus the squared difference of the cutoff. Summing over $N+1\le L^2+1$ indices and dividing by the previous norm sum gives some nonzero $f_j\Omega$ of normalized $D$-energy $O(1)$.

Now interchange the two copies of both spin orbitals on $W_j$ by the unitary induced by this mode permutation. The sum of onsite terms and the sum of supporting lines are unchanged. Only the $O(L)$ crossing bonds change in the sum of kinetic terms, at norm cost $O(L)$. After the exchange the normalized vector has $D$-energy $O(L)$. Its second count equals the previous $k_2+X_j$ on each configuration, so it is within $L$ of $k$. Since $D_1\ge0$, the second copy has $D_2$-energy at most $O(L)$. Splitting by its count gives an integer $k'$ within $L$ of $k$ with
$$
 E_R(k')-\ell_R(k')\le O(L).
$$
By (W8) and the slope bound, $E_R(k)\le g_R(k)+O_U(L)$. Combining this with (W7) proves (W6). In particular the periodic energy itself obeys
$$
 V e(h/V)-4L\le E_L(h)\le V e(h/V)+O_U(L),
 \tag{W9}
$$
where the lower bound follows by cutting the two seams and tiling with the resulting open square.

## 4. Saturation by a partition into two density regions

If $\mathcal M(\delta)=0$, (W2) already proves (W3). Otherwise $a<\delta<b$. For all sufficiently large $L$ put $\lambda_L=(\delta_L-a)/(b-a)\in(0,1)$. Take $R$ to consist of the $N$ sites of largest $\cos(q\cdot x)$, with $N$ a nearest integer to $\lambda_L V$. Break ties arbitrarily and write $S=\Lambda\setminus R$.

The character count in Section 2 shows that the symmetric difference of $R$ with the arc selection $|\arg(e^{iq\cdot x})|<\pi\lambda_L$ has $O(V/m+1)$ sites. Indeed the arc contains $\lambda_L m+O(1)$ roots and the two selections are nested. A crossing edge of the arc selection has one phase within $|q|$ of an arc endpoint. The fraction of sites in those angular neighborhoods is $O(|q|+1/m)$. Changing a site affects at most four bonds. Hence
$$
 |\partial R|=O(V|q|),\qquad
 \frac1V\sum_{x\in R}e^{iq\cdot x}
 \longrightarrow\frac1{2\pi}\int_{-\pi\lambda}^{\pi\lambda}e^{it}\,dt
 =\frac{\sin(\pi\lambda)}{\pi} .
 \tag{W10}
$$
Here $1/m\le |q|/(2\pi)$, and $|\partial R|$ counts unoriented boundary bonds. The same angular count shows that with the $l$-squares of Section 2 the fraction of sites in full squares meeting both $R$ and $S$ tends to zero. To see this even for arbitrary tie choices, the difference of the two selections lies within $O(1/m)$ of the angular endpoints, by the ordering of the equally spaced roots with equal multiplicity. A square has angular diameter at most $\sqrt2 l|q|$, so the exceptional fraction is $O(l|q|+1/m)$.

We need integer regional counts with exact sum $h$. Since
$$
 h=bN+a(V-N)+O(1),
$$
choose an integer $k$ nearest $bN$ in the feasible interval
$$
 [-N,N]\cap[h-(V-N),h+(V-N)] .
$$
This interval has integer endpoints and is nonempty. The first interval contains $bN$ and the second contains $h-a(V-N)=bN+O(1)$. Hence $k=bN+O(1)$ and $h-k=a(V-N)+O(1)$, including the cases $b=1$ or $a=-1$.

Use a product $\psi$ of regional minimizing vectors at those counts. Its mean crossing hopping vanishes. By (W6), Lipschitz continuity of $e$, the affine contact relation and (W9),
$$
 \begin{aligned}
 \langle H^c\rangle_\psi
 &\le N e(b)+(V-N)e(a)+O_U(L+|\partial R|)\\
 &=V e(\delta_L)+O_U(L+V|q|),\\
 0\le \langle K\rangle_\psi &\le C'_U V|q|.
 \end{aligned}
 \tag{W11}
$$
In the second line one can replace $e(a),e(b)$ by their common affine minorant and use its bounded slope to absorb rounding. Also $L\le V|q|/(2\pi)$. Thus (W4) applies to this trial sequence.

The endpoint counts force the desired Fourier amplitude even though no internal homogeneity of a regional minimizer was assumed. In fact $\sum_{x\in R}t_x=k$ on every measured configuration. Replacing $t_x$ by $d_x$ in this sum changes it by $o(V)$ since only squares meeting both regions contribute. By (W4) clipping then changes it by $o(V)$ in mean absolute value. Consequently
$$
 \frac1V\mathbb E_\psi\left[
 \sum_{x\in R}(b-p_x)+\sum_{x\in S}(p_x-a)
 \right]\to0 .
$$
Both sums are nonnegative. Replacing $p_x$ by $b$ on $R$ and $a$ on $S$ therefore costs $o(1)$ in the normalized Fourier amplitude in $L^1$, and also in $L^2$ by boundedness. Using (W10) and the zero sum of the nontrivial character proves the stronger complex-amplitude assertion
$$
 \|(A(q)-\mathcal M(\delta))\psi\|\longrightarrow0 .
 \tag{W12}
$$

## 5. Passage to a spectral window

The estimate (W11) controls an expectation. To obtain (W3) while retaining (W12), choose a fixed smooth real function $\chi$ of compact support in $(-1,2)$ with $0\le\chi\le1$ and $\chi=1$ on $[0,1]$. Set
$$
 T=2(1+C'_U)V|q|,\qquad F=\chi(K/T).
$$
By (W11) and Markov's inequality $\|F\psi\|^2\ge1/2$. The onsite terms commute with $A(q)$, and each oriented spin hopping contributes a commutator of norm at most $|q|/V$ since the two phase factors differ by at most $|q|$. Thus $\|[K,A(q)]\|\le8|q|$. With the convention $\chi(x)=\int\widehat\chi(t)e^{itx}\,dt$, Duhamel's formula gives
$$
 \|[F,A(q)]\|
 \le\frac{\|[K,A(q)]\|}{T}\int_{\mathbb R}|t|\,|\widehat\chi(t)|\,dt
 =O(1/V).
$$
Indeed the commutator with $e^{itK/T}$ is an integral of unitary factors on either side of $[K,A(q)]/T$ over an interval of length $|t|$, up to a unit scalar. The Fourier integral is finite by smoothness and compact support. It follows from (W12) that the normalized $F\psi$ still satisfies (W12) and lies in $0\le K\le2T$. This proves (W3) with $C_U=4(1+C'_U)$.

Finally, translations commute with $K$ and $A(q)^\dagger A(q)$. Decomposing the filtered state by crystal momentum, at least one nonzero component has normalized squared amplitude at least the overall mean. It belongs to the same energy window, and (W2) bounds its limiting amplitude from above. This gives pure momentum eigenvectors attaining (W3). Their one-point expectation of $A(q)$ vanishes by translation symmetry. The root mean square amplitude retains the density fluctuations measured by (W1).

## 6. Consequence for coexistence from half filling

Suppose $U\ge18$ and let $d_*$ be the endpoint in [CRITERION.md, (1)](CRITERION.md). Evenness and the positive right derivative $e'_+(0)$ proved there imply that the supporting line $e(0)+e'_+(0)d$ has no negative contact point. Thus if $d_*>0$, then at every fixed $0<\delta<d_*$ the interval in (W1) is exactly $[0,d_*]$ and
$$
 \mathcal M(\delta)=\frac{d_*}{\pi}\sin(\pi\delta/d_*),
 \qquad \lim_{\delta\downarrow0}\mathcal M(\delta)/\delta=1 .
$$
Conversely, if $\mathcal M(\delta)>0$ at every $\delta$ in some interval $(0,r)$, then $e$ is locally affine throughout this connected interval. The local slopes agree on overlaps and are constant on the interval. Continuity at the endpoints gives affinity on $[0,r]$, hence $d_*\ge r$. These implications use fixed $U$ and the thermodynamic limit at each fixed positive density before taking density to zero. They do not establish $d_*>0$ on their own.
