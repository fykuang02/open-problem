# PC-4423 · A signed reflection quotient of the level-eight Fateev–Zamolodchikov chain

Let $p_i$ be the **positive** vacuum projector on the Fibonacci path, $d=\varphi$, $\alpha=d^{-3}$ and
$$
 H=J\sum_i h_i,\qquad
 h_i=p_i^L p_i^R-\alpha(p_i^L+p_i^R).
$$
I use this formula to define the sign throughout. The [problem discussion on conflicting signs](https://github.com/OpenRSI-Foundation/physics-commons/issues/7715) is consequential here. In the convention where the single-chain term is $-p_i$, the couplings in [Antunes and Rong](https://arxiv.org/pdf/2507.14280) are $J_{\rm single}=\alpha J$ and $K=J$. Merely importing a phase label from the prose of [the other source, §7.4](https://arxiv.org/pdf/2605.28946) could interchange the two signs.

**Main lattice result.** The full periodic spectrum, separately in each exchange parity of the two chains, is a reflection-selected periodic or twisted spectrum of the integer-height spin-one $\mathrm{SU}(2)_8$ chain at its Fateev–Zamolodchikov (FZ) point. I give explicit matrices for this reduction. For $J<0$ on even rings I also prove that the absolute ground energy equals that of the unprojected periodic integer-height chain. For either sign the two systems have equal thermodynamic pressure per site.

On transferring the standard FZ continuum identifications, the negative sign has the $c=27/20$ bulk theory, the positive sign has the $c=7/5$ parafermionic bulk coefficient. Boundary sectors matter. The positive sign has low-level evidence **against** the unrestricted diagonal tricritical-Ising product, even though its central charge agrees. These conclusions on scaling use inputs specified in §6. I do not establish a rigorous continuum-limit theorem or a size-uniform rate of gap closure for the two signs.

## 1. Heights and a two-step identity

The two-chain path has four possible labels
$$
 A=(0,0),\quad D=(1,1),\quad U=(0,1),\quad V=(1,0)
$$
in which $0$ is vacuum and $1$ denotes $\tau$. Neighboring words must avoid $00$ in **each** coordinate. For either factor the matrix $p(x,y,y',z)$ replacing the middle label $y$ of a triple by $y'$ vanishes for $x\ne z$, equals one for $x=z=0$, and otherwise equals $d^{-2+(y+y')/2}$. This gives $h$ directly, including its off-diagonal signs.

Use a second path with integer heights $a\in\{0,1,2,3,4\}$, adjacent at distance one, and allowing equal neighbors at $1,2,3$ only. This is the spin-one fusion graph. Define $\bar a=4-a$. Associate sets of physical labels to the five heights in order,
$$
 B_a=(\{A\},\{D\},\{U,V\},\{D\},\{A\})_a .
$$
The pattern is suggested by [boson condensation at level eight, §IV](https://arxiv.org/pdf/1402.3356). The local replacement and the signs at a periodic seam will be verified directly.

Define an edge amplitude $C_{ab}(x,y)$, zero unless both edges are allowed and $x\in B_a,\ y\in B_b$. In the allowed case set
$$
 C_{ab}(x,y)=2^{-\frac12 1_{\{a=2,\ b\ne2\}}}
 (-1)^{1_{\{a=b=1\}}+1_{\{a=3,y=V\}}+1_{\{b=3,x=V\}}}.
$$
With $s(A)=s(U)=1,\ s(D)=s(V)=-1$,
$$
 C_{\bar a\bar b}(x,y)=-s(x)s(y)C_{ab}(x,y). \tag{1}
$$

Fix outer heights $a,c$ and labels $x\in B_a,z\in B_c$. Form
$$
 W_{yb}=C_{ab}(x,y)C_{bc}(y,z).
$$
The intertwining equation, with $h(x,z)$ the physical matrix at those outside labels, is
$$
 h(x,z)W=W M(a,c). \tag{2}
$$
The same $M(a,c)$ works for all the lifts $x,z$. I give its entire table up to interchanging $a,c$ and reflecting all heights. Order the allowed middle heights increasingly before applying a symmetry. Reflection permutes the middle heights as well. Write $u_j=d^{-j}$. For $00,01,02,13$ in the outer heights the one-by-one answers are $1-2\alpha,0,-\alpha,-\alpha$, respectively. The remaining blocks are
$$
\begin{aligned}
 M(1,1)&=
 \begin{pmatrix}
 -u_7 & u_3 & \sqrt2 u_{11/2}\\
 u_3 &u_5&\sqrt2 u_{7/2}\\
 \sqrt2 u_{11/2}&\sqrt2 u_{7/2}&u_3
 \end{pmatrix},\\
 M(1,2)&=
 \begin{pmatrix}
 -u_4&u_{9/2}\\
 u_{9/2}&-u_5
 \end{pmatrix},\\
 M(2,2)&=
 \begin{pmatrix}
 u_3/2&\sqrt2 u_{7/2}&u_3/2\\
 \sqrt2 u_{7/2}&u_6&\sqrt2 u_{7/2}\\
 u_3/2&\sqrt2 u_{7/2}&u_3/2
 \end{pmatrix}.
\end{aligned} \tag{3}
$$
For a direct derivation substitute $p$ into the product of the two coordinate matrices. At $a=c=1$ the middle lift columns are $A,D,(U+V)/\sqrt2$. At $a=1,c=2$ with $z=U$ they are $-D,V$ and with $z=V$ they are $-D,U$. For $a=c=2$ with the same lifted ends the three columns are $D/\sqrt2$, the opposite mixed label, $D/\sqrt2$. For different lifted ends they are $D/\sqrt2,0,-D/\sqrt2$, and $h$ then vanishes. For $a=1,c=3$ the single column is $(U-V)/\sqrt2$. These actions and the scalar cases with an $A$ end give (2)–(3) using $d^2=d+1$. Reversing both edge amplitudes for the same endpoints changes their product only by an overall positive factor, and (1) gives reflection.

## 2. Identification of the angle

In the usual real quantum Racah gauge let $P^{(k)}$ be the spin-one pair projector for total spin $k=0,1,2$. Change the sign of each descending edge and of loops at heights 1 and 3. In this gauge
$$
 M=\alpha\left(\sqrt5 P^{(0)}-P^{(2)}\right). \tag{4}
$$
One way to check the normalization is to let $F_{bk}=(-1)^{a+c+2}\sqrt{[2b+1][2k+1]}\left\{\begin{smallmatrix}a&1&b\\1&c&k\end{smallmatrix}\right\}_q$, with $[m]=\sin(m\pi/10)/\sin(\pi/10)$. The real Racah sum uses triangle factors for $(a,1,b),(b,1,c),(1,1,k),(a,k,c)$. Inadmissible channels vanish. For $G_b$ the product of the above signs on $a\to b\to c$, the entries of (3) are
$$
 G_b G_{b'}\alpha(\sqrt5 F_{b0}F_{b'0}-F_{b2}F_{b'2}).
$$
This is also a finite algebraic check of (4). In detail the summand for integer $j$ is $(-1)^j[j+1]!$ divided by the factorials of $j$ minus each triangle sum, and by the factorials of $a+2+c-j,a+b+1+k-j,b+1+c+k-j$, keeping nonnegative arguments. Each triangle $(l,m,n)$ contributes the square root of $[l+m-n]![m+n-l]![n+l-m]!/[l+m+n+1]!$. Substitution with $[3]=d^2$ and $[5]=2d$ reduces to (3). The code evaluates this check independently of the physical Hamiltonian.

The regular FZ matrix in [Vernier, Jacobsen and Saleur, Eq. (15)](https://arxiv.org/pdf/1611.02236) has relative eigenvalues $1,f_2,f_2 f_1$ in channels $2,1,0$ with $f_j(v)=\sin(j\lambda+v)/\sin(j\lambda-v)$, $\lambda=\pi/10$. Differentiating at zero, subtracting $2\cot(2\lambda)$ times the identity and multiplying by $\alpha/(2\cot(2\lambda))$ gives (4), because $\cot\lambda/\cot(2\lambda)=\sqrt5$. Also $1-2\alpha=\sqrt5\alpha$. In their convention $\cos\theta\,P^{(2)}-\sin\theta\,P^{(1)}$, eliminating $P^{(0)}$ gives the following signs up to a **positive** rescaling and an additive scalar.

| Sign in the question | Angle | Standard FZ continuum assignment |
|---|---|---|
| $J<0$ | $\theta_{\rm FZ}=-\arctan(\sqrt5/(1+\sqrt5))$ | $\mathrm{SU}(2)_6\times\mathrm{SU}(2)_2/\mathrm{SU}(2)_8$ |
| $J>0$ | $\pi+\theta_{\rm FZ}$ | $\mathbb Z_8$ parafermions |

These are the parent models. To use their spectra one must specify the ring boundary and projection.

## 3. Exact periodic map including exchange parity

Take $t=0,1$ and height paths of length $L\ge3$ with $a_L=R^t a_0$, meaning $a_L=a_0$ for $t=0$ and $a_L=4-a_0$ for $t=1$. Here $R$ denotes height reflection. Build $M_t=\sum_i M_i$ with the same twisted extension of the heights across the seam. Let $E$ exchange the two physical chains. My spectral relation is
$$
 \left.H\right|_{E=(-1)^t}
 \ \simeq\ \left.J M_t\right|_{R=(-1)^L}. \tag{5}
$$

Define $K_t$ from the height paths into **periodic** physical paths $x_L=x_0$ by
$$
 (K_t)_{\mathbf x,\mathbf a}=s(x_0)^t\prod_{i=0}^{L-1} C_{a_i a_{i+1}}(x_i,x_{i+1}).
$$
With $T,T_t$ the respective left shifts, (1) gives
$$
 K_tR=(-1)^L K_t,\qquad K_t T_t=(-1)^t T K_t .
$$
The shift formula follows by moving one edge across the cut and changing the factor $s(x_0)^t$ to $s(x_1)^t$. Exchange $U\leftrightarrow V$ introduces a sign per edge joining 2 to 3 and, if $t=1$, an extra sign for $a_0=2$. The edge signs telescope using $-1$ on heights 3,4 and $+1$ on 0,1,2. Thus $E K_t=(-1)^t K_t$. Equation (2) intertwines a bulk summand, and the shift identity gives every seam summand as well.

For the norm one has
$$
 K_t^\dagger K_t=1+(-1)^L R. \tag{6}
$$
To check this, the two paths in an inner product must have the same height at each site up to reflection. Unless they consist entirely of 2's, rotate the initial point away from 2. Between two non-2 heights, a run of 2's lifts to alternating $U,V$ with two possible starting orientations. In an inner product these orientations have weight $1/2$ each from the exiting edge. If the reflection choices at the two ends of the run differ, the sum cancels. Consecutive non-2 heights force equal choices by adjacency. Hence only identical or globally reflected paths survive, with the sign given by (1). For the all-2 path there are two lifts when $L$ is even and none for odd $L$, also as in (6).

For completeness let $N$ be the integer-height adjacency matrix. Its reflection-even and odd eigenvalues are respectively $(d^2,d^{-2},-1)$ and $(d,-d^{-1})$ by diagonalizing the three- and two-dimensional restrictions. The dimension of the selected height subspace is
$$
 \frac{\operatorname{tr}(N^L R^t)+(-1)^L}{2}
 =\frac{D_L^2+(-1)^t D_L}{2},\qquad D_L=d^L+(-1/d)^L .
$$
The correction uses the unique reflection-fixed path of all 2's. The right side is the dimension of exchange parity $(-1)^t$ on two identical $D_L$ dimensional periodic Fibonacci paths. Thus $K_t/\sqrt2$ on its selected subspace is unitary onto this physical sector. This proves (5), with an extra crystal momentum of $\pi$ in the twisted sector relative to $T_t$.

## 4. Why the periodic parent ground state survives for the negative sign

Take even $L\ge4$. In either height space all off-diagonal entries of $M_t$ are nonnegative by (3). The allowed single-height replacements connect the space. First replace each 0 by 1 or each 4 by 3 as appropriate. Then replace all heights by 2 one at a time. Twisted neighbors obey the same rule. All these legal moves have strictly positive matrix element. Perron–Frobenius after an identity shift implies a unique strictly positive maximal eigenvector in each space. Reflection fixes it. Both sector ground energies for $J<0$ therefore survive the projection in (5).

For the ordering of the two ground energies, I obtain for all $s\ge0$
$$
 \operatorname{Tr}\exp(s M_1)\le \operatorname{Tr}\exp(s M_0) . \tag{7}
$$
These are traces over the *unprojected* height rings. To see this use a checkerboard imaginary-time product of $1+\epsilon M_i$ at alternating even and odd sites, taking the limit of $m$ two-row steps with $\epsilon=s/m$. Within a row the center replacements commute. For each update with center $b\to b'$ view the local weight as a kernel on its two neighboring heights $a,c$,
$$
 W_{bb'}(a,c)=\delta_{bb'}+\epsilon M(a,c)_{b'b}.
$$
Restrict to heights adjacent to both $b,b'$ and set the other rows and columns to zero. I claim that these kernels are positive semidefinite for small positive $\epsilon$. For unequal centers the nontrivial two-dimensional case is $1,2$ and its reflection. After dividing by $\epsilon$ its diagonal is $\sqrt2 u_{7/2}$ and its off-diagonal $u_{9/2}$. The scalars are positive. For equal centers the leading matrix is all ones. It suffices that the correction be strictly positive on the sum-zero space, by the Schur complement. For $b=1$ in the basis of differences from the first neighbor its restriction is
$$
 \begin{pmatrix}1-2\alpha+u_5&1-\alpha-u_4\\
 1-\alpha-u_4&1+\alpha/2\end{pmatrix}
$$
with positive leading entry and determinant above $0.10$ using $1.61803<d<1.61804$. For $b=2$ the orthogonal differences $(1,0,-1)$ and $(1,-2,1)$ decouple by reflection. Their quadratic forms are $4u_3$ and $4u_6+8u_5$ respectively. Other cases follow by symmetry or are scalar.

Cut the time-periodic checkerboard sum along two opposite **columns of sites**. Reflection exchanges the strips and preserves the checkerboard, since $L$ is even. At each updated site on a cut column split the kernel into its real Gram factors, using the positive square root with the outside heights fixed as indices. At nonupdates the center value is simply propagated. The cut data are the two trajectories of center heights and all the Gram indices. If needed impose adjacency at each time slice by edge indicators, which belong wholly to the respective strips. The periodic contraction is the squared norm of the strip vector in the cut data. For the twisted contraction put the twist at one cut and reflect the heights on the second side of that cut when identifying its data. Indeed the height permutation conjugates $W_{bb'}$ to $W_{\bar b\bar b'}$ and likewise their positive square roots. Gluing the permuted data therefore gives exactly the twisted kernel with the neighbor across the seam reflected. Thus the second contraction is the inner product of the same vector with its permutation on that cut. Cauchy–Schwarz and the product limit give (7).

It follows that the maximum of $M_0$ is at least the maximum of $M_1$. In particular, for $J<0$ the absolute physical ground energy is exactly the periodic parent ground energy. Counting multiplicities, the physical first gap is bounded above by both the periodic reflection-even gap and the twisted versus periodic ground-energy difference. A vanishing bound from either source would establish gap closure along the even sequence. Equation (7) alone gives no asymptotic rate, and the spatial Gram argument does not apply to $J>0$.

## 5. Equality of bulk pressures for both signs

Remove the seam interaction from each periodic Hamiltonian and also consider open paths with both endpoint heights unrestricted. In either fusion category these open-chain operators act only on the external fusion space at total charge $j$. The multiplicities in the closed and unrestricted path spaces are respectively $\operatorname{tr}N_j$ and $\sum_{a,b}(N_j)_{ab}$, by fusing all external particles first. Every trace is strictly positive. In the integer spin category they are $5,3,3,1,1$ for $j=0,\ldots,4$. In the product Fibonacci category they are products of the single-layer traces 2 and 1. Thus the two traces of the exponential of the open-chain operator differ by a factor bounded above and below by positive constants independent of length and temperature within each model.

For the comparison **between** the unrestricted models, fix starting height $a$ and terminal physical label $z$. The open product of $C$'s gives a unitary from paths starting at $a$ and ending at any $c$ with $z\in B_c$, onto physical paths starting at any $x\in B_a$ and ending at $z$. For one step this is a signed permutation or the two-by-two normalized Hadamard matrix on $a=2,z=D$. For several steps apply that unitary successively, moving the junction between the two types of path. Equation (2) intertwines the open Hamiltonians. Summing over $a,z$ weights either unrestricted trace by multiplicities between one and two. Finally restoring the seam costs at most a factor $\exp(|\beta J|\|h\|)$ in either direction by min-max. These estimates prove equality of the limiting log partition functions per site whenever either exists, and in the same way equality of the limiting ground energies per site. This is a bulk statement. A boundary projection can alter the first few gaps substantially.

## 6. Spectral tests and remaining assumptions

The standard [FZ scaling identifications, §4.2](https://arxiv.org/pdf/1611.02236) give $3/2-12/(8\cdot10)=27/20$ and $2(8-1)/(8+2)=7/5$. The exact pressure comparison transfers the thermal coefficient, which measures $c/v$, to the coupled chain for the corresponding bulk scaling theories. Equality of central charges in two proposed descriptions does not establish equality of operator content. I test that separately, without fitting a velocity.

For a periodic sequence with vacuum ground state, write $E_0(L)/L=e_\infty-B/L^2+o(L^{-2})$, $B=\pi v c/6$, and $E_j-E_0\sim2\pi v x_j/L$. Then $L(E_j-E_0)/(12B)$ probes $x_j/c$. The script estimates $B$ by minus the secant slope of the energy density against $L^{-2}$. This cancellation is sensitive to changing sectors and to subleading finite-size terms. It is a diagnostic. For the positive sign use multiples of four, since $L=6,10$ exhibit a very low extra level. For the negative sign use even sizes.

| $J$ | lengths for slope | first five ratios at the longer length |
|---|---|---|
| positive | 4, 8 | 0.10225, 0.10225, 0.13706, 0.13706, 0.27117 |
| positive | 8, 12 | 0.10591, 0.10591, 0.14155, 0.14155, 0.28175 |
| negative | 8, 10 | 0.07668, 0.08106, 0.08106, 0.11891, 0.22175 |
| negative | 10, 12 | 0.07694, 0.08182, 0.08182, 0.11984, 0.22398 |

**Positive sign.** The ordinary diagonal product of two tricritical Ising theories predicts *single*-spin fields of dimension $3/40$ in each layer, hence first ratios $0.05357,0.05357$. The observed pair instead lies close to $0.10714$. There is a natural alternative sector hypothesis. In the $\mathbb Z_8$ theory a chiral primary labeled $(l,m)$ has weight $l(l+2)/40-m^2/32$ for $|m|\le l$ and equal parities. The order-two simple current $(8,0)$ of weight two sends $l$ to $8-l$. The monodromy selection keeps even $l$. In the simple-current extension, combine paired labels and split the $l=4$ fixed points. With field identification $(l,m)\sim(8-l,m+8)$ this predicts

* $(2,\pm2)$ giving two levels with $x=0.15$,
* $(4,4)$ resolved into two levels with $x=0.20$,
* $(2,0)$ giving one with $x=0.40$.

Dividing by $7/5$ gives $0.10714,0.14286,0.28571$ with multiplicities $2,2,1$. A projection of the tricritical-Ising product followed by fixed-point resolution can also remove single-layer spin fields. These low levels do not uniquely distinguish extended theories. The test disfavors the unrestricted product in the specified periodic subsequence. In particular the tiny positive-sign gaps at $L=6,10$ should not be fitted together with $L=4,8,12$ as a single sequence.

**Negative sign.** For the proposed $\mathrm{SU}(2)_3\times\mathrm{SU}(2)_3/\mathrm{SU}(2)_6$ coset the grade-zero weights for doubled-spin labels are
$$
 h_{ab;c}=\frac{a(a+2)+b(b+2)}{20}-\frac{c(c+2)}{32}.
$$
For example $(1,1;2),(1,0;1),(0,1;1),(1,2;3)$ give diagonal dimensions $0.10,0.1125,0.1125,0.1625$, where the last field is identified with $(2,1;3)$. The next pair from $(2,0;2)$ and its exchange has dimension $0.30$. Dividing by $27/20$ predicts $0.07407,0.08333,0.08333,0.12037,0.22222$. This supports the candidate in [Antunes and Rong, §2.3](https://arxiv.org/pdf/2507.14280) for the negative sign. The parent FZ coset has a different presentation. I have not established an identity between their full branching functions after the lattice projection.

The parent critical theories and these low levels support gapless behavior for both signs on their commensurate subsequences. A proof of the full projected scaling limits would require the action of height reflection on the parent scaling states, including its twisted sectors. I have not assumed that truncating by (5) automatically preserves every conformal tower.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and one BLAS thread. [Output](check_output.txt) and [verification details](log.md). The code checks all local cells, the quantum Racah comparison, spatial Gram restrictions, the map and both translations on short rings, and then computes the low levels using the physical product matrices independently of the quotient construction.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
