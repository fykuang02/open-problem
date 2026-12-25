# A logarithmic lower bound on the lifetime of a quantum spin helix

Partial solution to [Physics Commons PC-3309](https://openrsi.foundation/openrsi-physics/commons/p/PC-003309/). The statement concerns the fully polarized product helix of the spin-$1/2$ nearest-neighbor isotropic chain. The result below is a one-sided bound. It does not establish a matching upper bound or the relaxation profile.

## 1. Result

Use $S^a=\sigma^a/2$, $H=J\sum_j\mathbf S_j\cdot\mathbf S_{j+1}$ with $J\ne0$, and time $\tau=|J|t/\hbar$. Initially the spin at $j$ points along $\mathbf n_j=(\sin qj,0,\cos qj)$, with $q=2\pi/\lambda$. Write $C$ for twice the spatial average of $\mathbf n_j\cdot\langle\mathbf S_j\rangle$, in the thermodynamic limit. Use natural logarithms. Define

$$
d=1-\cos q,\qquad A=(1+\cos q)/2,\qquad u=\sqrt{d/A},\qquad
\varphi=(1+\sqrt5)/2,\qquad K=(8+\varphi)/5 .
$$

**Theorem.** For $0<q\le 1/2$ and every real $\tau$,

$$
0\le 1-C(q,\tau)\le
2u\left[\left((1+13/K)e^{Kd|\tau|/2}-13/K\right)^2-1\right]
\le 128u\,e^{Kd|\tau|}. \tag{1}
$$

In particular $C(q,T/q^2)\to1$ uniformly on compact $T$ intervals. For *any* fixed $-1<h<1$, put $\tau_h=\inf\{\tau\ge0:C(q,\tau)\le h\}$, with value $+\infty$ if the set is empty. Then

$$
\tau_h\ge \frac{1}{Kd}\log\frac{1-h}{128u},\qquad
\liminf_{q\downarrow0}\frac{q^2\tau_h}{\log(1/q)}
\ge \frac{10}{8+\varphi}. \tag{2}
$$

In the question's wavelength units this gives

$$
\liminf_{\lambda\to\infty}
\frac{|J|t_{1/2}}{\hbar\,\lambda^2\log\lambda}
\ge \frac{10}{4\pi^2(8+\varphi)}.
$$

Thus the ratio to $\lambda^2$ diverges. This rules out a finite quadratic coefficient. A dynamical exponent of two defined by a ratio of logarithms would still be possible. The constants in (1) are conservative, so the estimate can be vacuous at experimentally accessible wavelengths.

**Mechanism.** In a frame following the initial spiral, the contrast loss counts down spins. A direct bound on a pair flip costs the square root of their density. Conservation of exchange energy also controls the probability that neighboring spins form a singlet in this frame. That control lets us average pair flips over a block. The resulting rate is at most proportional to the density plus a term that vanishes with the pitch. Growing from this small initial scale to order one takes at least a logarithmic factor longer than $q^{-2}$.

## 2. Exact bond identities

Work first on a periodic ring of length $L$ with $qL\in2\pi\mathbb Z$, large enough for all the blocks below. Pull the state back by $U=\prod_j\exp(-iqj S_j^y)$. It starts all up, and the transformed Hamiltonian is translation invariant. Put $X=S^x$, $Y=S^y$, $Z=S^z$, $a=X+iY=|\uparrow\rangle\langle\downarrow|$, $D=1/2-Z=a^\dagger a$. Let $c=\cos q$, $s=\sin q$. The bond of $U^\dagger H U/J$ is

$$
c\,\mathbf S_0\cdot\mathbf S_1+dY_0Y_1+s(X_0Z_1-Z_0X_1).
$$

After summing translates, the last parenthesis can be replaced by $F_X=D_0X_1-X_0D_1$ since the linear terms telescope. Define $F_Y$ in the same way. All averages below are in the evolving rotated state. Write

$$
n=\langle D_0\rangle,\quad b_r=\langle D_0D_r\rangle,\quad
p_r=n-b_r,\quad R_r=\langle a_0a_r\rangle,\quad
e_r=\langle P^-_{0,r}\rangle ,
$$

where $P^-=|\sigma\rangle\langle\sigma|$ projects onto
$|\sigma\rangle=(|\uparrow\downarrow\rangle-|\downarrow\uparrow\rangle)/\sqrt2$.
Omit subscript 1 at separation one. In particular $C_L=1-2n$, $p+b=n$ and $p_r$ is the probability of **one specified** orientation of the mixed pair. Translation invariance makes the two orientations equiprobable.

Let $B=|\sigma\rangle\langle\downarrow\downarrow|$, $w=\sqrt2\,s\langle B\rangle/d$, $x=\sqrt{Ae/d}$. Directly,

$$
\mathbf S_0\cdot\mathbf S_1=1/4-P^-_{0,1},\quad
\operatorname{Re}\langle a_0^\dagger a_1\rangle=p-e,\quad
\langle Y_0Y_1\rangle=(p-e-\operatorname{Re}R)/2,
$$

$$
F_X=-(B+B^\dagger)/\sqrt2,\qquad F_Y=i(B-B^\dagger)/\sqrt2 .
$$

The conserved energy per bond in units of $J$ equals $c/4$. Also, with $N=\sum_jD_j$, one has $[a_j,N]=a_j$ and $[B,N]=B$. The energy and the commutator $i[U^\dagger H U/J,N]/L$ therefore give

$$
x^2=(p-\operatorname{Re}R)/2-\operatorname{Re}w,\qquad
\operatorname{sgn}(J)\,\dot n/d=\operatorname{Im}R+\operatorname{Im}w . \tag{3}
$$

Here and below a dot means differentiation with respect to $\tau$. Since $s^2=2dA$ and $|\langle B\rangle|^2\le eb$,

$$
|w|\le2x\sqrt b,\qquad
x\le\sqrt b+\sqrt{b+(p+|R|)/2}. \tag{4}
$$

The second inequality follows by completing the square in $x$. Crucially, $\sqrt e=u x$ involves the singlet probability **in the rotated frame**. This probability may evolve subject to the energy constraint in (3).

## 3. A second bound on the odd bond term

For any unit transverse direction $V=X\cos\alpha+Y\sin\alpha$, translation invariance gives

$$
\langle F_V\rangle=\langle(D_{-1}-D_1)V_0\rangle.
$$

On the two outer spins $D_{-1}-D_1$ interchanges the singlet and the symmetric one-down triplet up to sign, and kills the two parallel states. The triplet probability is $2p_2-e_2$. Since $\|V_0\|=1/2$, the two matrix elements together have absolute expectation at most $\sqrt{e_2(2p_2-e_2)}$. Also,

$$
P^-_{-1,1}\le 2(P^-_{-1,0}+P^-_{0,1}) .
$$

Indeed, in the one-down sector this follows from $|v_{-1}-v_1|^2\le 2(|v_{-1}-v_0|^2+|v_0-v_1|^2)$ for the three amplitudes. Spin reversal covers the two-down sector, and both sides vanish on the remaining sectors. Hence $e_2\le4e$. Maximizing over $\alpha$ gives

$$
|w|^2=(s/d)^2(\langle F_X\rangle^2+\langle F_Y\rangle^2)
\le 16x^2p_2 .
$$

Set $v=\min(b,4p_2)$ and $f=(p-\operatorname{Re}R)/2$. Together with (3) and (4) this gives

$$
|w+2v|^2\le4v(v+f),\qquad
|\operatorname{Im}w|\le2v+f .
$$

For $v>0$, $v+f\ge0$ and the last step is the arithmetic-geometric mean inequality. For $v=0$, $w=0$ and $f=x^2\ge0$. Applying Cauchy–Schwarz to $|\operatorname{Im}R|-\operatorname{Re}R/2$ yields

$$
|\dot n|/d\le 2v+p/2+(\sqrt5/2)|R| . \tag{5}
$$

Only the modest improvement of the coefficient in (2) above one requires the three-site argument. Taking $v=b$ in (5) already suffices to rule out a finite quadratic coefficient.

## 4. The pair estimate

We show that $|R|$ can exceed $p$ only by a controlled amount. The two-spin density matrix alone would allow a term of order $\sqrt n$. We use many overlapping bonds of the same state.

For $k\ge1$ with the indicated sites distinct, let $T_k=\sum_{j=1}^k a_{-j}$ and $Q_k=\sum_{j=1}^k D_{-j}$. Translation invariance telescopes the differences,

$$
R_{k+1}-R=\langle T_k(a_1-a_0)\rangle,\qquad
b_{k+1}-b=\langle Q_k(D_1-D_0)\rangle .
$$

Denote the state vector by $\psi$. Both $\|T_k\psi\|$ and $\|Q_k\psi\|$ are bounded by $k\sqrt n$ by the triangle inequality. Moreover $\|T_k^\dagger\psi\|^2\le k^2 n+k$ since $[T_k,T_k^\dagger]=\sum_{j=1}^k(1-2D_{-j})$. On sites $0,1$,

$$
a_1-a_0=\sqrt2\big(|\uparrow\uparrow\rangle\langle\sigma|-|\sigma\rangle\langle\downarrow\downarrow|\big).
$$

In each matrix element put the singlet projector on one side and move the spectator sum to the other side, which is allowed by disjoint support. For the two terms the resulting bounds, before the factor $\sqrt2$, are $\sqrt e\,\|T_k^\dagger\psi\|$ and $\sqrt e\,\|T_k\psi\|$. The same argument for $D_1-D_0$ uses $Q_k$ twice. Thus

$$
|R_{k+1}-R|\le\sqrt{2e}(2k\sqrt n+\sqrt k),\qquad
|p_{k+1}-p|\le 2k\sqrt{ne}. \tag{6}
$$

The square root of $k$ here is important. Simply summing bounds on individual differences would pay $k$ for the vacuum fluctuations.

Take a block of $m+1$ consecutive sites for an integer $m\ge1$ and put $T=\sum_{i=1}^{m+1}a_i$. By Cauchy–Schwarz and $a_i^2=0$,

$$
\left|\sum_{i\ne j}R_{|i-j|}\right|=|\langle T^2\rangle|
\le \tfrac12\langle T^\dagger T+TT^\dagger\rangle
= \tfrac{m+1}2+\sum_{i\ne j}(p_{|i-j|}-e_{|i-j|}).
$$

Divide by the number $m(m+1)$ of ordered **distinct** pairs, drop the nonpositive singlet terms and use (6) on both sides. The largest separation is $m$, so the largest $k$ in (6) is $M=m-1$. This yields

$$
|R|\le p+\frac1{2m}+
\left[(2+2\sqrt2)M\sqrt n+\sqrt{2M}\right]\sqrt e . \tag{7}
$$

For $m=1$ both distance errors vanish, as they should.

## 5. Closing the estimate

At each time put $y=\sqrt{n+u}$ and take $m=\lceil1/(4\sqrt u\,y)\rceil$. A ring of length at least $\max(4,2+\lceil1/(4u)\rceil)$ suffices at every time. No derivative of the block length is taken. We have
$1/(2m)\le 2\sqrt u\,y$, $M\sqrt n\le1/(4\sqrt u)$, $M\le1/(4u)$, and $\sqrt e=ux$. Consequently (7) gives

$$
|R|\le p+2\sqrt u\,y+2\sqrt u\,x ,
$$

since $(2+2\sqrt2)/4+1/\sqrt2<2$. Insert this in (4) and use $b+p=n$, $\sqrt u\le y$. Then
$x\le y+\sqrt{2y^2+yx}$, so $x/y\le (3+\sqrt{13})/2<7/2$. This proves

$$
|R|\le p+9\sqrt u\,y,\qquad |p_2-p|\le2\sqrt{ne}\le7\sqrt u\,y , \tag{8}
$$

where the second estimate uses (6), $n\le1$ and $u\le1$.

Use $2\min(b,4p_2)\le K b+(8-4K)p_2$ by convexity of the weighted average, and $8-4K=K-\varphi\ge0$. Combining (5) and (8),

$$
|\dot n|/d\le K n+\left[7(K-\varphi)+9\sqrt5/2\right]\sqrt u\,y
\le K n+13\sqrt u\,y .
$$

In particular $|\dot y|\le (d/2)(K y+13\sqrt u)$. Integrating from $y(0)=\sqrt u$ gives (1) for $C_L$ since $1+13/K<8$. Using $v=b$ throughout would give the same argument with $K=2$.

## 6. Order of limits

The estimates are uniform in the ring length. For clarity, a direct local-limit argument suffices. Use the translation-invariant rotated bond from Section 2 for any real $q$ on a ring. For a commensurate pitch this is the original problem after rotation. In other cases it amounts to closing the laboratory chain with a twisted boundary. The boundary has no effect on the infinite chain at fixed time.

Indeed, every bond has norm at most $3/4$ before dropping the telescoping term. Starting with an observable on $\ell$ consecutive sites, at commutator step $j$ at most $\ell+j$ bonds can touch the interval produced by a given preceding sequence of bonds. Each commutator multiplies its norm by at most $3/2$. Thus the series for time $a$ is bounded in units of the observable norm by

$$
\sum_{k\ge0}\frac{(3|a|/2)^k}{k!}\prod_{j=1}^k(\ell+j),
$$

which converges for $|a|<2/3$ uniformly in volume. Each fixed truncation is local and independent of a distant seam. Iterate finitely many such short steps to any fixed time, approximating each step by a local truncation to arbitrarily small norm error. Exact time evolution preserves the norm of previously accumulated errors. This proves the fixed-time limit and boundary independence for local expectations in the all-up state. For open-chain spatial averages the fraction of sites within any fixed truncation distance of the boundary vanishes. In the rotated rings the average already equals the one-site expectation by translation invariance.

Take this limit for each fixed $q,\tau$ in (1). Only then let $q$ decrease, evaluating the infinite-chain inequality at the desired $q$-dependent times. Since $d\sim q^2/2$ and $u\sim q/\sqrt2$, (2) follows immediately. No convergence of finite-volume first-passage times, monotonicity, or assumption of eventual relaxation is required.

## 7. Relation to prior work

- [Gopalakrishnan and Vasseur, p. 14](https://arxiv.org/pdf/2305.15463) describe the missing calculation for spirals at the Heisenberg point. The argument at the end of [Hydrodynamic relaxation of spin helices, pp. 4–5](https://arxiv.org/pdf/2211.03725) estimates a crossing time for strings whose length is of order the wavelength. A crossing time alone does not establish a fixed loss of contrast on that scale.
- [Hild et al., supplement, Fig. 8 and the following discussion](https://arxiv.org/pdf/1407.6934) relate finite-wavelength numerical and spin-wave results to quadratic scaling. [Popkov, Žnidarič and Zhang, Eqs. (34) and (40)](https://arxiv.org/pdf/2303.16632) give a short-time expansion and a half-decay approximation. Short-time curvature need not control a fixed contrast loss at diverging times. In our conventions $1-C=d^2\tau^2/4+O(\tau^4)$ at fixed pitch. Indeed the only nontrivial action of the summed Hamiltonian on the vacuum creates an adjacent down pair with amplitude $-d/4$ on each bond. These states are orthogonal for $L\ge 3$, each adds two down spins, and reality gives evenness in time.
- [Jiang et al., Fig. 2(b)](https://arxiv.org/pdf/2508.17535) obtain an effective inverse exponent near 0.45 on a finite system. Finite ranges cannot decide the limit in (2). The bound neither extrapolates that fit nor excludes a higher power of the wavelength.
- [Bhowmick, Bulchandani and Ho, Sec. V and Appendix D](https://arxiv.org/pdf/2505.05435) analyze unstable modes and exponential growth in a large-spin approximation. This offers useful context for slow growth out of small fluctuations. Our argument does not assume any linearized dynamics or infer a matching rate from those modes.

The literature search was targeted. No claim of priority or of independent peer review is made.
