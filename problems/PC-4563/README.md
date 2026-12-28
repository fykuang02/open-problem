# Generic controlled dual unitaries with three controls have local dimension $3q^2+2q+8$

Partial result for [PC-4563](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4563). Count the phase and all local rotations. Write $d(U)$ for the real local dimension of the **full** dual-unitary set at the controlled point with blocks $U_1,\ldots,U_r\in U(q)$ after removing the swap. Let

$$
D_0=qr(q+r-1),\qquad
c_r=
\begin{cases}
r^2/2-2 & r\ \text{even},\\
(r^2-1)/2 & r\ \text{odd}.
\end{cases}
$$

**Theorem.** For generic controls, $q,r\ge3$,

$$
r q^2+2r(r-1)+2(q-2)\lfloor r/2\rfloor
\ \le\ d(U)\ \le\ D_0-(q-2)c_r .
\tag{1}
$$

Generic means outside a proper real algebraic subset of $U(q)^r$. The two bounds agree for $r=3$ for every $q$. For $(q,r)=(4,3),(5,3)$ the resulting dimensions are $64,93$. For $q=r$ the deficit from the linear count is at least $q^3/2-O(q^2)$. The argument also allows the larger wire to be the control wire.

## Comparison with earlier work

[Deschamps, Nechita and Pellegrini, Eq. (24) and Conjecture 8.1](https://arxiv.org/pdf/1509.06543) give the tangent count and conjecture the global value $D_0$. [Prosen, Table I](https://arxiv.org/pdf/2105.08022) already found varying tangent dimensions, including $45,43,41$ at $(3,3)$, $66,64$ at $(4,3)$ and $77$ at $(5,3)$. The sampled points need not be generic controls. [Cárdenes Wuttig, Sous and Sommers, supplement VI](https://arxiv.org/pdf/2612.13676) obtain global dimension $43$ for two qutrits and explicitly count $41$ parameters for embedded controls.

[Qian, #7745](https://github.com/OpenRSI-Foundation/physics-commons/issues/7745) proved generic controlled singularity, a loss of order at least $r^{3/2}$ and exact generic local dimension $41$ at $(3,3)$. I use the [quadratic commutator in that proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0e1e4b88610c0dd35f3fddcb747fbc9e7bdeaecf/problems/PC-004563-result/proof.md). The change is to keep $q-2$ complex coordinates per direction on **every** pair. A simultaneous specialization of their spectral projectors makes the sums over intermediate controls entries of ordinary matrix squares. This gives (1), including sharpness for arbitrarily large target dimension at three controls. The maximum $D(q,r)$ over all branches remains open here in general.

## 1. Linear coordinates and the quadratic equations

Write $Z$ for the block matrix after removing the swap. Both $Z$ and its block transpose must be unitary. At the block diagonal point use variations $\dot Z_{ij}=U_i B_{ij}$ and $W_{ij}=U_i^\dagger U_j$. Ordinary unitarity gives $B_{ji}^\dagger=-B_{ij}$. The two off-diagonal equations are

$$
\sum_k Z_{ik}Z_{jk}^\dagger=0,\qquad
\sum_k Z_{jk}^\dagger Z_{ik}=0 \quad (i\ne j).
$$

First multiply every block on the left by $U_i^\dagger$, which preserves both unitarities. Subtracting the equations in this frame gives at linear order $[B_{ij},W_{ji}]=0$. The diagonal equations give only skew Hermiticity of $B_{ii}$. All relative spectra are generically simple, so the linearized real dimension is $rq^2+qr(r-1)=D_0$.

Complexify the real equations. The two directed variables on each edge are then independent members of the common complex commutant of $W_{ij}$ and $W_{ji}$. Indeed the original pair is $(B,-B^\dagger)$ in that commutant, a real form of the direct sum. For any test $C$ commuting with $W_{ij}$ the trace against $C$ kills the linear part of the subtracted equation even on arbitrary displacements. Its quadratic part on the linearized space gives

$$
\sum_k \operatorname{tr} C [B_{ik}, B_{kj} W_{ji}]=0 .
\tag{2}
$$

Here $(U_i^\dagger\dot Z_{jk})^\dagger=B_{jk}^\dagger W_{ji}=-B_{kj}W_{ji}$ accounts for the common sign.

We use three dimension facts. The algebraic tangent cone has the dimension of the complex germ, an upper bound for real local dimension. This follows for the cone from the equality of the maximal-ideal Hilbert functions of the local ring and its associated graded ring. The cone lies in the zero set of (2) since these are initial equations. Cutting a cone by a linear subspace of codimension $b$ reduces dimension by at most $b$, by successive hyperplane sections through zero. Thus a codimension proved inside a linear slice is a lower bound on the codimension in the whole linearized space.

Finally, an upper bound on the dimension of a homogeneous zero set persists on a Zariski open set of coefficients. For a cone in $\mathbb C^N$ of dimension at most $d$, some linear space of dimension $N-d$ meets it only at zero, by projective dimension and generic linear section. Failure of this avoidance for that fixed space is closed by projective elimination. We use this both for coefficient limits and for genericity.

## 2. A common choice of relative eigenlines

Number the $q$ target coordinates from $0$ to $q-1$. Set $A=\operatorname{diag}(0,\ldots,q-1)$. Let $N$ be Hermitian with

$$
N_{01}=i,\qquad N_{0a}=N_{1a}=1\quad(2\le a<q)
$$

and all entries other than these and their conjugate transposes zero. Choose distinct real $x_i$ for the controls. Use the two parameters $\epsilon,\delta$ in

$$
U_i=\exp\big(i\delta(x_i A+\epsilon x_i^2 N)\big).
$$

For fixed small $\epsilon$, as $\delta\to0$,

$$
\frac{W_{ij}-I}{i\delta(x_j-x_i)}
\ \longrightarrow\ A+\epsilon(x_i+x_j)N .
$$

The limit has simple spectrum, so for small nonzero $\delta$ the relative eigenprojections $Q_{ij,a}=Q_{ji,a}$ converge to $P_a(\epsilon(x_i+x_j))$, where $P_a(t)$ is the spectral projection of $A+tN$ continuing coordinate $a$. This uses continuity of the simple spectral projections of the displayed normal matrices. Only the limiting coefficients will be used at $\delta=0$.

Take the slice

$$
B_{ii}=0,\qquad B_{ij}=\sum_{a=2}^{q-1}\xi_{ij,a}Q_{ij,a}\quad(i\ne j)
$$

and use tests $C=Q_{ij,a}$ for $2\le a<q$. Its dimension is $(q-2)r(r-1)$. In the limit $\delta\to0$, the coefficient of $\xi_{ik,b}\xi_{kj,c}$ for $k\ne i,j$ becomes

$$
\operatorname{tr} P_a(\epsilon t)
[P_b(\epsilon u),P_c(\epsilon v)],
\qquad (t,u,v)=(x_i+x_j,x_i+x_k,x_k+x_j).
\tag{3}
$$

To compute (3), choose a unit eigenvector $p_a(s)$ with coordinate $a$ real positive. For $a\ge2$ write $p_a(s)=e_a+s f+s^2g+O(s^3)$. The eigenvalue equation to first and second order gives

$$
f_0=1/a,\quad f_1=1/(a-1),\quad f_h=0\ (h\ge2),\qquad
g_0=\frac{i}{a(a-1)},\quad g_1=\frac{-i}{a(a-1)}.
$$

Indeed the linear eigenvalue shift is $N_{aa}=0$, so for $h\ne a$ one has $(a-h)g_h=(Nf)_h$. In particular $\operatorname{Im}\langle f,g\rangle=-1/[a^2(a-1)^2]$.

The trace in (3) is twice $i$ times the imaginary part of the cyclic product of the three consecutive vector overlaps. Two different labels among $2,\ldots,q-1$ have overlap $O(\epsilon^2)$, so mixed terms contain at least two such factors. For equal labels the overlap from $t$ to $u$ has imaginary part

$$
\epsilon^3(tu^2-t^2u)\operatorname{Im}\langle f,g\rangle+O(\epsilon^4),
$$

since all components along $e_a$ are real. Summing the three cyclic terms therefore gives (3) as

$$
-\frac{2i\epsilon^3}{a^2(a-1)^2}
(u-t)(v-t)(v-u)+O(\epsilon^4)
\quad(a=b=c).
$$

Divide by $\epsilon^3$ and let $\epsilon\to0$ after the first limit. The three differences multiply to $(x_k-x_j)(x_k-x_i)(x_j-x_i)$. Consequently, with $(X_a)_{ij}=(x_j-x_i)\xi_{ij,a}$ off the diagonal and zero diagonal, the limiting equations are precisely

$$
(X_a^2)_{ij}=0\quad(i\ne j),\qquad a=2,\ldots,q-1.
\tag{4}
$$

The limits are successive. Any dimension bound for (4) holds for some small nonzero $\epsilon$ in the first limit, then for some small nonzero $\delta$ in the actual slice, by the avoidance argument. Passing from this witness to generic controls needs no global labeling of eigenlines. Use the full linearized space with bases $I,W_{ij},\ldots,W_{ij}^{q-1}$ for each directed block, and the same powers for the tests in (2). They span at every simple spectrum. These full equations have polynomial coefficients in the real and imaginary parts of all controls. The slice bound applies to the full system at the witness, hence generically by the same avoidance argument. A proper algebraic exceptional set has zero Haar measure here by connectedness and real analyticity.

## 3. Dimension bound for one matrix square

Let $X$ have zero diagonal and $X^2$ diagonal. Partition indices into connected components for the undirected support ($X_{ij}\ne0$ or $X_{ji}\ne0$). Since $X$ commutes with $X^2$, on a component of size $m$ its square is $\lambda I$.

* If $\lambda=0$, a square-zero rank-$k$ matrix has image of dimension $k\le m/2$ inside its kernel. Choosing the image, then a surjection from the quotient by the image onto it, gives dimension $2k(m-k)\le\lfloor m^2/2\rfloor$. At each rank this is a single conjugation orbit by Jordan form.
* If $\lambda\ne0$, trace zero forces equal multiplicities of the two roots. Thus $m$ is even, the fixed-$\lambda$ orbit has dimension $m^2-2(m/2)^2=m^2/2$, and $\lambda$ adds one parameter.

On either orbit the diagonal map has rank $m-1$ at a connected matrix. Its derivative sends $Y$ to $\operatorname{diag}[Y,X]$. Taking matrix units for $Y$ gives multiples of coordinate differences along all support edges, spanning the traceless diagonal space. Thus imposing diagonal zero costs $m-1$ dimensions there. The upper bound per component is

$$
f(m)=
\begin{cases}
m^2/2-m+2 & m\ \text{even},\\
(m-1)^2/2 & m\ \text{odd}.
\end{cases}
$$

It is superadditive. The difference $f(a+b)-f(a)-f(b)$ is $ab+1$ for two odd arguments and $ab-2$ otherwise. Summing over any of the finitely many partitions gives at most $f(r)$. The codimension in the off-diagonal coordinates is at least $r(r-1)-f(r)=c_r$. Applying this independently to all $q-2$ copies of (4) proves the upper bound.

## 4. Matching construction

Vary all diagonal controls freely. Left and right rotations of the control wire give on each pair the two complex directions $I,W_{ij}$ in $B_{ij}$, independent for simple relative spectrum. On a matching of $\lfloor r/2\rfloor$ pairs apply Qian's two-control mixing construction simultaneously. In the common left frame of each pair diagonalize $W_{ij}$ and use an arbitrary two-by-two unitary near $\operatorname{diag}(1,w)$ separately on each eigenline of eigenvalue $w$. Transposing the control blocks transposes each of these unitaries. Undo the frame and apply the wire rotations. The eigenlines can be chosen smoothly as the diagonal controls vary. Taking the mixing angles zero recovers the varying controlled family.

The differential therefore contains every diagonal variation, the wire directions on all pairs, and $q-2$ additional complex directions on each matched pair. A nonsingular minor gives a local embedded submanifold of the lower dimension in (1). At $r=3$ this agrees with the upper bound.

## Checks and scope

Run `python -B -I -X utf8 check.py` in this directory. The exact checks expand the cyclic overlaps, test the change of variables and enumerate dimension bounds for small support partitions. They supplement the proof. No step bounds components avoiding the generic controlled locus.
