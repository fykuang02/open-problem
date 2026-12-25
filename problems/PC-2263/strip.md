# Complex rapidities and the boundary of the physical strip

The physical strip for the quasilocal charges is discussed in [Ilievski et al., Eq. (3.32)](https://arxiv.org/pdf/1603.00440#page=19). For the periodic isotropic definition [Eq. (7) of Ilievski, Medenjak and Prosen](https://arxiv.org/pdf/1506.05049#page=2) we give a direct norm estimate in the strip, the leading growth at its edges, and an exponential rate outside. We use [the channel](laxoverlap.md), [the rank probabilities](conductance.md), [the symmetric matrix in (K3)](kernel.md) and [the periodic conventions](periodic.md).

## 1. Statement and the doubled transfer matrix

Fix $s\in\{1/2,1,3/2,\ldots\}$, $t=s(s+1)$ and a complex $u$ with
$$
               d=u^2+(s+1/2)^2\ne0 .
$$
The sign convention is $x=-u$ in (P3). Denote the squared normalized physical Hilbert–Schmidt norm by $F_N=\|\mathsf X_{s,N}(-u)\|_2^2$. We will prove
$$
 \begin{array}{ll}
 |\operatorname{Im}u|<1/2\!:
    & F_N=N\,\kappa_{s,s}(\bar u-u)/|d|^2+O(e^{-cN}),\\
 |\operatorname{Im}u|=1/2\!:
    & F_N=C_* N^2+O(N),\quad C_*>0,\\
 |\operatorname{Im}u|>1/2\!:
    & cN\rho^N\le F_N\le C N^2\rho^N,\quad \rho>1 .
 \end{array}                                                       \tag{D1}
$$
The bounds are for sufficiently large $N$ at fixed $s,u$. We give $C_*$ and $\rho$ below. In particular $\lim F_N^{1/N}=\rho$ outside. Points where $d=0$ are excluded from this normalization.

Write $\lambda=1/2-iu$ and introduce a perturbation of just one transfer matrix,
$$
       Q_N(\epsilon)=d^{-N}\mathsf T_s(1/2-i\bar u)^\dagger
                                    \mathsf T_s(\lambda+\epsilon).
$$
By the auxiliary transpose identity in (P3), $\mathsf X_{s,N}(-u)=\{\partial_\epsilon Q_N(0)\}$. In the unitary normalization continued from the real axis the pair at $\epsilon=0$ is $P_s(\bar u)^\dagger P_s(u)$ with compatible roots. The expression for $Q_N$ avoids any square-root choice. The maps in (P4) now come from expanding
$$
            X\ \longmapsto\ d^{-1}(u-iK)X(u+iK+i\epsilon)
                         =\sum_{b=0}^3\sigma^b\otimes T_b(\epsilon)X,
                \qquad \sigma^0=1.                                \tag{D2}
$$
Here $K=1/2+\boldsymbol\sigma\cdot\mathbf T$, and on the right $T_b(\epsilon)$ denotes a map on $\mathcal H=\operatorname{End}(V_s)$. In particular $T_b(0)=\mathcal T_{s,b}(u)$ from (X3) by polynomial continuation of the numerators. Differentiation adds left multiplication by $(iu+K)/d$.

Use the completely positive map on $\operatorname{End}(\mathcal H)$ given by
$$
            \Phi_\epsilon(Y)=\sum_b T_b(\epsilon)Y T_b(\epsilon)^\dagger .
$$
The dagger here is the true adjoint, including conjugation of both complex parameters. By (P4), summing the squared absolute coefficients of all words, then removing the all-identity word, gives
$$
 F_N=\left.\partial_\epsilon\partial_{\bar\epsilon}
       \left(\operatorname{Tr}\Phi_\epsilon^N-
                   |\operatorname{Tr}T_0(\epsilon)^N|^2\right)\right|_0. \tag{D3}
$$
Both traces are ordinary linear-map traces. Derivatives in $\epsilon,\bar\epsilon$ extract the coefficient of $\epsilon\bar\epsilon$.

The rotation-invariant subspace of $\operatorname{End}(\mathcal H)$ is spanned by the rank projectors divided by their dimensions. On these basis elements write the matrix in row convention, with input rank $l=0,\ldots,2s$. By (X3), (Y3) and the derivative of (D2) its only entries are
$$
 \begin{aligned}
 R^{\rm all}_{ll}(\epsilon)
 &=\frac{|d-c_l/2+(iu+1/2)\epsilon|^2+c_l|-iu+\epsilon/2|^2}{|d|^2},\\
 R^{\rm all}_{l,l-1}(\epsilon)&=\frac{|l+1+\epsilon|^2 A_l}{|d|^2},\qquad
 R^{\rm all}_{l,l+1}(\epsilon)=\frac{|-l+\epsilon|^2 B_l}{|d|^2},
 \end{aligned}                                                     \tag{D4}
$$
where $c_l=l(l+1)$ and
$$
 A_l=\frac{l((2s+1)^2-l^2)}{4(2l+1)},\qquad
 B_l=\frac{(l+1)((2s+1)^2-(l+1)^2)}{4(2l+1)} .
$$
Indeed within rank $l$ the vector left multiplier is half the commutator, giving the $\epsilon/2$ in the diagonal. Between different ranks it simply adds $\epsilon$ to the coefficients of the left multiplier. Write $R_\epsilon$ for the positive-rank submatrix, $R=R_0$, and $\rho$ for its Perron eigenvalue. It is irreducible and nonnegative. By (K3) applied to the pair $\bar u,u$, and $C=\operatorname{diag}(c_l)_{l>0}$,
$$
  2|d|^2 C^{-1}(1-R)
        \quad\text{is diagonally similar to}\quad
        H-4(\operatorname{Im}u)^2 1 .                             \tag{D5}
$$
For equal spins the eigenvalues of $H$ are $1^2,2^2,\ldots,(2s)^2$. More explicitly, if the positive diagonal similarity is $D$, then $D(1-R)D^{-1}$ equals $C$ times the symmetric matrix on the right divided by $2|d|^2$. A further similarity by $C^{-1/2}$ gives a symmetric congruence of that matrix. Thus $1-\rho$ is positive, zero, or negative according as $|\operatorname{Im}u|$ is less than, equal to, or greater than $1/2$.

## 2. Decay in the strip

If $\rho<1$, the sum in (P1) is still exponentially small. Indeed, for a normalized rank projector the squared norm on positive ranks after $k$ steps is the row sum of $R^k$, by covariance and (D4). Linearity and the invariant quadratic form argument of (P1) then give the bound for every input. This proof does not require an isometry at complex $u$.

Consequently the cyclic anchor argument of (P4)–(P5) applies directly to $\partial_\epsilon Q_N(0)$. The marked map on the identity gives $(iu+1/2+M)/d$. Its scalar term drops out after removing the trace, and its vector term gives $\sqrt t/d$ times the cyclic anchor. Tails on either side of a common-anchor pairing are exponentially small by (P1), since each final absorption uses a bounded map and powers on positive ranks have summable squared norms. For any two spins and rapidities in the strip one obtains
$$
 \frac1N\langle \mathsf X_{s,N}(-u),\mathsf X_{S,N}(-v)\rangle
       =\frac{\kappa_{s,S}(\bar u-v)}{\bar d\,d'}+O(e^{-cN}),
        \qquad d'=v^2+(S+1/2)^2 .                                 \tag{D6}
$$
The mixed rank sum is absolutely convergent by Cauchy–Schwarz. Its evaluation is the same finite resolvent in (K2)–(K4) with parameters $\bar u,v$, since those mixed entries are rational in the first conjugated argument and the second argument. Equivalently the two-variable identity continues from the real axes, with the two arguments treated independently. The denominators are nonzero since $|\operatorname{Im}(\bar u-v)|<1$. This proves the first line of (D1).

## 3. Control of the other rotation sectors at and outside the edges

Now assume $|\operatorname{Im}u|\ge1/2$, so $u\ne0$ and $\rho\ge1$. We show that the restriction of $\Phi_0$ to the complement of the invariant subspace has spectral radius strictly below $\rho$. This is needed since (D3) is a trace over *all* sectors.

Let $B_b$ denote the positive-rank diagonal blocks of $T_b(0)$, as in (P1). They act irreducibly on the positive-rank space. Indeed $B_0$ is scalar on each rank with distinct values $h_l=1-c_l/(2d)$, so any common invariant subspace splits by ranks. Within each positive rank the diagonal parts of $B_1,B_2,B_3$ are the spin generators times $-iu/d$, so the subspace contains that entire rank if it meets it nontrivially. The nonzero adjacent blocks in (D4) connect all positive ranks.

For $\Psi(Y)=\sum_b B_b Y B_b^\dagger$ the positive-rank matrix $R$ supplies a positive definite right eigenmatrix $G$ at $\rho$ and a positive definite left eigenmatrix at the same eigenvalue, both scalar on each rank. This follows from the two strictly positive Perron vectors and rotation covariance, using normalized projectors for the right and the dual basis for the left. Set $K_b=\rho^{-1/2}G^{-1/2}B_bG^{1/2}$. The new map $\Psi_1(Y)=\sum_b K_b Y K_b^\dagger$ is unital, with a faithful invariant state, and is a contraction in operator norm.

For completeness, if $\Psi_1(Y)=\zeta Y$ with $|\zeta|=1$, then
$$
 \sum_b(K_bY-\zeta YK_b)(K_bY-\zeta YK_b)^\dagger
                       =\Psi_1(YY^\dagger)-YY^\dagger .
$$
The faithful invariant state annihilates the right side, so $K_bY=\zeta YK_b$ for all $b$. In particular fixed points are scalar by irreducibility. The identity implies that $YY^\dagger$ is fixed, so a nonzero $Y$ is invertible. Since $G$ commutes with $B_0$, the eigenvalues of $K_0$ are $h_l/\sqrt\rho$ with distinct multiplicities $2l+1$. At least one is nonzero, including when $s=1/2$ since $u\ne0$. Similarity of $K_0$ and $\zeta K_0$ then forces $\zeta=1$. Bounded powers exclude a Jordan block there. This proves simplicity and strict dominance of $\rho$ for $\Psi$.

In the triangular decomposition of $\Phi_0$ the other three diagonal blocks have eigenvalues $1$, $h_l$ and $\bar h_l$, with multiplicities. For positive $l$,
$$
           |h_l|^2< R_{ll}\le\rho
$$
by (D4) and $u\ne0$. The scalar eigenvalue 1 lies in the rotation-invariant sector, as does the Perron eigenvalue of $\Psi$. When $\rho=1$, the two occurrences there already exhaust the algebraic multiplicity in the full matrix. This proves the required strict separation on the complement, even at the edge. That complement is preserved for all $\epsilon$ by covariance.

## 4. The leading growth

Put $p=4t/(3|d|^2)$, $q=t/|d|^2$. In (D3) the complement just controlled contributes $O(r^N)$ for some $0<r<\rho$. Indeed a strict gap at zero controls powers by a contour inside the circle of radius $r$, also for small independent perturbations of $\epsilon,\bar\epsilon$, and hence controls the indicated derivatives. The all-rank-zero path contributes
$|1+(iu+1/2)\epsilon/d|^{2N}$.
It cancels the rank-zero term in the squared identity-word trace. All other terms in that trace and its indicated derivative are $O(r^N)$ after increasing $r$ if needed, since $|h_l|<\sqrt\rho$ and $\rho\ge1$.

In the trace of (D4) a path visiting both zero and positive ranks must use $0\to1$, of weight $q|\epsilon|^2$. Hence it can use that edge only once in the mixed derivative. There are $N$ choices for that step, followed by $k$ positive-to-positive steps, a $1\to0$ step of weight $p$ at zero perturbation, and the remaining steps at zero rank. We obtain
$$
 F_N=
 \left.\partial_\epsilon\partial_{\bar\epsilon}
                      \operatorname{Tr} R_\epsilon^N\right|_0
       +Npq\sum_{k=0}^{N-2}(R^k)_{11}+O(r^N).                    \tag{D7}
$$
The matrix $R$ has a positive diagonal and is irreducible. Its simple dominant eigenvalue has a real-analytic continuation $\rho(\epsilon)$ near zero. Set $a=\partial_\epsilon\log\rho(\epsilon)|_0$ and $b=\partial_\epsilon\partial_{\bar\epsilon}\log\rho(\epsilon)|_0$. The first term in (D7) is
$$
                   \rho^N(N^2|a|^2+Nb)+O(r^N)
$$
by spectral separation. Let $\Pi$ denote the Perron projector of $R$. Its $11$ entry is strictly positive. When $\rho=1$, summation in (D7) gives $C_*=|a|^2+pq\,\Pi_{11}>0$. When $\rho>1$, the summation is
$\Pi_{11}\rho^{N-1}/(\rho-1)+o(\rho^{N-1})$.
For the lower bound in this case the first term of (D7) is nonnegative separately. Every closed-path weight in $\operatorname{Tr} R_\epsilon^N$ is a finite sum of squared moduli of polynomials in $\epsilon$, by (D4). The mixed derivative at zero is therefore a sum of squared moduli of their linear coefficients. This proves the remaining lines of (D1), including the edge coefficient and the exponential rate outside.

## 5. Explicit edge coefficient

For $|\operatorname{Im}u|=1/2$, put $n=2s+1$. The coefficient in (D1) simplifies to
$$
 C_*=\frac{t+
      |(iu+1/2)\bar d+(\operatorname{Im}u-1/2)n^2/2+1/2|^2}{|d|^4}.
                                                                    \tag{D8}
$$
Indeed $\widehat R=C^{-1}RC$ with $C=\operatorname{diag}(c_l)$ is row stochastic at the edge. Its off-diagonals are
$$
 \widehat R_{l,l+1}
 =\frac{c_l(l+2)(n^2-(l+1)^2)}{4|d|^2(2l+1)},\qquad
 \widehat R_{l,l-1}
 =\frac{c_l(l-1)(n^2-l^2)}{4|d|^2(2l+1)} .
$$
Their sum is $c_l(n^2-2-c_l)/(4|d|^2)=1-R_{ll}$. Detailed balance holds with $\pi_l=(2l+1)/(n^2-1)$, so $\Pi_{11}=\pi_1=3/(4t)$ and $pq\,\Pi_{11}=t/|d|^4$.

The derivative $a$ is $\sum_l\pi_l\sum_h (C^{-1}\partial_\epsilon R_\epsilon C)_{lh}|_0$, by the left and right Perron vectors of $\widehat R$. The diagonal contributes
$$
 \frac{(iu+1/2)\bar d+(\operatorname{Im}u-1/4)n^2/2}{|d|^2},
$$
using $\sum_l\pi_l c_l=n^2/2$. Pair the up step $l\to l+1$ with its reverse. Their logarithmic derivatives are $-1/l$ and $1/(l+2)$, so the total off-diagonal contribution equals
$$
 -\frac{1}{2|d|^2(n^2-1)}
      \sum_{k=2}^{n-1}k(n^2-k^2)=-\frac{n^2-4}{8|d|^2}.
$$
Combining the two expressions for the derivative gives (D8). The two edges need not have the same coefficient, since the defining derivative in (D2) acts on only one transfer matrix.
