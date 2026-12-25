# Identical complete endpoint records and site-pair correlations

We strengthen the block examples. All models below have exactly the same following data at every pair of times, even before the volume limit in boxes consisting of whole groups.

1. The joint two-reading distribution of **both** half-chain magnetizations at the initial and final times, including the initial values.
2. Every tracial correlation $\omega(S_i^a(u) S_j^b(v))$ for arbitrary sites, spin components and times.

The endpoint variance grows as $u^{2/3}$. Nevertheless two of the models give distinct limiting three-reading ratios at every fixed $r\ne1/2$. A third model has no limit at any such $r$. The construction retains real, time-independent, reflection-symmetric and globally $SU(2)$-invariant Hamiltonians on spin halves. It uses long-range interactions on disjoint six-site blocks. It shows what remains undetermined by these data in a larger class of quantum systems. The question for translation-invariant nearest-neighbor XXX dynamics remains open.

## 1. A controlled three-spin reflection

Take three active sites numbered $1,2,3$ and three auxiliary sites $4,5,6$. Only site 3 is on the left. A mirror copy will reverse this orientation. For an angle $\gamma$ define $F_\gamma$ on the active sites by the identity on the two polarized states and by the following same real matrix on each of the one-up and one-down subspaces, indexed by the exceptional spin position,
$$
  B_{ij}(\gamma)=\frac{1+2\cos(\gamma+\phi_i+\phi_j)}3,\qquad
        (\phi_1,\phi_2,\phi_3)=(0,2\pi/3,4\pi/3).
$$
It fixes the uniform vector. In the orthogonal complement, using the normalized cosine and sine vectors of $\phi$, the matrix is
$$
 \begin{pmatrix}\cos\gamma&-\sin\gamma\\-\sin\gamma&-\cos\gamma\end{pmatrix}.
$$
Thus $F_\gamma$ is a real symmetric involution. It commutes with global spin rotations since the raising operator connects the polarized sectors to the uniform vectors and acts between the other sectors by the all-ones matrix minus the identity.

On the auxiliary sites let $P_0$ project onto total spin $3/2$. Let $P_1,P_2$ project onto the two spin-$1/2$ summands distinguished by whether sites 4 and 5 have spin zero or one. These are real mutually orthogonal projectors summing to the identity, of ranks $4,2,2$. Set
$$
 \theta=2\pi/3,\quad c=\cos\beta=(\sqrt3-1)/2,\quad 0<\beta<\pi/2,
 \qquad \sigma\in\{-1,1\}.
$$
In particular $\cos(2\beta)=-2c$. Use the block involution
$$
 R_\sigma=I\otimes P_0+
    F_{\sigma\theta+\beta}\otimes P_1+
    F_{\sigma\theta-\beta}\otimes P_2 .                            \tag{B1}
$$
The block Hamiltonian is $\lambda R_\sigma/2$. It is rotation invariant and conserves active and auxiliary total spins separately.

For each $i,j$ the arithmetic mean over the two nontrivial branches of $B_{ij}^2$ is exactly $1/3$, independently of $\sigma$. Indeed the two arguments of the cosine have the form $z\pm\beta$ with $z$ an integer multiple of $2\pi/3$. Their mean square after the indicated affine transformation is
$$
 \frac{3+4c\cos z+2\cos(2\beta)\cos(2z)}9=\frac13.                \tag{B2}
$$
In contrast, put $m_1=B_{33}(\sigma\theta+\beta)^2$ and $m_2=B_{33}(\sigma\theta-\beta)^2$. For $\sigma=-1$ these are both $1/3$, since $z=0$ modulo $2\pi$. For $\sigma=1$ they are $1/3\pm\delta$ in some order, where
$$
 \delta=\frac{2(1-c)\sqrt{3(1-c^2)}}9>0,
$$
by evaluating at $z=4\pi/3$.

## 2. The data that coincide

First consider two readouts of both half magnetizations. At infinite temperature the probability of any pair of outcomes is the normalized trace of the product of the initial joint projection and the evolved final joint projection. Within the block these two measurements are equivalent to measuring site 3 and the total block magnetization. The latter is conserved. Both measurement projections are diagonal in the auxiliary sectors $P_a$ and in auxiliary magnetization. At either auxiliary magnetization $+1/2$ or $-1/2$, the two sectors $P_1,P_2$ each have multiplicity one. The other auxiliary magnetizations occur only in $P_0$.

Within either nonpolarized active magnetization sector the two site-3 projections are the rank-one projection on $e_3$ and its complement, up to exchange of the spin signs. In branch $a=1,2$ the transition weight from $e_3$ to itself is
$$
     |\langle e_3,e^{-i\lambda u B/2} e_3\rangle|^2
               =\cos^2(\lambda u/2)+m_a\sin^2(\lambda u/2).
$$
All other weights between the two projections are determined by this one and the ranks, by unitarity. Thus summing the two branches gives the same full outcome law by (B2), even at each fixed auxiliary and active magnetization. The remaining sectors are identical. This proves equality for one block and also for its mirror. Summing over block magnetizations proves equality for the coarse global readings, since in the two-reading trace formula each joint spectral projection of sums expands as a sum of tensor products of block projections. The statement includes the two-time probabilities conditional on any initial pair of half magnetizations of nonzero weight.

Next consider two individual sites. By rotation invariance it suffices to use $S^3$ for both. Put $Z_i=S_i^3$. For $u-v=\tau$, stationarity and the reality of (B1) give
$$
 \omega(Z_i(u)Z_j(v))=
    \cos^2(\lambda\tau/2)\,\omega(Z_i Z_j)
   +\sin^2(\lambda\tau/2)\,\omega(R_\sigma Z_i R_\sigma Z_j).
$$
The trace against the commutator term vanishes since $Z_i,Z_j$ commute. For two active sites the normalized active trace in a nontrivial branch is
$$
         \omega_{\rm act}(F_\gamma Z_i F_\gamma Z_j)
                       = B_{ij}(\gamma)^2/4 .
$$
Indeed each nonpolarized sector contributes $B_{ij}^2-1/4$ to the unnormalized trace and the two polarized states together contribute $1/2$. Apply (B2) with equal branch weights. A mixed active and auxiliary correlation vanishes because the auxiliary trace kills off-diagonal branches and the active trace of a rotated density vanishes.

For two auxiliary sites the term with both reflections is
$$
 \sum_{a,b=0}^2
     \omega_{\rm act}(F_a F_b)\,\omega_{\rm aux}(P_a Z_i P_b Z_j),
$$
writing $F_0=I$ and $F_1,F_2$ for the two active involutions in (B1). This Gram matrix is independent of $\sigma$. Its diagonal entries are one, the two overlaps with the identity are $1/2$, and the remaining off-diagonal overlap is $(1+\cos(2\beta))/2$ by multiplying the two planar reflections. Different blocks give zero by factorization. This completes the site-pair claim.

## 3. What the intermediate measurement distinguishes

Write $A$ for the left charge in one block and $P$ for the dephasing onto its magnetization eigenspaces. In the basic orientation $A=Z_3$. For the mirror the charge is the conserved block magnetization minus $Z_3$, giving the same norm formulas on operators commuting with block magnetization. Directly, with $X=R_\sigma A R_\sigma-A$,
$$
       K=\frac{\|X\|_2^2}{2}=\frac1{12},\qquad
       p_\sigma=\frac{\|(1-P)X\|_2^2}{\|X\|_2^2}
             =\frac{\sum_{a=1}^2 m_a(1-m_a)}{\sum_{a=1}^2(1-m_a)} .
$$
Indeed in each nonpolarized active sector the unnormalized squared norm of the difference of the two rank-one projections is $2(1-m_a)$ and its off-diagonal part relative to $e_3$ contributes $2m_a(1-m_a)$. There are two such sectors, active trace normalization $1/8$, and auxiliary weights $1/4$ per branch. Consequently
$$
                   p_-=\tfrac13,\qquad p_+=\tfrac13-\tfrac32\delta^2
                              =\tfrac56-\tfrac{\sqrt3}3.
                                                                    \tag{B3}
$$
For clarity, the block identity follows by expanding
$$
 D_u=A(u)-A=\tfrac12(1-\cos\lambda u)X+
              \tfrac12\sin(\lambda u)\,i[R_\sigma,A].
$$
The second operator $i[R_\sigma,A]$ has the same norm as $X$, is removed entirely by $P$, and is imaginary while $X$ is real. Thus with $T=t+s$,
$$
 V(u)=K(1-\cos\lambda u),\qquad
 W(t,s)=(1-p_\sigma)\frac{V(T)+V(|t-s|)}2+p_\sigma[V(t)+V(s)]     \tag{B4}
$$
from $W=V(T)+2\langle(1-P)D_{-t},(1-P)D_s\rangle$. These quantities add over blocks even for the global middle measurement. Indeed on any additive term the common half-chain rotation acts just by the rotation in that block. Distinct centered terms remain orthogonal after averaging over the common angle.

Use successive groups of twelve sites, six per side, each consisting of a block and its mirror with common sign $\sigma_n$ and frequency $\lambda_n=n^{-3/2}$. The Hamiltonian series and the changes $D_u$ converge in norm at each fixed time by summability of $\lambda_n$. Taking a whole-group exhaustion gives identical endpoint data for any sequence of signs. The infinite-chain site-pair functions and transfer laws therefore agree. For the transfer law one can also use the product of endpoint characteristic functions, converging since the probability of a nonzero change in any block is at most its variance and the variances sum. Unscaled absolute half magnetizations themselves are only used in finite boxes.

By a Riemann sum the common variance is
$$
 V(u)=\tfrac16\sum_{n\ge1}(1-\cos(u n^{-3/2}))
 \sim \tfrac16 u^{2/3}\int_0^\infty(1-\cos(x^{-3/2}))\,dx ,
$$
where the integrand is bounded by $\min(2,x^{-3}/2)$. Set
$$
 a=r^{2/3},\quad b=(1-r)^{2/3},\quad d=(1+|1-2r|^{2/3})/2 .
$$
For constant sign, (B4) and polarization of the three transfers give the limit
$$
                 \frac12+\frac{a-b}{2[d+p_\sigma(a+b-d)]}.        \tag{B5}
$$
Since $d<1<a+b$, (B3) gives distinct limits for every noncentral $r$.

For a single model with divergent ratios, take integers $N_k$ increasing with $N_{k+1}/N_k\to\infty$ and alternate signs on $N_k\le n<N_{k+1}$. Along $T_k=(N_kN_{k+1})^{3/4}$ the contribution of earlier groups to $W$ is $O(N_k)$, and that of later groups is $O(T_k^2/N_{k+1}^2)$ by (B4) and $1-\cos x\le x^2/2$. Both are $o(T_k^{2/3})$. Thus the two subsequences give the two different values (B5) for each fixed $r\ne1/2$.

## 4. Any one prescribed noncentral ratio

One can arrange agreement with the proposed limit at **any one** prescribed noncentral ratio in one model and disagreement in another with the very same data. The required parameter
$$
             p_*(r)=\frac{1-d}{a+b-d}
$$
lies strictly between zero and one. If it equals $p_-$ use the two constant-sign models. Otherwise choose $p_0\in(0,1)$ strictly across $p_*(r)$ from $p_-$. To every group add an identical pair of mirror blocks in both models, with the same split and an involution $F_\gamma\otimes I$ such that $B_{33}(\gamma)^2=p_0$. Such an angle exists by continuity. The preceding rank-one calculation gives $K_0=(1-p_0)/4$ and parameter $p_0$ in each new block. Use frequencies $h n^{-3/2}$ in the added pair, where $h>0$ is fixed. Their variance amplitude relative to the original pair becomes $b_0=K_0 h^{2/3}/K$ by the same Riemann sum. Thus (B5) now uses
$$
                         \frac{p_\sigma+b_0p_0}{1+b_0}.
$$
Choose $h$ so this equals $p_*(r)$ for the minus model. For the plus model it is strictly smaller. All endpoint and two-site equalities persist by factorization. The pair of Hamiltonians may depend on $r$. This is a test of logical sufficiency within the block construction, with no claim about the sign of the effect for the local XXX Hamiltonian.

The finite-block check in [check_blocks.py](check_blocks.py) uses exact integer arithmetic in the basis $1,v,v^2,v^3$ with $v=2\sin\beta$ and $v^4=12$. It checks all two-time endpoint classes, the full site-pair matrix coefficients, (B3), and the actual three-reading result $W(\pi,\pi)=p_\sigma/3$ for a single block of frequency one. Run it with Python 3 and NumPy.
