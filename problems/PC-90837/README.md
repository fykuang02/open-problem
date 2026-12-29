# A triplet-enhanced rectangular gap test for the Heisenberg ring

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90837](https://openrsi.foundation/openrsi-physics/commons/p/PC-090837/) · Analytic criterion and a conditional spin-one bound

For the periodic antiferromagnetic Heisenberg Hamiltonian of the card, write $Z(n,t)=\mathrm{Tr}\,\exp(-tH_n)$ and let $\gamma_m$ denote the full spacing. The first result applies to **every spin**, with $n\ge4$ even and $t>0$:

$$
\boxed{\quad Z(n,t)^4/Z(2n,2t)\le3/2
\quad\Longrightarrow\quad
\inf_{m\ge n,\ m\ {\rm even}}\gamma_m>3/(10t).\quad}
$$

[Chen #9804, XII.4](https://github.com/Schuture/physics-commons-solutions/blob/bc2b4b1bed1bb4e2188ae203d890a50bebcd16bc/swarm/PC-90837/proof/12-gap.md) requires the log of this ratio to be at most $1/200$, with a better gap constant $\log2$ for that smaller input. The new test tolerates considerably larger initial errors. It does not rely on the large-spin comparison in that work.

Second, **assuming the two spin-one numerical inputs** from [Lu, Eq. S35](https://arxiv.org/pdf/2611.11049#page=14), the argument gives

$$
\inf_{m\ge36,\ m\ {\rm even}}\gamma_m(1)>4/25=0.16.
$$

I do not re-certify the input trace enclosures. The [CertifiedGaps table](https://sirui-lu.com/CertifiedGaps/leaderboard.html) consulted for comparison listed 0.1501 from length 56. This note gives an arithmetic implication, without asserting a new certified record. Neither result establishes that the criterion holds for an infinite set of integer spins. Neither reaches a milestone on the problem card.

## 1. The two multiplicities

Define inverse purities minus one

$$
p(n,t)=Z(n,t)^2/Z(n,2t)-1,\qquad
q(n,t)=Z(n,t)^2/Z(2n,t)-1.
$$

In time the weights are eigenvalues of $\exp(-tH_n)$. In space use the finite checkerboard limit of [#9804, XXVI](https://github.com/Schuture/physics-commons-solutions/blob/bc2b4b1bed1bb4e2188ae203d890a50bebcd16bc/swarm/PC-90837/proof/26-checkerboard.md), where $Z(n,t)$ is the limit of $\mathrm{tr}\,K^{n/2}$ with one positive semidefinite matrix $K$ for all even lengths at a fixed time discretization. I use its finite matrix construction, the temporal triplet argument of [XIII.1](https://github.com/Schuture/physics-commons-solutions/blob/bc2b4b1bed1bb4e2188ae203d890a50bebcd16bc/swarm/PC-90837/proof/13-sectors.md) and the two-eigenvalue inequality at the beginning of [§L.1](https://github.com/Schuture/physics-commons-solutions/blob/bc2b4b1bed1bb4e2188ae203d890a50bebcd16bc/swarm/PC-90837/proof/50-pinching.md). Here is the relevant reasoning to make the use of symmetry in *space* explicit.

In either direction work in signed strand coordinates. Use $2S$ spin-half strands per physical site, with the symmetric projection on each group. In space the checkerboard has $2J$ groups around the time circle, where $J$ is the number of pairs of layers. Its matrix is $K=E^t FF^t E$ (superscript $t$ here means transpose). In the two alternating pairings, $E,F$ are built from group symmetrizers and

$$
(\psi\psi^t+cI)^{1/2}=\sqrt c\,I+
(\sqrt{c+2}-\sqrt c)\,\psi\psi^t/2,\qquad \psi=|01\rangle+|10\rangle,\qquad c>0.
$$

This is the realignment of the Marshall-signed gate, with scalar factors as in XXVI.1–3. Conjugating **every odd group** by $\mathrm{diag}(1,-1)$ on each strand turns the rank-one direction on every paired edge into a singlet in *both* pairings. Group symmetrizers are unchanged. Hence $K$ in this gauge commutes with the common $SU(2)$ action. This diagonal change preserves the occupation sectors. There are an even number of strands so the multiplets have integer spin.

For precision, the following is the finite-matrix step. In the signed gauge the positive semidefinite matrix $D$ (the projected heat operator in time or $K$ in space) preserves occupation, has nonnegative entries and has stable symbol $\sum_{A,B}D_{AB} x^A y^{B^c}$. Stability means nonvanishing with every variable in the upper half-plane, allowing the identically zero polynomial separately. These properties follow from XIII.1 and XXVI.2. In particular products contract intermediate variables by extracting their squarefree full monomial in a product of symbols. The pair factors are nonnegative multiples of $I+c'\psi\psi^t$, and their symbols as well as those of pair averages are stable quadratics. Products and limits give the symmetrizers and the time evolution.

Let $\lambda_j$ be the largest eigenvalue in charge $j$ measured from half-filling, and $\nu_0$ the second at zero. The §L.1 estimate is

$$
\nu_0\le(\lambda_{-1}\lambda_1)^{1/2}.
$$

To recall its proof, first ensure positive entries on a nonzero slice by congruence with products of near-identity pair averages as in XXV.1, then pass to the limit. Apply the exchange-minor bound of XIII.1 to $D^k$. For half-filled configurations $A,A'$ differing by a single exchange the principal two-by-two minor is at most $2(\lambda_{-1}\lambda_1)^{k/2}\lambda_0^k$. Indeed the Hessian determinant for the remaining four-variable quadratic after coefficient extraction gives $(\sqrt{d_A d_{A'}}-c_*)^2\le d_{A\cup A'}d_{A\cap A'}$ for diagonal entries $d$ and off-diagonal entry $c_*$. If $\nu_0>0$, some exchange has different ratios of second to positive first eigenvector by connectivity. Spectral expansion bounds that minor below by a fixed positive constant times $(\lambda_0\nu_0)^k$. Taking roots gives the estimate.

By the rotation symmetry, every nontrivial multiplet contributes at charges $0,\pm1$, and $\lambda_{-1}=\lambda_1$. All eigenvalues occur at zero charge. If the top eigenvalue is simple, the next is $\lambda_1$ and is attained at least three times in the full spectrum. If the top is repeated, the same inequality forces at least a triplet there. In either case the **largest pair product among distinct indices** is attained at least three times. A rank-one list needs no bound. The argument works for every finite checkerboard before taking limits, and for the actual heat matrix by its strand embedding.

## 2. The moment maps

For a list of nonnegative weights put $M_j=\sum_i w_i^j$ and $x=M_1^2/M_2-1$. The sum of pair products $w_i w_j$, $i<j$, is $xM_2/2$. Each is at most a third of that sum. For any $a\ge1$ this gives

$$
2\sum_{i<j}(w_i w_j)^a\le 6 (xM_2/6)^a .
$$

In particular $M_4\ge M_2^2(1-x^2/6)$. Consequently, for $0\le x<\sqrt6$, the defect after squaring is at most $f(x)=x^2/(6-x^2)$. For $1\le a\le2$ the defect after taking power $a$ is at most

$$
L(x,a)=6(x/6)^a(1-x^2/6)^{-a/2}
$$

by $M_{2a}\ge M_4^{a/2}$. These strengthen the ordinary pair bound of Lu (S13–S14) using both triplets. All comparisons pass to the spatial trace limit at the even lengths being used.

For the heat weights let $r_*=\exp(-t\gamma_n)$. The largest normalized weight dominates purity, so $p\ge3r_*$. If $p<1$ then also $p\ge6r_*$. Indeed retaining only the largest four weights gives $p\ge6r_*(1+r_*)/(1+3r_*^2)$. Adding smaller weights in descending order can only increase inverse purity, since each added weight is at most the previous $M_2/M_1$. Use $r_*<1/3$ to conclude.

## 3. Staggered iteration and interpolation

Set $G(v,u)=(1+v)^2(1+u)-1$. At one step use upper bounds

$$
p(2n,t)\le u,\qquad q(n,t)\le v .
$$

These arguments differ in length. The exact identity $1+q(n,2t)=(1+q(n,t))^2(1+p(2n,t))/(1+p(n,t))^2$ gives $q(n,2t)\le A=G(v,u)$. Thus $q(2n,2t)\le v'=f(A)$. The identity with axes exchanged then gives $p(4n,t)\le B=G(u,v')$, and finally $p(4n,2t)\le u'=f(B)$. This yields the next pair at $(2n,2t)$. In applications $A,B<\sqrt6$.

For $n\le m\le2n$, $m$ even, $Z(m,t)\le Z(n,t)^{m/n}$ and $Z(m,2t)\ge Z(2n,2t)^{m/(2n)}$ by monotonicity of spatial list norms. Therefore

$$
1+p(m,t)\le [(1+q(n,t))^2(1+p(2n,t))]^{m/(2n)}\le 1+A.
$$

Likewise $p(m,t)\le B$ throughout $2n\le m\le4n$, since $Z(m,t)\le Z(2n,t)^{m/(2n)}$ and $Z(m,2t)\ge Z(4n,2t)^{m/(4n)}$. Explicitly the bound is $(1+u)^{m/(2n)}(1+v')^{m/(4n)}-1$.

For the tail put $r=\max(u,v^2)\le1/100$. Then $A\le G(\sqrt r,r)$, $v'\le0.85r$, $B\le G(r,0.85r)<3r$ for positive $r$, and $r'=\max(u',v'^2)\le2r^2$. The inequalities follow by checking the right endpoint since $G(z,z^2)/z$, $f(G(z,z^2))/z^2$, $G(r,0.85r)/r$ and $f(3r)/r^2$ have nonnegative power series there. Hence on all subsequent dyadic intervals starting at $2n$, the temporal ratio satisfies $r_*\le (2r)^{2^k}$ at time $2^k t$. This gives a uniform lower bound $-\log(2r)/t$ for the spacing throughout the tail.

## 4. Finite arithmetic

**Universal rectangle.** The hypothesis is precisely $(1+q(n,t))^2(1+p(2n,t))\le3/2$. Thus take both $u$ and $A$ bounded by $1/2$ at the first step. On $[n,2n]$ the ratio is at most $1/6$. In the next six dyadic intervals the upper bounds $B$ are less than $1.348,1.172,0.738,0.216,0.016,0.000083$ respectively, each satisfying $(B/3)\exp(3\cdot 2^k/10)<1$ for $k=0,\ldots,5$. At step six $r<1.2\times 10^{-9}$ and $2r\exp(3\cdot64/10)<1$. These are strict rational checks with upward bounds on exponentials.

**Spin one.** Let $t_0=49/4$. Lu (S35) gives $p(72,t_0)\le x=181521/818479$ and $q(36,t_0)\le y=47916/952084$. These estimates ultimately use the [OpenAI spin-one inputs](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf). Set $w=G(y,x)$. Then $p(m,t_0)\le w$ on $[36,72]$ and $q(36,2t_0)\le w$. On $[72,100]$ the explicit interpolation gives

$$
1+p(m,t_0)\le(1+x)^{100/72}(1+f(w))^{100/144}\le1.340 .
$$

At $n=50,t=2t_0$ start with $u=f(0.340)$ rounded upward, $v=0.117\ge L(w,25/18)$ from the spatial power $50/36$. The script checks the intervals up to step five by $(B/6)\exp(4\cdot 2^kt/25)<1$ and $B<1$, as well as the two earlier intervals. At step six it checks $r<10^{-2}$ and $2r\exp(4\cdot64t/25)<1$. This covers $m\ge100$ and proves the conditional numerical consequence.

All decisions use fractions. Printed decimals are diagnostic only. This exercise reuses known finite input bounds and the stable checkerboard construction. Its target is to reduce the precision demanded of future seeds for other spins.

## Prior Commons work and reproducibility

- [Yixiong Chen, #9804](https://github.com/OpenRSI-Foundation/physics-commons/issues/9804) · [materials](https://github.com/Schuture/physics-commons-solutions/tree/bc2b4b1bed1bb4e2188ae203d890a50bebcd16bc/swarm/PC-90837)

Run `python check.py` in this directory. See [output](check_output.txt) and [research log](log.md). Developed with OpenAI Codex assistance for derivation, checks and drafting. This research note has not been independently refereed.
