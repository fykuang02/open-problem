# Exponential bounds on finite-width moments and the first three branch coefficients near dual unitarity

[Physics Commons PC-009437](https://openrsi.foundation/openrsi-physics/commons/p/PC-009437/) · Partial analytic result

## Result and scope

For independent Haar single-site disorder held fixed in physical time, I obtain two unconditional estimates. The moments below test a specified matching-momentum vector on both ends of an open strip. They differ from the full trace in the spectral form factor.

* At fixed perturbation of size $u$ in local transfer norm, these moments are exponentially close to one in $t$, uniformly in momentum, at strip widths $b$ satisfying $4e b^2 u\le 1/2$. At each fixed Taylor order the bound extends to widths **linear** in $t$.
* For each simple reference branch, its exact expansion through order three is a divisor sum. The coefficients decay at least as fast as a polynomial times $2^{-t}$. For even $t$ the leading quadratic splitting has alternating signs.

I also give a sufficient condition on powers of the **unperturbed** complementary transfer matrix for exponential decay at every fixed Taylor order. I do not prove this condition, convergence on a common disk, or dominance at fixed nonzero perturbation as $t$ grows. The full stability question remains open.

## Conventions and relation to previous work

Use the qubit ensemble and the realignment $\widetilde U_{ki,lj}=U_{ij,kl}$ of [Riddell, von Keyserlingk, Prosen and Bertini, Eqs. (16)–(21)](https://arxiv.org/pdf/2402.19096). The two physical gate families are real analytic in $\epsilon$, unitary for real $\epsilon$, and dual-unitary at zero. Take the independent on-site rotations in the two layers to have Haar law. On the dual ring of $2t$ qubits, let $\mathcal P$ average conjugation by an independent collective rotation on each of the two sublattices. A rotation is repeated on its whole sublattice because the physical disorder is quenched. Haar transposition preserves the law. Thus $\mathcal P$ is an orthogonal projection for the Hilbert–Schmidt inner product.

Let $\mathcal A_i(X)=K_i X K_i^\dagger$ where $K_i$ is the tensor product of $t$ copies of the realigned gate of layer $i$, on alternating matchings for $i=1,2$. Take

$$
T=\mathcal P\mathcal A_2\mathcal P\mathcal A_1\mathcal P .
$$

Cyclically starting the transfer product at a projection and repeating it at the other end preserves all nonzero eigenvalues, by $\mathcal P^2=\mathcal P$ and the $AB,BA$ identity. Let $S$ shift by one two-qubit cell and put

$$
P_k=t^{-1}\sum_{r=0}^{t-1}e^{-2\pi i kr/t}S^r,\qquad
p=P_k/\sqrt{\operatorname{tr}P_k},\qquad
M_n=\langle p,T^np\rangle,\qquad b=2n .
$$

All factors commute with left and right multiplication by $S$. Work on $X=P_kXP_k$. At zero, $p$ is a common left and right fixed vector of every factor, all contractions. For the branch statements assume the simple fixed eigenvalue in each matching sector as in the question. See [Bertini, Kos and Prosen, Theorem 1 and the preceding peripheral-spectrum analysis](https://arxiv.org/pdf/2012.12254) for the interacting reference ensemble.

Riddell et al. formulate stability using a no-crossing assumption and bounds on reduced-resolvent perturbation coefficients. The estimates here directly control a different object, the open-strip moments, and give explicit low-order eigenvalue coefficients without those assumptions.

## 1. A covering constraint on the strip

Use the normalized trace $\tau=4^{-t}\operatorname{tr}$, so Pauli strings have unit norm. Write

$$
M_n=\frac{\sum_r e^{-2\pi i kr/t}\tau(S^r T^n(I))}
                 {\sum_r e^{-2\pi i kr/t}4^{\gcd(r,t)-t}} .
$$

This uses the two separate shift symmetries and $P_k^2=P_k$. For $t\ge2$ the denominator differs from 1 by at most $(t-1)2^{-t}$, since a nontrivial shift has at most $t/2$ cycles.

Expand each of the $bt$ local superoperators $\mathcal B(X)=\widetilde U X\widetilde U^\dagger$ into $\mathcal B(0)$ plus a marked difference. Write $u$ for the maximum induced Hilbert–Schmidt norm of a difference over the two gate types. Condition first on the rotations, which preserve the vacuum label $0=I$ and its traceless complement on each wire. This step keeps the correlations of a collective rotation intact.

In the local Pauli matrix of **every physical unitary**,

$$
B_{cd,ab}=\tfrac14\operatorname{tr}
 \big[(\sigma_c\otimes\sigma_d)\widetilde U
      (\sigma_a\otimes\sigma_b)\widetilde U^\dagger\big],
\qquad
B_{0d,0b}=\delta_{d0}\delta_{b0},\quad
B_{c0,a0}=\delta_{c0}\delta_{a0}.
$$

Indeed setting the first pair of labels to zero contracts $k,l$ in $U_{ij,kl}\overline{U_{i'j',kl}}$, and setting the second pair to zero contracts $i,j$. For a marked difference both displayed slices vanish. At an unmarked gate dual unitarity also gives $\mathcal B(0)(I)=I$.

For the untwisted contraction ($r=0$) the two temporal ends of the strip have only vacuum labels. If some dual site is vacant at every layer, the slice identities force its neighbor to be vacant on both wires of every gate joining the two. Such gates occur every other layer, covering every interior wire of that neighbor, and the end wires are already vacant. Single-site rotations preserve vacancy in both directions. Iterating around the ring leaves only vacuum, incompatible with any mark.

Starting from $I$, nonvacant labels can occur only in the forward cones of marks. Each cone visits at most $2b$ sites in total, since it expands by at most one site on each side per layer. Consequently **every nonempty mark set of size $j$ with $bj<t$ gives zero in the untwisted contraction**. The same holds for Taylor insertions of positive order since both slice identities are constant in $\epsilon$.

For a nontrivial twist, the output of one marked term has normalized Hilbert–Schmidt norm at most $u^j$ and support on at most $2bj$ sites. Its Pauli coefficients have sum of absolute values at most $2^{2bj}u^j$ by Cauchy–Schwarz. For each Pauli string $A$, contracting along permutation cycles yields

$$
|\tau(S^r A)|\le 4^{\gcd(r,t)-t}\le 2^{-t}\quad (r\ne0).
$$

Each cycle contributes the trace of a product of $4\times4$ unitary cell matrices. This proves the twisted bound $2^{2bj-t}u^j$. All bounds survive averaging.

### Consequences at finite perturbation and at fixed order

Set $J=\lceil t/(4b)\rceil$ and $a=4e b^2u$. The empty term gives precisely 1 after division. For $1\le j<J$ use the vanishing and twisted bounds. For $j\ge J$ simply use the normalized Hilbert–Schmidt bound and $\binom{bt}j u^j\le a^j$. If $a\le 1/2$, then

$$
|M_n-1|\le 2t\left(2^{-t/2}e^{btu}+\frac{a^J}{1-a}\right).
\tag{1}
$$

This is exponential in $t$ at each allowed fixed width. Alternatively, for fixed $l\ge1$, all terms in $[\epsilon^l]M_n$ contain at most $l$ marked gates. The local Taylor coefficients through $l$ have bounded norms independent of $t$. There are at most $C_l(1+bt)^l$ choices including the order compositions. Therefore

$$
|[\epsilon^l]M_n|\le C'_l\,t(1+bt)^l2^{-t/2},
\qquad 1\le b=2n\le t/(4l).
\tag{2}
$$

Here and below constants are independent of $k$. Neither estimate uses a spectral gap.

## 2. Explicit branch splitting

Write $D_1=\widetilde U_1\widetilde U_1^\dagger$ and $D_2=\widetilde U_2^\dagger\widetilde U_2$. For $D$ of trace 4 define

$$
F_k(D)=
\frac{\sum_{m\mid t} c_m(k)(\operatorname{tr}D^m)^{t/m}}
     {\sum_{m\mid t} c_m(k)4^{t/m}},
\quad c_m(k)=\sum_{\substack{0\le a<m\\\gcd(a,m)=1}}e^{-2\pi i ka/m}.
$$

The branch $\lambda_k(0)=1$ satisfies, for fixed $t$,

$$
\lambda_k(\epsilon)= F_k(D_1)+F_k(D_2)-1+O_t(\epsilon^4).
\tag{3}
$$

To prove it, both partial traces of $D_i-I$ vanish by physical unitarity. A single insertion of this operator among identity dimers is killed by $\mathcal P$, since the two sites see independent rotations. This holds also with $P_k$ on the right. Hence $\mathcal P\mathcal A_1p-p$ and $\mathcal P\mathcal A_2^\dagger p-p$ are $O_t(\epsilon^2)$. Applying the same observation to the other orientations gives $Tp-p,T^\dagger p-p=O_t(\epsilon^2)$. The simple-eigenvalue Schur complement on $p^\perp$ then contributes only $O_t(\epsilon^4)$, since its two couplings are quadratic and the reduced inverse is bounded near zero at fixed $t$.

In $M_1=\langle\mathcal P\mathcal A_2^\dagger p,\mathcal P\mathcal A_1p\rangle$ the cross term of the two differences is also fourth order. The individual expectations are $F_k(D_i)$ by contracting along $S^r$ cycles of length $m=t/\gcd(r,t)$. Shifting a matching by one site leaves the trace unchanged. This proves (3).

For $h=D-I$ the numerator of $F_k(D)-1$ through cubic order is

$$
\sum_{\substack{m\mid t\\m>1}}
 c_m(k)4^{t/m}\frac{t}{4m}
 \left(\binom m2\operatorname{tr}h^2+
             \binom m3\operatorname{tr}h^3\right).
$$

Thus the linear term is zero and both next coefficients are polynomially bounded times $2^{-t}$. For even $t$ and $H_i=D'_i(0)$,

$$
[\epsilon^2]\lambda_k=(-1)^k\frac{t\,2^{-t}}8
        \sum_{i=1}^2\operatorname{tr}H_i^2
        + O(t^4 4^{-2t/3}).
$$

Indeed $c_2(k)=(-1)^k$ and all other nontrivial lengths are at least three. There is no uniform claim on the remainder in (3).

## 3. A conditional consequence at every fixed order

Suppose, uniformly in the matching sectors, that for some $\rho<1$,

$$
\|(T(0)-|p\rangle\langle p|)^m\|\le C_t\rho^m,
\qquad C_t\ge1,\quad \log C_t=o(t),\quad m\ge1 .
\tag{4}
$$

Then for each fixed $l\ge1$ there is $\alpha_l>0$ such that $|[\epsilon^l]\lambda_k|=O_l(e^{-\alpha_l t})$.

Here are the details handling possible nonnormality. The reduced resolvent on the circle $|z-1|=(1-\rho)/2$ is bounded by the geometric series using (4), hence by $O_\rho(C_t)$. Fixed-order Taylor coefficients of $T$ have polynomial norm in $t$ by the same gate counting as above. By the contour formula for the spectral projector $\Pi(\epsilon)$, its fixed-order coefficients have norm $e^{o(t)}$ by expanding the resolvent a fixed number of times. The same holds for $\lambda_k$ by dividing $\langle p,T\Pi p\rangle$ by $\langle p,\Pi p\rangle$, which has constant term 1.

Write $B=T-\lambda_k\Pi$. In the order-$j$ coefficient of $B^n$ there are at most $j$ positive-order factors and at most $j+1$ runs of $B(0)$. Their combined unperturbed length is at least $n-j$. For $j\le l$ and $n$ linear in $t$ the norm is at most $e^{o(t)}\rho^{n-j}$, taking $0<\rho<1$ without loss. Take $n=\lfloor t/(8l)\rfloor-1$ for large $t$. Apply (2) at $n,n+1$ and use

$$
M_{n+1}-M_n=(\lambda_k-1)\lambda_k^n\langle p,\Pi p\rangle
                  +\langle p,(B^{n+1}-B^n)p\rangle .
$$

Through order $l$ the left side and the last term have exponentially small coefficients. The multiplier of $\lambda_k-1$ has constant term 1 and inverse coefficients $e^{o(t)}$ through the same order, proving the claim. Controlling the dependence on $l$ and the other sectors is still necessary for the question at fixed perturbation.

## Reproduction

Run `python -I -B check.py` with NumPy and SciPy. [The output](output.txt) uses the permutation span of the two Haar commutants for $t=2,3$. It checks the two cycle traces and compresses the transfer matrix by both momenta before extracting each eigenvalue. In the $t=3,k=0$ sector the error in (3) divided by $\epsilon^4$ changes from 0.042140 to 0.042132 as $\epsilon$ decreases from 0.03 to 0.0075. At width two the zero-twist check also tests the stronger direct identity there. A nonvacant interior wire forces both ends of its dimer on each matching to be nonvacant, filling the ring. These small tests check conventions and scaling only.

No official checking program is supplied. [Research log](log.md).
