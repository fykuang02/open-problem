# An order-N yrast boundary layer and a 1/(3π) upper bound on scaled Laughlin detuning

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-14573](https://openrsi.foundation/openrsi-physics/commons/p/PC-014573/).

## Convention and bound

Use the orthonormal LLL orbitals $\phi_j(z)=z^j e^{-|z|^2/2}/\sqrt{\pi j!}$ with ordinary area measure and interaction $I=\sum_{i<j}\delta^{(2)}(z_i-z_j)$ compressed to the LLL, as in #9384. Let $L_0=N(N-1)$ and $E_N(L)$ be the exact sector minimum, prior to convexification. For $1\le M\le2(N-1)$, $0<s<1$, $q=1-s$, and any integer $0\le D\le 2(N-1)-M$,

$$
 E_N(L_0-D)
 \le\frac2\pi\,
 \frac{u}{B+u},
 \qquad u=\frac{1+s}{s(2+s)} ,
$$

provided $B=(1-q^{M+1})/s-C_s-q^{(M+1)/2}/s>0$, where $v=1/(1+s)$, $h=\sqrt v$, and $C_s=(v-q)/[h(1-h)(1-h^2)]$. For growing $M$, take $s=2\log M/M$ to get the uniform bound $2/(3\pi)+O(\log M/M)$. This controls the order-one energy scale at an order-$N$ deficit.

## Insertion and norm

Start from the normalized Laughlin state $\Psi$ on $N-1$ particles and denote its angular occupations by $n_i$. Its density is $\rho(z)=\sum_i n_i|\phi_i(z)|^2$. For the field $\psi(z)=\sum_i\phi_i(z)a_i$, one has $\psi(z)^2\Psi=0$ since the polynomial vanishes on the diagonal. Cauchy–Schwarz applied to the number of the normalized coherent mode $\sqrt{\pi}\psi(z)$ gives $0\le\pi\rho(z)\le1$. In the following estimate a tail of the **occupation** sum must be bounded separately since $n_i\le1$ need not hold.

The trial vector $a_j^\dagger\Psi$ lies at angular momentum $(N-1)(N-2)+j$, has squared norm $1+n_j$ and unnormalized energy

$$
 \tfrac12\int\|\psi(z)^2 a_j^\dagger\Psi\|^2\,d^2z
 =2\int|\phi_j(z)|^2\rho(z)\,d^2z.
$$

Use the geometric weights $q^j$ for $0\le j\le M$. Extending only the numerator to infinity gives at most $(2/\pi)T$, where

$$
 T=\int e^{-s|z|^2}\rho(z)\,d^2z
   =\sum_{i\ge0}(1+s)^{-i-1}n_i.
$$

For each monomial of the squared Vandermonde, the exponents are sums of two permutations of $0,\ldots,N-2$. By convexity of $v^x$, for $0<v<1$, summing over sites and taking the normalized monomial probabilities gives $\sum_i v^i n_i\le\sum_{j=0}^{N-2}v^{2j}\le (1-v^2)^{-1}$. In particular $T\le u$.

## Comparing the two smearing kernels

Write $A=\sum_{i\ge0}q^i n_i$. We need the following explicit comparison and tail bounds. Put $v=1/(1+s)>q$ and $h=\sqrt v$. For $0<h<1$, $i h^{i-1}\le(1-h)^{-1}$ by summing a geometric series. Thus

$$
 T-A\le\sum_i(v^i-q^i)n_i
 \le\frac{v-q}{h(1-h)}\sum_i h^i n_i
 \le C_s=\frac{v-q}{h(1-h)(1-h^2)}.
$$

Also $\sum_{i>M} q^i n_i\le q^{(M+1)/2}/s$ by the same majorization at $\sqrt q$. Hence the weighted norm is at least $B+T$, with $B=(1-q^{M+1})/s-C_s-q^{(M+1)/2}/s$. As long as $B>0$, the ratio $T/(B+T)$ increases with $T$. There is therefore an insertion $j\le M$ with normalized energy at most $(2/\pi)u/(B+u)$. Since $C_s=O(1)$ and $q^{(M+1)/2}\le1/M$ for the stated choice, this gives the claimed asymptotic estimate.

Any such trial can be moved to any higher angular sector at no increase of energy. Use the orthogonal decomposition in normalized center-of-mass powers with relative-coordinate coefficients. Contact acts as the identity on the center factor. Pick a nonzero component of no larger Rayleigh quotient and raise the center degree as needed. This proves the assertion for every stated deficit without a symmetry-breaking superposition.

## Consequence for trap selection

If the Laughlin state minimizes $\omega L+g I$, each competitor at deficit $D>0$ imposes $\omega/g\le E_N(L_0-D)/D$. Take $M=\lfloor\sqrt N\rfloor$ and $D=2(N-1)-M$. The upper limit of $N\omega/g$ for such supporting lines is at most $1/(3\pi)$. The same trial excludes the Laughlin point for every larger fixed scaled detuning at all sufficiently large sizes.

## Relation to earlier work

Qingyun Qian [#9384](https://github.com/OpenRSI-Foundation/physics-commons/issues/9384) proves extensivity at fixed fractional deficit, and gives the orbital majorization and center-of-mass tools used here. Its endpoint construction has an upper bound 3n/π with deficit nN−n(n+1)/2. I use an added boson on top of an unshifted (N−1)-particle liquid, keeping the occupation factor in its norm. This gives a smaller explicit boundary-layer bound.

[Rougerie and Yngvason](https://arxiv.org/abs/2209.14215) on rotating gases and [incompressibility](https://arxiv.org/abs/1402.5799), and [Cooper](https://arxiv.org/abs/0810.4398) for quantum Hall rotation.

## Scope and verification

This bounds when the Laughlin point can remain on the supporting line. It does not establish a matching lower bound, identify its successor or determine the fixed-filling yrast curve. The calculation reconstructs small Laughlin states from polynomial coefficients and compares the insertion identity with an independent annihilation-pair sum. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
