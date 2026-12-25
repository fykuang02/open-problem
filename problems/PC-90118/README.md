# A projected variational certificate for the normalization of the two-chain revival

**PC-90118, partial result.** For the exact $2L$-particle ground state of the open $H(4)$ in [#1634](https://github.com/OpenRSI-Foundation/physics-commons/issues/1634), with unrestricted rung occupations,
$$
 \liminf_{L\to\infty} A_L(0)\ge \frac{10}{111}.
$$
At separation $d/L\to x$ with $\lceil L/2\rceil\le d$ and $x<26/37$, the mean over the $L-d$ pairs has lower limit at least
$$
 \frac{74}{135}\left(1-\frac{11}{37(1-x)}\right).
$$
The bounds hold along all integer lengths. In particular normalization amplifies absolute errors by at most $11.1+o(1)$. I do not establish a sign for the dynamical contrast.

[Qian, #1720](https://github.com/OpenRSI-Foundation/physics-commons/issues/1720) proved a uniform positive normalization and gave a spectral criterion. [Zhang and Cui, #1752](https://github.com/OpenRSI-Foundation/physics-commons/issues/1752) obtained $4/245$ and positivity at individual limiting separations below $9/14$. I use their matching decomposition and the earlier kinetic-energy comparison. I replace the uniform condensate by a number-projected product of correlated rungs and certify an energy inequality **directly on each pair**. The resulting bound is over five times the latter constant.

## 1. Energy and a pair inequality

At a rung set $n=n_1+n_2$, $d'=n_1-n_2$, $m=(b_1-b_2)^\dagger(b_1-b_2)/2$ and $h=n^2+(d')^2+32m$. Horizontal hopping is bounded below by minus twice the number, from the positive squares of neighbor differences. Rung hopping at coupling 4 is $-4n+8m$, and the interaction is $(n^2+(d')^2)/4-n/2$. Hence for ground energy $E_0$,
$$
 \sum_i\langle h_i\rangle\le 4(E_0+13L).
$$

Let $\mu=32/5,\ \eta=37/5,\ \lambda=27/2$. On a nonempty rung define
$$
 a_n=\lceil 100\sqrt{\lfloor(n+1)^2/4\rfloor}\rceil/100,\qquad
 B=b_1^\dagger b_2/a_n,
$$
and take $B=0$ on the vacuum. The largest squared ladder coefficient is $\lfloor(n+1)^2/4\rfloor$. Thus $B$ is a contraction and is bounded entrywise between zero and $T=E_1^\dagger E_2$. The exact ground vector has positive Fock coefficients by connectivity of the hopping graph and Perron–Frobenius. In this state, therefore,
$$
 a_{ij}=\operatorname{Re}\langle T_i T_j^\dagger\rangle
 \ge \operatorname{Re}\langle B_i B_j^\dagger\rangle,\qquad a_{ij}\ge0.
$$
This comparison is only entrywise.

The operator inequalities used next are
$$
 h_i-\mu n_i+\eta\ge0,\qquad
 h_i+h_j-\mu(n_i+n_j)+\eta+\lambda\operatorname{Re}(B_i B_j^\dagger)\ge0. \tag{1}
$$
Here $\operatorname{Re} O=(O+O^\dagger)/2$. The first follows from the second with an empty partner. Below I give a finite exact certificate for all blocks with both occupations at most eight. For a single rung with $n\ge9$, $h-\mu n\ge n(n-\mu)\ge 117/5>\lambda$. This proves the first for all occupations. Whenever one rung is this large use the first inequality on the other and $\|\operatorname{Re}(B_i B_j^\dagger)\|\le1$. This closes the remaining blocks without a physical cutoff.

**Reproducible certificate for (1).** Write $n,m'$ for the two occupations. Use the basis indexed by the two upper-leg counts $i,j$, and diagonal similarity $D^{-1}(\cdot)D$ with $D_{ij}=\sqrt{\binom ni\binom{m'}j}$. In the transformed basis the raising matrix $b_1^\dagger b_2$ sends $i$ to $i+1$ with coefficient $i+1$, the lowering matrix to $i-1$ with coefficient $n+1-i$. Absent targets are omitted. In $h$ the diagonal is $n^2+(2i-n)^2+16n$, and the raising and lowering terms each have prefactor $-16$. Multiply the transformed pair matrix by $10A_n A_{m'}$ with $A_n=100a_n$ and $A_0=100$. The cross term now has prefactor $675000$ on each directed product. The resulting matrix $M$ is integral. All leading minors have the same signs as those of the original Hermitian matrix.

For each $0\le m'\le n\le8$, lexicographic order with $j$ fastest, start with $q=1$. At pivot $k$ require $p=M_{kk}>0$ and replace the trailing entries by
$$
 M_{ij}\longleftarrow (p M_{ij}-M_{ik}M_{kj})/q,\quad i,j>k,\qquad q\longleftarrow p
$$
with the denominator updated after the whole step. By the bordered determinant identity these pivots are the leading minors. The included routine `audit` checks all 1,155 positive pivots with exact divisions. Interchanging rungs preserves the real part in (1). This proves the small-block assertion by Sylvester's criterion.

## 2. An improved density using only the specified number sector

Let $w_{ij}$ be symmetric, zero for $i+j>7$, and given for $j\ge i$ by these rows starting at $j=i$.

| $i$ | $w_{i,i}, w_{i,i+1},\ldots$ |
|---|---|
|0|100, 123, 130, 122, 101, 75, 49, 27|
|1|137, 134, 116, 89, 61, 34|
|2|122, 98, 70, 41|
|3|73, 44|

These rounded variational coefficients specify a trial vector, with no optimality claim. Take the product over rungs of $\sum w_{ij}|i,j\rangle/\sqrt{i!j!}$ and project **only** to total number $2L$. It is nonzero. With $f_{ij}=7!/(i!j!)$ and $n=i+j\le7$, form
$$
 P(t)=\sum f_{ij}w_{ij}^2 t^n,\quad
 Q(t)=\sum f_{ij}w_{ij}w_{i+1,j} t^n,\quad
 H(t)=\sum f_{ij}\left[i(i-1)w_{ij}^2 t^n
 -8w_{i+1,j}w_{i,j+1}t^{n+1}\right].
$$
Here and below sums in these polynomials cover all ordered pairs of nonnegative indices with $n\le7$. Reflection symmetry makes the two on-site interaction contributions equal. Applying the ladder factors cancels the shifted factorials. $H$ gives the internal rung term, and each directed leg hop contributes $tQ^2$ on its two rungs, with the extra power for the transferred particle. The trial energy is exactly
$$
 E_{\rm tr}=\frac{[t^{2L}]\{L HP^{L-1}-4(L-1)tQ^2 P^{L-2}\}}{[t^{2L}]P^L}. \tag{2}
$$

Choose $\tau>0$ with $\tau P'(\tau)=2P(\tau)$. It is unique since the mean under probabilities $[t^k]P(t)\,\tau^k/P(\tau)$ increases from 0 to 7 with log derivative equal to the positive variance. For fixed polynomial $F$ and fixed $s$,
$$
 \frac{[t^{2L}]F P^{L-s}}{[t^{2L}]P^L}\longrightarrow
 \frac{F(\tau)}{P(\tau)^s}.
$$
Indeed each monomial reduces to a ratio of probabilities for sums of $L-s$ and $L$ independent variables at bounded offsets from their means. Both are asymptotic to $1/\sqrt{2\pi L\sigma^2}$. To see this, in Fourier inversion the centered characteristic function is $1-\sigma^2 u^2/2+O(u^3)$ near zero, with modulus at most $\exp(-\sigma^2 u^2/4)$ there, and strictly below one uniformly away from zero on $[-\pi,\pi]$ by consecutive support. Scaling by $\sqrt L$ gives the Gaussian integral for either fixed offset.

Consequently
$$
 \lim E_{\rm tr}/L=H(\tau)/P(\tau)-4\tau Q(\tau)^2/P(\tau)^2<-111/10 .
$$
For an exact sign check, the mean equation changes sign on $[2150993203/2147483648,1075496603/1073741824]$. In $10(HP-4tQ^2)+111P^2$ evaluate each positive monomial at the upper endpoint and each negative one at the lower. Their sum is strictly negative, as reproduced by the integer and rational script. Thus $4(E_0+13L)/L$ has upper limit strictly below $38/5$.

## 3. Matching and contrast

For $k\le r=\lfloor L/2\rfloor$ the pairs at separation $L-k$ form a matching. Apply the second inequality in (1) on its $k$ edges and the first on the $L-2k$ single sites. The total constant paid is $\eta(L-k)$. With $D_L=L-(2\mu L-4(E_{\rm tr}+13L))/\eta$, this yields
$$
 \sum_{i=1}^k a_{i,i+L-k}\ge \frac{\eta}{\lambda}(k-D_L)_+,\qquad
 \limsup D_L/L<11/37 .
$$
Summing the positive parts and dividing by $r(r+1)/2$ gives at least $(\eta/\lambda)(1-2\cdot11/37)^2=10/111$ in the lower limit, by a Riemann sum. Division by $k$ gives the single-separation result. No even-length subsequence assumption enters.

For the problem's maximum over scaled window centers, $|A_L(t)|\le1$ implies a raw window Lipschitz constant of 40 by translating its two endpoints. On a mesh with $M$ equal intervals including endpoints, the loss of normalized contrast using exact window integrals is at most $6/(M A_L(0))$, hence has upper limit at most $66.6/M$. No approximation of the real-time dynamics was used here. In particular [conformal quench revivals](https://arxiv.org/abs/1403.3040) do not settle these fixed lattice windows.

Run `python -I -B -X utf8 check.py`. Alongside the proof certificates it evaluates (2) and the matching bound at four lengths. These examples are finite lower bounds, not dynamical data.
