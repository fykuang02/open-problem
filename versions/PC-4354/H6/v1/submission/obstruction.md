# Exact obstruction for the nine-observable relaxation

This check concerns an optimization over moment data. It makes no assertion about physical realizability by any Hubbard state.

Normalize the positive local functional to have unit mass. Require it to be a density matrix on the six orbitals with expectations $(K,P,Q,R,B,\Delta,M,S,L)$ for the nine operators in the proof, satisfying $\Delta=0$ and $L=-4(K-P)$. Retain the moment identities (14) and (15) of the proof and positivity of the two spectral measures. No further overlapping marginal, equilibrium, or stationarity constraints enter this test.

The exact point has $K=27/20>4/\pi$. It consists of six weighted local unit vectors and two positive measures on the frequency variable at each band value. Any bound deduced solely from this relaxation must allow $K=27/20$. In particular optimizing $4q-\pi\beta Kq^2$ at $T=1/4$ would only guarantee an exponent at most $20/(27\pi)<1/4$ from such a bound.

## Local density matrix

Use the occupation masks in the integer checker. For each sector and integer vector $v$ stored in the data, take the pure state $S_0v/\|S_0v\|$ with $S_0=(\sqrt{20})^{N_d}$. The local expectation of $O$ is the ratio of the quadratic forms for $8S_0OS_0$ and $8S_0^2$. These matrices have integer entries.

Set the last two mixing weights to $31927/10^5$ and $21646/10^5$. Solve for the first four weights from the conditions of normalization, $K=27/20$, $\Delta=0$, and $L+4(K-P)=0$. All six weights are strictly positive. This calculation uses only rational arithmetic.

## Frequency measures

Let $u=e/4$ and denote the band average by $\mathcal A$. Thus $\mathcal A(u^{2j})=\binom{2j}{j}^2/16^j$ and odd monomials have zero mean. Conditional on $u$, write $\mu_i,\nu_i$ for the order-$i$ frequency moments in $x$. Set

$$
(\mu_0,\ldots,\mu_4)=(1,0,1,(R-1)u,h(u)).
$$

Choose the five polynomials $\nu_i(u)$ and $h(u)$ of degree at most five by taking the input arrays in increasing power order, dividing by $10^5$, then replacing the indicated coefficients by exact solutions of the following equations.

| Polynomial | Powers replaced | Conditions |
|---|---|---|
| $\nu_0$ | 1, 3 | $\mathcal A(u\nu_0)=K/4$, $\mathcal A(u^3\nu_0)=S/64$ |
| $\nu_1$ | 0, 2 | $\mathcal A(\nu_1)=-Q$, $\mathcal A(u^2\nu_1)=M/16$ |
| $\nu_2$ | 1 | $\mathcal A(u\nu_2)=P/4$ |
| $\nu_3$ | 0 | $\mathcal A(\nu_3)=3K/4-P/4-Q$ |
| $\nu_4$ | none | free |
| $h$ | 0 | $\mathcal A(h)=(B-4R+12)/8$ |

For $y=4x^2+4ux-4$, the conditional $\mu$ moment of $xy$ is $4Ru=eR$. The $\mu$ moment of $y^2$ averaged over $u$ is $16\mathcal A(h)+8R-20=4+2B$. The averaged $\nu$ moment of $xy$ is $4\mathcal A(\nu_3+u\nu_2-\nu_1)=3K$. Together with the lower moments this verifies all the required identities.

## Positivity on the continuous band

For both signs let $H_\pm(u)=(\mu_{i+j}(u)\pm\nu_{i+j}(u))_{0\le i,j\le2}$. Substitute $u=(t+z)/6$ with $t=-6,\ldots,5$ and $0\le z\le1$. Convert to the degree-five Bernstein basis in $z$. Every one of the 144 coefficient matrices is strictly positive definite by exact Sylvester tests, so the same holds for every $u$ in the band.

For each such matrix, use it as the Gram matrix of $1,X,X^2$. The map $1\mapsto X,\ X\mapsto X^2$ is symmetric on its domain by the Hankel property. Complete it to a real self-adjoint matrix on the three-dimensional space, setting the final diagonal entry in Gram-Schmidt coordinates to zero. The spectral measure at $1$ realizes the five moments of orders zero through four, since each is a pairing of two powers of order at most two. This choice varies measurably with $u$ by continuous Gram-Schmidt and finite-dimensional functional calculus. Taking half the resulting measures for the plus and minus signs gives $I_\pm$. Their sum and difference realize $\mu$ and $\nu$. The construction proves feasibility on the entire band.

Only the supplied rational data and integer matrix builder are needed for verification. The exploratory optimization is separate from the proof.
