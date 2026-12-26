# PC-15306 · A finite algebraic ground-state formula and a three-particle obstruction to zero energy

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015306/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I give a coordinate formula for every $N\ge5$. It uses determinants, derivatives, coefficient extraction and one specified **real algebraic number**. I also give a convergent series that avoids even that root operation. Neither construction takes eigenvectors, energies or fitted coefficients as input. The price is exponential size. These are spectral constructions and give no simple liquid ansatz or thermodynamic phase diagnosis.

The claim concerns the explicit coordinate formula requested in the card, with no coefficients taken from numerical diagonalization. It does not give a short closed form of the kind sought in [the analytical discussion on p. 2](https://arxiv.org/pdf/2202.10395#page=2). Compare [the variational trial-state approach](https://arxiv.org/pdf/2011.04495).

Independently I prove that the ground energy is strictly positive for the entire sequence. This uses the local form of the spherical pair constraint and does not require evaluating the formula.

## 1. Operators on coordinates

Write $n=3N-7$, with particle spinors $(u_i,v_i)$. The lowest level consists of polynomials separately homogeneous of degree $n$ in each spinor. Use antisymmetric polynomials and put

$$
J_i^+=u_i\partial_{v_i},\quad J_i^-=v_i\partial_{u_i},\quad
J_i^z=(u_i\partial_{u_i}-v_i\partial_{v_i})/2,\quad C_{ij}=(\mathbf J_i+\mathbf J_j)^2 .
$$

In units of the positive pseudopotential put $c=1+\binom N2$ and define

$$
A=c-\sum_{i<j}\prod_{\substack{0\le s\le n\\s\ne n-3}}
\frac{C_{ij}-s(s+1)}{(n-3)(n-2)-s(s+1)} .
$$

The product is the orthogonal pair projector onto spin $n-3$ by addition of two spins $n/2$. Thus $A=c-H$, $1\le A\le c$ and $A$ preserves antisymmetry and total angular momentum. Since $Nn$ is even, every multiplet has an $L_z=0$ member. It suffices to minimize in that sector.

Take all strictly increasing words $a(j)=(a_1,\ldots,a_N)$ from $0,\ldots,n$ with $2\sum_i a_i=Nn$, in lexicographic order $0\le j<d$. Define

$$
D_j=\det_{i,k}\big(u_i^{n-a_k(j)}v_i^{a_k(j)}\big),
\quad w_j=\prod_i u_i^{n-a_i(j)}v_i^{a_i(j)}.
$$

These determinants form a basis, and $[w_i]D_j=\delta_{ij}$, where brackets extract one monomial coefficient. The physical Gram matrix $G$ in this basis is diagonal with entries proportional to $\prod_i\binom n{a_i}^{-1}$, by the sphere integral. Fix the common factor to one. The coordinate operator $A$ has rational entries and is self-adjoint for this metric.

## 2. One formula without a trial-state overlap assumption

Use finite numbers of differentiations and sums to form

$$
t_k=\sum_{j=0}^{d-1}[w_j]A^kD_j,\qquad
b_0=1,\qquad b_l=-\frac1l\sum_{k=1}^l t_k b_{l-k},
\qquad p(x)=\sum_{l=0}^d b_l x^{d-l},\qquad 1\le k,l\le d.
$$

Let $\lambda$ be the largest real root of this explicit scalar polynomial, $h$ its multiplicity and $R(x)=p(x)/(x-\lambda)^h$. For instance the root can be specified by square-free factorization and rational Sturm isolation. My unnormalized answer is

$$
\boxed{\displaystyle
\Psi(u,v)=R(A)\sum_{j=0}^{d-1}2^{j/(d^2+1)}D_j(u,v).
}
$$

Indeed $t_k$ are the traces of $A^k$. Newton's identities make $p$ the characteristic polynomial on this sector. Self-adjointness implies $R(A)$ equals $R(\lambda)\ne0$ times the orthogonal projector onto the largest eigenvalue. The seed cannot be annihilated. Choose any nonzero row of $R(A)$, whose entries lie in $\mathbb Q(\lambda)$. Its action on the seed is a nonzero polynomial of degree at most $d-1$ evaluated at $\zeta=2^{1/(d^2+1)}$. Eisenstein at 2 gives degree $d^2+1$ over $\mathbb Q$. The tower law bounds its degree over $\mathbb Q(\lambda)$ below by $(d^2+1)/d$, ruling out cancellation. Hence this polynomial wavefunction is nonzero, has energy $c-\lambda$ and attains the global minimum. The proof includes a possible degenerate minimum. If the minimum is unique, rotational invariance follows since every nontrivial multiplet has dimension greater than one.

Alternatively, with $S=\sum_j\zeta^j D_j$, use

$$
F_k=\frac{A^k S}{\langle S,A^kS\rangle_G},\qquad
\Psi_{\rm series}=F_0+\sum_{k=0}^\infty(F_{k+1}-F_k).
$$

This formula uses only known input data in every term. If $Q$ projects onto the top eigenspace, divide numerator and denominator by $\lambda^k$. They tend to $QS$ and $\|QS\|_G^2>0$ with geometric errors bounded by a constant times the largest **distinct lower** eigenvalue ratio to the power $k$. If there is no lower eigenvalue the sequence is constant. This proves absolute convergence in norm and in every coefficient, to the same ground ray. No uniform convergence rate in $N$ is asserted.

## 3. Strict positivity from three-particle fusion

The following argument works for general integer flux $8\le n<4N-7$ whenever the antisymmetric space exists. Suppose $H F=0$. Positivity kills the relative-three component of every pair. In the affine chart $z_i=v_i/u_i$, suppressing the homogeneous prefactors, set $z_1=Z+d'/2$, $z_2=Z-d'/2$ and write

$$
F=d' U(Z)+d'^3 V(Z)+O(d'^5).
$$

Spectators are fixed. The exact spherical constraint is

$$
V=-\frac{\partial_Z^2 U}{8(2n-3)},\qquad \deg_Z U\le2(n-1). \tag{1}
$$

In fact, a relative-$m$ pair multiplet is generated by multiplying the invariant bracket to power $m$ by the maximal-spin multiplet at degree $n-m$ in each particle. This follows by rotating its highest weight. Thus the odd sectors $m\ge5$ vanish through cubic order. For $m=1$ the spanning coherent polynomials in this chart, up to sign, are

$$
d'\left((1+tZ)^2-t^2d'^2/4\right)^{n-1}.
$$

Expanding gives (1), including the curvature-dependent coefficient.

Now take $y=Z-z_3$ and $Y=(2Z+z_3)/3$. Triple antisymmetry gives the Vandermonde factor $d'(y^2-d'^2/4)$ times a symmetric polynomial in the triple. The latter is a polynomial in $Y$ and the centered elementary invariants

$$
e_2=-y^2/3-d'^2/4,\qquad e_3=-2y^3/27+yd'^2/6
$$

with coefficients allowed to depend on all remaining particles. Suppose its first nonzero centered degree $k$ is below six. There is just one possible monomial at each such degree. Evaluating its coefficient at $Y=z_3$ gives a nonzero polynomial for generic $z_3$ and spectators. Consequently $U$ starts at $y^{k+2}$. The coefficients of $y^k$ in $V$ divided by those of $y^{k+2}$ in $U$ are obtained by expanding the Vandermonde times that monomial.

| $k$ | Monomial | Ratio |
|---:|:---|---:|
| 0 | $1$ | $-1/4$ |
| 2 | $e_2$ | $1/2$ |
| 3 | $e_3$ | $-5/2$ |
| 4 | $e_2^2$ | $5/4$ |
| 5 | $e_2e_3$ | $-7/4$ |

Equation (1) instead requires $-(k+2)(k+1)/[8(2n-3)]$, incompatible in every row for $n\ge8$. Thus $U$ is divisible by $(Z-z_3)^8$ and likewise for every spectator. These distinct polynomial factors imply degree at least $8(N-2)$ unless $U=0$. The flux bound gives $2(n-1)<8(N-2)$, forcing $U=0$ and then $V=0$.

Every pair therefore contributes a fifth power of its difference to $F$. Their product would require degree at least $5(N-1)$ in each coordinate, impossible here. This rules out any nonzero zero mode, in particular at $n=3N-7$. It does not rule one out at $5N-9$.

## 4. Checks and scope

[Bubble phase study by Misguich, Jolicoeur and Mizusaki](https://arxiv.org/pdf/1703.07095) discusses the numerical sphere sequences and the distinct near-one-fifth problem. I use neither the reported one-third energies nor an assumption of an incompressible liquid. No earlier same-card construction was found in the checked tracker.

Run `python -B -I -X utf8 check.py` with SymPy. It builds the rational pair projectors directly, checks their ranks and idempotence, lifts them with fermionic signs, checks the physical metric and isolates all roots at $N=5,6$. The lowest energies are $16/9$ and $4556/2717$. It also checks the Newton sums and formal quotient identity at $N=5$ and the triple ratios independently of the spectral calculation. These examples do not prove uniqueness at larger sizes.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
