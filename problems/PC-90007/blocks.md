# Purification on the inverse-size interaction scale

Use $n=L$, $u=U/\gamma$ and $j=J/\gamma$. At any fixed $j>0$ there is $c(j)>0$ such that
$$
 |U|/\gamma\le c(j)/L\quad\Longrightarrow\quad
 \tau_P\le 200L/\gamma.
$$
The result is uniform in even $L\ge4$. The interaction may have either sign. It does not settle the thermodynamic question at a fixed nonzero coupling.

## Uniform comparison on one block

Fix a time block of physical duration $T\le 100L/\gamma$. In [the complex estimate](analytic.md) take $t=\gamma T$ and $R=r_0/L$, decreasing $r_0$ to at most one if needed. The exponent in (H6) is bounded independently of $L$. For sufficiently small $|u|L$, we obtain
$$
 \int\eta_b^\dagger\eta_b\,d\mu(b)\le\epsilon I,\quad
 \eta_b=\widehat W_u(b)-K_0(b),\qquad \epsilon=10^{-3} . \tag{F3}
$$
Auxiliary memories restart at zero for each block. To apply the comparison to an actual incoming state $\sigma$, use $\xi=e^{iuA(m_0)}\sigma e^{-iuA(m_0)}$ as the input to $\widehat W_u$. Then the right unitary cancels, while the left unitary and the record phase do not change probabilities or output entropy. This is an analysis of each block separately. No change to the physical experiment is made.

## Entropy contraction

Define $\mathcal S(X)=(\operatorname{Tr}X)S(X/\operatorname{Tr}X)$ for positive operators, with $\mathcal S(0)=0$. It is homogeneous, concave and superadditive by concavity of von Neumann entropy, hence monotone in the positive order. For positive $X,Y$ of traces $x,y$ one also has
$$
 \mathcal S(X+Y)\le\mathcal S(X)+\mathcal S(Y)+H(x,y),\qquad
 H(x,y)=(x+y)h\big(y/(x+y)\big).
$$
Indeed the difference is the weighted sum of relative entropies to the mixture. The operator inequality $\log(X+Y)\ge\log X$ on the support, and its counterpart for $Y$, give this upper bound by regularization. The logarithm is operator monotone by its inverse-resolvent integral. The function $H$ is homogeneous, concave and increasing in each argument.

Fix an arbitrary incoming density matrix $\xi$ with reference purification $\psi$. Write $x_b=(K_0(b)\otimes I)\psi$ and $y_b=(\eta_b\otimes I)\psi$. By $|x_b+y_b\rangle\langle x_b+y_b|\le2|x_b\rangle\langle x_b|+2|y_b\rangle\langle y_b|$, partial tracing and the preceding bounds,
$$
 \int\mathcal S(\widehat W_u(b)\xi \widehat W_u(b)^\dagger)d\mu(b)
 \le 2\int\mathcal S(K_0(b)\xi K_0(b)^\dagger)d\mu(b)
       +2\epsilon S(\xi)+2H(1,\epsilon). \tag{F4}
$$
To see the error term, use that the two reductions of $|y_b\rangle$ have identical nonzero spectra. The sum of the reference reductions is at most $\epsilon$ times the initial reference density by (F3), as can be checked on each reference vector. Superadditivity and monotonicity of $\mathcal S$ now give the stated estimate. Similarly $\int\|x_b\|^2d\mu=1$, $\int\|y_b\|^2d\mu\le\epsilon$ and superadditivity of $H$ controls the binary term. Integral versions follow by Jensen, or by weighting with normalized traces in the finite-dimensional operators.

By construction the deterministic input rotation preserves the incoming entropy and fixes the maximally mixed state. After any number of preceding blocks the interacting input ensemble has mean $I/2^L$, since the unrecorded evolution is unital. The future block law is conditionally the given instrument on the incoming state. The first integral on the right of (F4) is concave in $\xi$, so averaging over preceding outcomes bounds it by [the free inequality (F1)](free.md) at the maximally mixed input. For the physical mean entropy $R_j$ after block $j$ of duration $T_j$ this gives
$$
 R_j\le 2\epsilon R_{j-1}+\frac{2L}{\gamma T_j}+2H(1,\epsilon),
 \qquad R_0=L\log2. \tag{F5}
$$

Choose $m=\lceil\log_2 L\rceil$, $T_j=(BL/\gamma)2^{j-m}$ for $j=1,\ldots,m$, with $B=100$. Whenever (F3) holds uniformly at these lengths with $4\epsilon<1$,
$$
 s_2\left(\sum_j T_j\right)\le R_m
 \le (2\epsilon)^m L\log2
    +\frac{2}{B(1-4\epsilon)}
    +\frac{2H(1,\epsilon)}{1-2\epsilon}. \tag{F6}
$$
Here we used that the mean von Neumann entropy bounds the mean second Rényi entropy. For example $B=100$, $\epsilon=10^{-3}$ make the right side strictly below $1/4$ for all $L\ge4$. The total time is less than $2BL/\gamma$. This proves the claim by choosing the small constant in (F3) once for all these lengths.
