# PC-90856 · Testing the full response with a long-wavelength density mode

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090856/)

**Result.** At each $T>0$ the lower and upper conductivities of the question are nonnegative. Up to universal factors, including when they diverge or vanish, they equal lower and upper growth rates of a positive density-displacement observable. We obtain a finite-volume bound comparing the **full** uniform-field response with a nonzero-wavevector response. Its absolute error vanishes even along observation windows $\tau=o(L^{2/3})$. This comparison requires neither decay of equilibrium correlations nor vanishing finite-size stiffness.

In particular the open-metal question is equivalent to a spreading criterion with precisely the original temperature quantifiers. The estimate does not establish the requisite spreading or localization on an open set.

### 1. Observable and conclusion

Write $V=L^2$, $q_L=2\pi/L$, $\beta=1/T$, $n_q=\sum_x e^{-iqx_1}n_x$, and use the unnormalized-in-time Kubo-Mori norm

$$
 \|A\|_\beta^2=Z^{-1}\int_0^\beta
 {\rm Tr}\big(e^{-(\beta-u)H}A^\dagger e^{-uH}A\big)\,du .
$$

Define

$$
 D_L(t)=\frac{\mathbb E\|n_{q_L}(t)-n_{q_L}\|_\beta^2}
 {2 V |1-e^{-iq_L}|^2},\qquad
 A_L(\tau)=\frac1{\tau^2}\int_0^\tau D_L(t)\,dt .
$$

Let $A_-(T)$ be the successive lower limits, first $L\to\infty$, then $\tau\to\infty$, and likewise $A_+(T)$ with upper limits. We prove

$$
 0\le\frac1{16}\sigma_\pm(T)\le A_\pm(T)\le 2\sigma_\pm(T).
$$

Thus the exact metallicity test is finiteness of $A_+(T)$ for every sufficiently small positive $T$, and $\liminf_{T\downarrow0}A_-(T)>0$. No uniform upper bound at zero temperature is added. Likewise $\sigma_+(T)\to0$ in the first milestone is equivalent to $A_+(T)\to0$. The compressibility condition remains separate.

### 2. Pure gradients on a torus

Let $j_x=i\sum_s(c^\dagger_{x+e_1,s}c_{x,s}-{\rm h.c.})$, $J_q=\sum_x e^{-iqx_1}j_x$, and $\kappa=\mathbb E\langle K\rangle/V$ with $K$ from the problem. For an allowed mesh momentum define the real even function of $q$

$$
 C_L(q,t)=\kappa-\frac{i}{V}\sum_{x,y}\cos(q(x_1-y_1))
 \int_0^t\mathbb E\langle[j_x(s),j_y]\rangle\,ds .
$$

The time Laplace transform at $q=0$ is exactly $\sigma_{L,\eta}(T)$ including the diamagnetic term. At each nonzero mesh momentum the two real bond profiles $\cos(qx_1)$ and $\sin(qx_1)$ are periodic gradients. A Peierls field proportional to either profile can be removed by a periodic site phase. Differentiating the free energy twice therefore identifies the static Kubo-Mori quadratic form for each current with the corresponding weighted kinetic expectation. The first derivative is zero. Summing the two identities uses $\cos^2+\sin^2=1$ and yields $\mathbb E\|J_q\|_\beta^2/V=\kappa$. The cross term vanishes since the Kubo-Mori inner product of Hermitian operators is real and symmetric.

By the spectral expansion the real part of the time-displaced canonical correlation of $J_q$, symmetrized over $q,-q$, has the same derivative as $C_L(q,t)$. Indeed a transition of frequency $\omega=E_m-E_n$ has canonical factor $(p_n-p_m)/\omega$ with $p_m=e^{-\beta E_m}/Z$, interpreted as $\beta p_m$ at zero. Differentiation of the phase gives the commutator factor. The initial values just computed agree. Hence for $q\ne0$ there is a positive measure $\nu_q$ on nonnegative frequencies such that

$$
 C_L(q,t)=\int\cos(\omega t)\,d\nu_q,\qquad
 \nu_q([0,\infty))=\kappa\le 2 .
$$

The last bound uses one horizontal bond per site, of kinetic norm at most two including spin. No such static gradient argument applies directly at $q=0$.

The continuity equation gives $\dot n_q=(e^{-iq}-1)J_q$. Integrate it and take the squared canonical norm. The displacement norm is unchanged by adjunction, so the two signs of $q$ can be averaged. At $q=q_L$,

$$
 D_L(t)=\int_0^t(t-s)C_L(q_L,s)\,ds
 =\int\frac{1-\cos(\omega t)}{\omega^2}\,d\nu_{q_L}.
$$

The zero-frequency integrand is $t^2/2$. In particular the comparison will retain ballistic weight if it survives the volume limit.

### 3. A quantitative estimate at the omitted momentum

For $1\le\tau$ put $B_L(\tau)=\int_0^\infty e^{-t/\tau}C_L(q_L,t)\,dt$. There exist $a,C>0$ depending on the local Hamiltonian bounds but independent of the realization, $L$, and $T$, such that for sufficiently large $L$,

$$
 |\sigma_{L,1/\tau}(T)-B_L(\tau)|
 \le C\,\frac{\tau^3}{L^2}
 + C L^2\tau(1+L+\tau)e^{-aL/\tau}.
$$

To see this, extend $C_L$ to real $q$ using the shortest periodic first-coordinate difference inside each cosine, leaving all mesh values unchanged. The local currents and Hamiltonian terms are even fermion operators of bounded support and norm for fixed $U,W,\mu$. The [fermionic Lieb-Robinson bound](https://arxiv.org/abs/1705.08553) on these bounded-degree finite-range tori gives

$$
 \|[j_x(s),j_y]\|\le C\min(1,e^{v s-b\,d(x,y)})
$$

with uniform constants, absorbing the current support radii. Truncate the extension to pairs of distance at most $R=\lceil c(1+t)\rceil$ for $c$ large enough. Write the resulting even trigonometric polynomial as $P_t(q)$. Its degree is at most $R$. The remaining tail and its second derivative have uniformly bounded sup norms. Indeed the latter is bounded by a constant times

$$
 t\sum_{r>R}(1+r)^3 e^{v t-br},
$$

using at most $O(1+r)$ sites per shell, and similarly for the undifferentiated tail. Choosing $bc>v$ suffices.

Every nonzero mesh value of $P_t$ is bounded in modulus by a constant, by Section 2 and the tail estimate. Although the uniform point is missing, every real $q$ is within $2\pi/L$ of an available sample. Bernstein's inequality for trigonometric polynomials implies

$$
 \|P_t\|_\infty\le C+(2\pi R/L)\|P_t\|_\infty .
$$

For $0\le t\le aL$ with $a$ small this gives a uniform bound. Applying the derivative estimate twice now gives $\|\partial_q^2 C_L\|_\infty\le C(1+t)^2$ on that time interval. Evenness and Taylor's theorem imply

$$
 |C_L(0,t)-C_L(q_L,t)|\le C(1+t)^2/L^2 .
$$

The mesh bound is crucial here. Simply summing absolute commutator estimates with the distance squared would lose powers of time. For $t>aL$ the elementary norm bound $C(1+L^2t)$ suffices. Laplace integration proves the stated finite-size estimate. At fixed $\tau$ the error goes to zero. The stronger moving-window estimate compares observables along a common sequence and does not exchange the limits defining the problem.

### 4. Comparison without a Tauberian assumption

Using $y=\omega\tau$ and the same positive measure gives

$$
 B_L(\tau)=\int\frac{\tau}{1+y^2}\,d\nu_{q_L},\qquad
 A_L(\tau)=\int\tau\frac{1-\sin(y)/y}{y^2}\,d\nu_{q_L}.
$$

For $0\le y\le2$, write $1-\sin(y)/y=\int_0^1(1-\cos(uy))\,du$. It lies between $2y^2/(3\pi^2)$ and $y^2/6$. For $y\ge2$ it lies between $1/2$ and $3/2$. Thus the second kernel divided by the first is between $1/16$ and 2 everywhere, including the limiting value $1/6$ at zero. Pass to the ordered limits using Section 3. This proves the comparison even if distinct volume subsequences have different responses.

### Scope and checks

[Chakraborty, Denteneer and Scalettar](https://arxiv.org/abs/cond-mat/0609717) and [Caldara, Srinivasan and Shepelyansky](https://arxiv.org/abs/cond-mat/0004092) motivate the model. For the broader conductivity-measure framework see [Bru and de Siqueira Pedra](https://arxiv.org/abs/1703.02276). Here the point is to use the smallest longitudinal **nonzero** momentum on the same finite torus, with an explicit error for the uniform response, before making any assumption on damping or on Gibbs limits. An ordinary equal-time variance or a uniform-current autocorrelation with the stiffness dropped would not give this argument.

Run `python -B -I -X utf8 check.py` with NumPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). A small disordered interacting torus tests the continuity equation, static gauge sum, response kernels and the failure of the static gauge replacement at zero momentum. It uses one fixed-number sector where these identities hold separately. It does not test metallicity.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
