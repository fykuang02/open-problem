# Exact finite-time spectral transport and a strict rotation cost for Davies qubits

Partial result for [PC-4592](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4592)

Feng-Yuan Kuang, Huazhong University of Science and Technology

I derive a nonquadratic bound for each ordered spectral sum in arbitrary finite dimension. For a qubit whose larger eigenvalue increases from $1/2<p_0<p_1<1$ in prescribed time, the bound integrated at optimal speed is the **exact minimum** of the inverse-generator action when the larger-eigenvalue projector is unchanged. For distinct endpoint projectors the action infimum is strictly larger, even without an upper bound on the energy gap or the speed of axis rotation.

The action and its mixed friction tangent are from [Qian, #6757](https://github.com/OpenRSI-Foundation/physics-commons/issues/6757). The new issue is global minimization over paths and exclusion of angular shortcuts at finite force, including sequences of unbounded controls. See [Movilla Miangolarra et al.](https://arxiv.org/abs/2606.00698) for the geometric setting and [Cavina et al.](https://arxiv.org/abs/1807.07450) for variational control in rotating frames.

## 1. Action and ordered spectral sums

Use $\hbar=k_B=1$, inverse temperature $\beta>0$, Hamiltonian $H=-\beta^{-1}\log\pi$ up to a scalar, and rank-one jumps $|a\rangle\langle b|$ with rates $k_{ab}=g_{ab}\sqrt{\pi_a/\pi_b}$ on a connected bidirectional graph, $g_{ab}=g_{ba}>0$. Use the usual commutator and Lindblad generator $L_\pi$. The levels of $\pi$ are ordered by energy and nondegenerate.

For a faithful density $\rho$ and velocity $v$, let $A(\rho,v)$ be the infimum of

$$
\sigma=-\operatorname{tr}v(\log\rho-\log\pi)
$$

over $L_\pi\rho=v$, with empty infimum infinite. Integrate along absolutely continuous faithful paths of duration $T$. These include physical paths from faithful preparations under smooth finite controls since the no-jump propagator is invertible at finite times. Infimizing the integral over paths gives a lower bound on all such protocols.

To see the monitored-current interpretation, freeze the frame and write $q_a=\rho_{aa}$. For one edge the infinitesimal count generator is $x(e^s-1)+y(e^{-s}-1)$ with $x=k_{ab}q_b$, $y=k_{ba}q_a$. Its Legendre asymmetry $I(-j)-I(j)$ at $j=x-y$ is $j\log(x/y)$ by shifting $s\mapsto\log(y/x)-s$. Summing edges gives $\sigma$ after adding $-\operatorname{tr}v\log\rho+\sum_a v_{aa}\log q_a$, by diagonal continuity. The correction uses the frozen frame.

Here is the useful form in a density eigenbasis $|i\rangle$ with eigenvalues $r_i$ in decreasing order. Put $U_{ai}=|\langle a|i\rangle|^2$. Expanding the trace, with one orientation per energy edge, gives

$$
\sigma=\sum_{ab}\sum_{i,j} U_{ai}U_{bj}
(k_{ab} r_j-k_{ba}r_i)\log\frac{k_{ab}r_j}{k_{ba}r_i}.
\tag{1}
$$

Indeed the log-$\rho$ term follows from jump gain at $i$ and loss at $j$, the log-$\pi$ term from their energy-basis populations and detailed balance. The commutator has zero trace against either log. Every term is nonnegative. The same expansion without logs represents the eigenvalue velocities by these currents from $j$ to $i$. At degeneracies choose a basis diagonalizing the first derivative in each degenerate eigenspace at a differentiability time. Ordered eigenvalues are absolutely continuous by the operator-norm eigenvalue perturbation bound, so this suffices almost everywhere.

For $p=\sum_{i\le k}r_i$, $1\le k<d$, define

$$
b_k(p)=2g_{\max}\sqrt{k(d-k)p(1-p)},\qquad
L(p,j)=2j\operatorname{asinh}(j/b_k(p)).
$$

Then

$$
A(\rho,\dot\rho)\ge L(p,\dot p).
\tag{2}
$$

Discard terms of (1) not crossing the cut. Orient all others into the top set, retaining their signs. Each cost is $2j_e\operatorname{asinh}(j_e/b_e)$ with $b_e=2g_{ab} U_{ai}U_{bj}\sqrt{r_i r_j}$ in its original indices. Omit zero overlaps. Convexity of $2z\operatorname{asinh}z$ and the perspective inequality combine these at total flux $\dot p$ and total scale $\sum b_e$. For each pair across the cut the two orientations of all energy edges give an overlap sum at most $\sum_{a,b}U_{ai}U_{bj}=1$. Thus $\sum b_e\le b_k(p)$ by Cauchy. Increasing the scale decreases the cost, proving (2).

For clarity, the full action retains the required tangent. At fixed simple faithful $\rho$, small cost forces $\pi\to\rho$. Indeed divergent edge ratios are impossible in (1), equivalently by log-sum over $i,j$ on each edge with $q_a\ge\lambda_{\min}(\rho)$. Connectivity ensures a faithful limiting Gibbs matrix. Zero in (1) then forces $r_i/\pi_a$ constant on all nonzero overlaps by connectivity and hence one. With ordered energy labels the frame is fixed up to phases at the simple limit. The derivative of $\pi\mapsto L_\pi(\rho-\pi)$ at $\rho$ is $-L_\rho$ on traceless matrices, invertible by primitivity. The inverse function theorem gives the unique small-cost inverse $\pi=\rho-L_\rho^{-1}v+O(\|v\|^2)$ and the quadratic form $-\operatorname{tr}v\,D\log_\rho[L_\rho^{-1}v]$. This is the mixed inverse-generator form of [#6757](https://github.com/OpenRSI-Foundation/physics-commons/issues/6757), with its symmetric polarization on Gibbs variations. The spectral lower bound alone need not retain angular friction.

## 2. Fixed-time calibration

Now $d=2$, $k=1$, $b(p)=2g\sqrt{p(1-p)}$. For each $E>0$ define $u_E(p)>0$ by

$$
\frac{2u_E^2}{\sqrt{b(p)^2+u_E^2}}=E,\qquad
u_E^2=\frac{E^2+E\sqrt{E^2+16b(p)^2}}8.
$$

Choose the unique $E$ with $\int_{p_0}^{p_1}dp/u_E(p)=T$. The integral decreases continuously from infinity to zero. Then

$$
\boxed{\int_0^T A\,dt\ge
B_T:=\int_{p_0}^{p_1}2\operatorname{asinh}(u_E(p)/b(p))\,dp .}
\tag{3}
$$

In fact $jL_j-L=2j^2/\sqrt{b^2+j^2}$. Strict convexity in $j$ therefore gives $L(p,j)\ge L_j(p,u_E)j-E$ with equality only at $j=u_E(p)$. Integrating the exact differential proves (3) even with reversals or contacts with $p=1/2$. Every faithful continuous path individually stays below one. On the increasing trajectory $\dot p=u_E$ choose the larger-probability projector as the ground state throughout and choose the dimensionless half-gap

$$
h=\frac{\beta(E_{\rm excited}-E_{\rm ground})}{2}
=\tfrac12\log\frac p{1-p}+\operatorname{asinh}(u_E/b).
$$

This is smooth and positive. The current $g(e^h(1-p)-e^{-h}p)$ is $u_E$, with cost $L$. This proves exact attainment for matching projectors.

## 3. Changing the projector costs strictly more

A pointwise strict inequality alone could leave the infimum unchanged. Suppose a sequence approaches (3). The nonnegative integrated residuals of (2) and of the supporting-line inequality both tend to zero.

First the eigenvalue curves converge uniformly to the prescribed scalar trajectory. Choose a compact interval $I\subset(1/2,1)$ containing $[p_0,p_1]$ in its interior and stop at first exit. On $I$ the supporting-line residual is uniformly superlinear in $|j|$ as $|j|\to\infty$, and away from $j=u_E(p)$ it has a positive minimum on compact sets. Splitting small, intermediate and large deviations gives $\int|\dot p-u_E(p)|\to0$ up to the stop. Lipschitz continuity of $u_E$ and Gronwall imply no exit for all sufficiently large indices.

On this compact shell put

$$
R(\rho,v)=A(\rho,v)-L_j(p,u_E)\dot p+E .
$$

This is nonnegative and its integral tends to zero. Near-zero residual forces vanishing speed of the larger-eigenvalue projector $P$. Here are details including the large-gap case.

* For any allowed control the speed obeys $\|v\|\le C(e^h+h+1)$, directly from the two jumps and commutator. Meanwhile the energy part of (1) is $2hg(e^h q_{\rm excited}-e^{-h}q_{\rm ground})$, and the remaining log-$\rho$ term is bounded in magnitude by $C\|v\|$. Both populations are uniformly bounded below. Thus the residual before taking the infimum grows at least as $c h e^h$ at large $h$. In particular $R/(1+\|v\|)\to\infty$ uniformly as $\|v\|\to\infty$ for feasible velocities.
* On bounded velocities any sequence with $R\to0$ has approximate realizing controls in a compact range of $h$, allowing zero in the closure. Pass to convergent subsequences of states and frames. Equality demands $\dot p=u_E(p)>0$. For a qubit the sum of the two crossing overlap weights is $z^2+(1-z)^2$ with $z=\operatorname{tr}(P P_{\rm ground})$. For nonzero flux equality in (2) forces this sum to be one. Both $z=0,1$ correspond to commuting projectors. The limiting velocity therefore commutes with $\rho$, giving $\dot P=0$.
* Explicitly $\dot P=(P v(I-P)+(I-P)vP)/(2p-1)$. Hence $\|\dot P\|\le C_I\|v\|$, and on bounded velocities the residual has a strictly positive lower bound wherever $\|\dot P\|\ge\epsilon$ for any fixed $\epsilon>0$, by the compactness argument. Integrating first over large velocities using superlinearity, then on the bounded part and letting $\epsilon\downarrow0$, gives $\int\|\dot P\|\to0$.

This contradicts any fixed nonzero endpoint projector distance. Thus even the action infimum lies strictly above $B_T$ for different projectors. The argument assumes the Hamiltonian producing the commutator is the one fixing the Davies rates. Independent unbounded unitary controls would change the problem.

[check.py](check.py) evaluates the scalar quadratures and tests (2) on 1,224 rotated-frame examples. See [output](check_output.txt) and [record](log.md). The result does not compute the exact noncommuting endpoint cost or solve the general multilevel minimization.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy, scipy. Compare with [check_output.txt](check_output.txt).
