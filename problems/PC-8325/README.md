# Thermal four-point fronts agree on growing space-time windows for all placements of the thermal weights

**PC-8325, partial result.** Consider the fixed positive temperature, bounded finite-range, translation-invariant one-dimensional spin-chain case with fixed Hermitian probes. In this case all four-point regulators, **including the adjacent half split**, have equivalent loss of signal in the sense below. Consequently regulators cannot have different ballistic velocities if they separate genuinely unscrambled and scrambled macroscopic regions. This does not identify the information velocity of the bare encoder, or require two fits at fixed contour heights to agree.

[Titov #3882](https://github.com/OpenRSI-Foundation/physics-commons/issues/3882), especially [Section 5](https://github.com/DTitovAI/physics-commons-research/blob/375aa194f409d6adb56c4b31b17056114d361b63/pc-8325-exterior-swap/proof.md), relates contours within a one-parameter orbit. The adjacent half split is outside the comparison with positive squares there. I use that orbit with **separate modular dressings of the probes** and get a positive square after averaging. The proof does not assume a link between a raw complex four-point function and any commutator front.

## Statement

Use the Heisenberg convention $W(t)=e^{itH}We^{-itH}$, and $\omega$ for the Gibbs expectation. Put
$$
 p=q_2+q_3,\quad h=q_3+q_4,\qquad
 D_q=\operatorname{Tr}(\rho^{1-p}W\rho^pW)
     \operatorname{Tr}(\rho^{1-h}V\rho^h V).
$$
Here and below traces with thermal powers stand for the thermodynamic limit at fixed arguments. Use the raw $F_q(x,t)$ in the question. In this translation-invariant setting $V_x$ is a translate of $V$. Write a bar for uniform average over **any** finite set of $L$ distinct sites and an interval of real times of length $T$. Take arbitrary sequences of these windows with $L,T\to\infty$, without a required relation between them. For every fixed $q$ the following are equivalent:
$$
\begin{aligned}
 &\overline{\operatorname{Re}(D_q-F_q)}\longrightarrow0,\\
 &\overline{|D_q-F_q|^2}\longrightarrow0,\\
 &\overline{\omega([W(t),V_x][W(t),V_x]^\dagger)}\longrightarrow0 .
\end{aligned}                                                    \tag{1}
$$
In particular the *signed* real deficit suffices. Its lower limit is nonnegative. The statement includes the faces and vertices of the simplex.

Suppose a raw front at speed $v_q$ has vanishing first (or second) signal in (1) on windows of spatial and temporal length $\lfloor\sqrt t\rfloor$ centered on $(\lfloor ut\rfloor,t)$ at every fixed $u>v_q$, with nonvanishing signal on each such ray in an open interval immediately below $v_q$. Then **all speeds so defined coincide**. Otherwise choose a ray just below the larger and above the smaller. Either signal criterion gives the same conclusion. The window scale can be replaced by any diverging sublinear lengths. A conventional front with uniform convergence to its baseline ahead and a nonzero real deficit behind satisfies this test.

## Analytic input and interpolation

Use the one-dimensional finite-range imaginary-time bounds and equilibrium clustering of Araki, see [Pérez-García and Pérez-Hernández](https://arxiv.org/abs/2004.10516). The needed facts are that $O(z)$ for a fixed local observable is entire in norm, uniformly bounded on each horizontal strip, with quasi-local values for fixed $z$, and that $\omega$ clusters under translations. Real-time norm conservation accounts for horizontal uniformity. Products under a single thermal trace, including formal negative powers below, can be read by moving each power across as an imaginary-time shift in finite volume. One then takes the limit on bounded quasi-local operators. Stationarity holds. No dynamical mixing rate is used.

We use this elementary observation on varying Hilbert spaces. Suppose $f_j(z)$ are entire Hilbert-valued functions uniformly bounded on each vertical strip. Suppose $\limsup_j\|f_j(a+iy)\|=M$ for every fixed $y\in\mathbb R$. If $b$ lies strictly between $a$ and $c$ then
$$
 \limsup_j\|f_j(b)\|\le M^{1-\theta} K_c^\theta,\qquad
 \theta=(b-a)/(c-a),\quad K_c=\sup_{j,y}\|f_j(c+iy)\|.
$$
Take a subsequence realizing the left side and a norming linear functional at $b$ for each member. A locally convergent scalar subsequence exists by normality, and the three-lines theorem applied to its limit gives the claim. In particular a vanishing norm at a real parameter transfers to any other fixed real parameter if imaginary shifts at the starting line preserve the limiting norm. The orientation of the strip can be reversed.

## A positive witness

Define for real $s$
$$
 X_s=\rho^{-sp/2}W(t)\rho^{sp/2}=W(t-i\beta sp/2),\qquad
 Y_s=\rho^{-sh/2}V_x\rho^{sh/2}=V_x(-i\beta sh/2),
 \qquad B_s=\overline{\omega([X_s,Y_s][X_s,Y_s]^\dagger)} .
$$
View the commutator as a vector with squared norm $B_s$, in the averaged right thermal Hilbert norm $\omega(AA^\dagger)$ (with the corresponding polarization). Continue **the vector** to complex $s$. Replacing $s$ by $s+iy$ translates real time by $\beta(p-h)y/2$ after common stationarity. At fixed $y$ this changes its squared norm by $O_y(1/T)$. Strip bounds are uniform in the windows. By the observation, $B_1\to0$ if and only if $B_0\to0$.

Set $X=X_1,Y=Y_1$. Direct multiplication gives
$$
 \omega(XYX^\dagger Y^\dagger)
  =F_q(x,t+i\beta\delta),\qquad
 \delta=q_2-(p-h)/2 .                                \tag{2}
$$
Indeed the four powers on the left are
$(1-(p+h)/2,(p-h)/2,(p+h)/2,(h-p)/2)$,
equal to $q+(\delta,-\delta,\delta,-\delta)$. Two of these powers can have opposite signs. The absolute change of the **average** from shifting $F_q$ is $O(1/T)$ by integrating around the rectangle in complex time and bounding the vertical sides. This estimate alone is for a signed average.

Both time-ordered products satisfy
$$
 \overline{\omega(XYY^\dagger X^\dagger)}=D_q+o(1),
 \qquad \overline{\omega(YXX^\dagger Y^\dagger)}=D_q+o(1).          \tag{3}
$$
To see this, use thermal cyclicity. The first expression inside the bar becomes $\omega((\rho^{-1}X^\dagger\rho)X\, YY^\dagger)$. The second becomes $\omega((\rho^{-1}Y^\dagger\rho)Y\, XX^\dagger)$. In both, one factor is a translate of a fixed quasi-local operator and the other a uniformly bounded real-time evolution. The translated factor minus its mean has spatial average tending to zero in either thermal Hilbert norm. Indeed in its squared norm the $O(RL)$ pairs at distance at most $R$ contribute $O(R/L)$, while the remaining covariance is uniformly small by taking $R$ large. Cauchy–Schwarz bounds the connected part uniformly in time, even for the **average of absolute values** by allowing arbitrary scalar phases on the translates. The disconnected expectations are $\omega(XX^\dagger)\omega(YY^\dagger)=D_q$ by cyclicity. This proves (3).

Expanding the square and using (2)–(3),
$$
 B_1=2\,\overline{\operatorname{Re}(D_q-F_q)}+o(1).                \tag{4}
$$
For the mean-square assertion, subtract $\omega(XYY^\dagger X^\dagger)$ from the left of (2). The remainder has squared modulus bounded by $\|X\|^2\|Y\|^2\omega([X,Y][X,Y]^\dagger)$, by Cauchy–Schwarz. The time-ordered deficit goes to zero in averaged square by the absolute-value version of (3) and boundedness. Thus $B_1\to0$ implies mean-square baseline convergence on the shifted line. Apply the interpolation observation again, now to the scalar window functions $F_q(x,t+i\beta s)-D_q$ in ordinary averaged $L^2$. This transfers convergence from $s=\delta$ to $s=0$. Cauchy–Schwarz gives the remaining implication in (1).

## Operational consequence and limits

If the hypotheses distinguishing a macroscopic front hold at all the temperatures considered, equality of the bare information speed with one of these raw speeds at every such temperature implies equality with **all** of them. This includes the four-quarter and the adjacent half-half choices. No one of them can then be operationally singled out by its speed. The issue of matching the common speed still requires a block information argument, as in [Couch et al.](https://arxiv.org/abs/1908.06993) and #3882. In applying local bounds to the encoder one must also respect the reversed Heisenberg sign, directions, and spanning-probe hypotheses in #3882. The proof here allows negative real times equally.

The constant-temperature, growing-window conclusion leaves open pointwise thin rays, finite-height fits without vanishing outside, spatial inhomogeneity and low-temperature limits that vary with time. It does not reinterpret finite-time numerical fits in [Sahu and Swingle](https://arxiv.org/abs/2005.10814). See also [Zhou, Gu and Zhang](https://arxiv.org/abs/2401.09524) and the [PRX Quantum reference on the card](https://doi.org/10.1103/prxquantum.5.010201).

Run `python -I -B check.py` with NumPy. The finite checks concern (2), the disconnected normalization and the commutator expansion.
