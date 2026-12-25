# A 41-word parity test for two overlapping exchanges with linear error bounds

**PC-10571, partial result.** I treat the two-order verification branch on a fixed-total-parity qubit. I give a finite table of terminal parity expectations and a robustness theorem for the two channels jointly, with unknown initial state and unknown binary detector. The bounds are linear in the maximum expectation error. This is a conditional analysis of a proposed test. I have no new dot-device measurements or demonstrated exchange hardware.

## 1. Operations and observable words

On the two chains in the even total sector choose $Z=i\gamma_1\gamma_2$ with positive eigenstate $|ee\rangle$ by choice of orientation, and $X=i\gamma_2\gamma_3$. Then $Y=iXZ$. They square to one and anticommute by the Majorana relations. Choose the relative basis phase so $X$ interchanges $|ee\rangle,|oo\rangle$. The candidate exchanges
$$
 A=B_{12}=e^{-i\pi Z/4},\qquad B=B_{23}=e^{-i\pi X/4}
$$
act as positive quarter turns $S_A,S_B$ around $z,x$ on the Bloch sphere. In particular $B|ee\rangle=(|ee\rangle-i|oo\rangle)/\sqrt2$. The opposite convention can change the indicated phase. The two physical controls must each return the device to the same operating point with the same accessible qubit.

Words here are **chronological**. For example $BA$ means apply $B$ then $A$. In each shot reset, prepare the same nominal even-even state, execute a word and read the first chain parity as a sign. Let $1$ mean the empty word.

| axis $j$ | positive prefix $p_{j+}$ | negative prefix $p_{j-}$ | analyzer suffix $q_j$ |
|---|---|---|---|
| $x$ | $BA$ | $BBBA$ | $AB$ |
| $y$ | $BBB$ | $B$ | $B$ |
| $z$ | $1$ | $BB$ | $1$ |

Measure $p_{j\pm}\,m\,q_i$ for each insertion $m\in\{1,A,B,AA,BB\}$. There are 90 labels but only **41 distinct words**, of length at most eight. The ideal mean is $\pm(S_m)_{ij}$ with $S_1=I$. This follows from $S_Ax=y$, $S_Ay=-x$, $S_By=z$, $S_Bz=-y$. In particular, reading parity directly after $BA$ and $AB$ gives **zero in both cases**. Appending the common analyzer $AB$ gives means 1 and 0. Using both orders with this analyzer avoids a blind comparison.

Let $\delta$ bound the largest true absolute deviation from the table. The analyzed means alone imply
$$
 \|\mathcal A\circ\mathcal B-\mathcal B\circ\mathcal A\|_\diamond
 \ge 1-2\delta.
$$
Here $\mathcal A,\mathcal B$ denote the actual channels. This follows by testing their output difference on the actual reset state against the common analyzed sign observable, of norm at most one. This particular conclusion does not require a two-dimensional system. It does require fixed channels on the physical system being compared. A pulse-history-dependent detector could fake it.

## 2. What all the means force

**Assumptions.** The full active system between operations is one qubit. There is a single initial density matrix, one terminal two-outcome measurement, and two fixed context-independent trace-preserving completely positive maps. There are no unmodeled persistent ancillary degrees of freedom. Readout errors are allowed in the unknown measurement. The test does not justify postselection on surviving shots or on a favorable total parity. A separate bound on the effect of model violations on entire-word means may be added to $\delta$.

Write gate action as $r\mapsto T_m r+t_m$ in real Bloch coordinates. Each $T_m$ is a contraction since it sends antipodal differences into differences of states. Denote the actual prefix states by $r_{j\pm}$ and the analyzed mean on any input by $\alpha_i+v_i^t r$. Positivity implies $|\alpha_i|+\|v_i\|\le1$. For $0\le\delta\le0.005$ set
$$
 e=\frac{6\delta}{1-3\delta},\quad b=2e+e^2,\quad a=\frac b{1-b},\quad
 l=\sqrt{1-2\delta-a},\quad h=\sqrt{1+a},\quad
 \rho=\max(1-l,h-1).
$$
All denominators are positive on this range. There is a **common orthogonal** matrix $O$ such that, in Euclidean and induced operator norms,
$$
\begin{aligned}
 \|T_m-OS_mO^t\|,\quad \|t_m\|&\le D_g=(he+2\rho)/l,\\
 \|r_{j\pm}\mp Oe_j\|&\le D_p=\rho+2\sqrt3\,\delta h/(1-3\delta),\\
 |\alpha_i|&\le\delta,\qquad
 \|v_i-Oe_i\|\le D_v=(3\delta+\rho)/l.
\end{aligned}
$$
The gate bound applies in particular to the two single exchanges. At $\delta=0.001$, $D_g<0.02048$, $D_p<0.01064$, $D_v<0.01021$. The small-error range quoted here is for certification of the whole table. The simpler order witness remains informative at much larger deviations.

**Proof.** Form $V$ with rows $v_i^t$ and $R$ with columns $(r_{j+}-r_{j-})/2$. Taking the signed half differences cancels translations and offsets. Thus $M=VR$ differs from $I$ entrywise by at most $\delta$, and $V T_m R$ differs from $S_m$ by the same bound. Matrix norms of the errors are at most $3\delta$. Invertibility follows. In particular
$$
 C_m=R^{-1}T_mR=M^{-1}VT_mR=S_m+\Delta_m,\qquad\|\Delta_m\|\le e .
$$
Let $G=R^tR$. Each diagonal entry lies between $(1-\delta)^2$ and 1 by the corresponding diagonal test and the row and column norms. Moreover $C_m^t G C_m\le G$ by contraction. Expanding gives
$$
 S_m^t G S_m-G\le b\|G\| I .
$$
For each pair of distinct axes take a tested half-turn $AA$ or $BB$ with opposite signs on that pair. The corresponding two-dimensional principal block on the left has diagonal zero and off-diagonal $-2G_{ij}$. Its largest eigenvalue is $2|G_{ij}|$. This is where the extra insertions improve the dependence on the error. Every off-diagonal row sum is at most $b\|G\|$, so $\|G\|\le1/(1-b)$ and these row sums are at most $a$. Thus the singular values of $R$ lie in $[l,h]$.

In the polar decomposition $R=OU$, $\|U-I\|\le\rho$. Conjugating $C_m$ back to physical coordinates costs at most $he/l$ for $\Delta_m$ and $2\rho/l$ for $[U,S_m]U^{-1}$. This proves the linear-part estimate. If $t_m\ne0$, choose a unit vector whose image under $T_m$ points along $t_m$, possible since the least singular value is at least $1-D_g>0$. The output lies in the unit ball, so $\|t_m\|\le D_g$.

The two diagonal means with opposite inputs force $|\alpha_i|\le\delta$ by $|\alpha_i|+\|v_i\|\le1$ and $\|v_i\|\ge1-\delta$. For each prefix pair, its midpoint $u_j$ satisfies $\|Vu_j\|\le2\sqrt3\,\delta$ by averaging the two means in each analyzer. Use $V^{-1}=RM^{-1}$ and the polar bound to obtain $D_p$. Finally $VO=MU^{-1}$ gives $D_v$.

The corresponding gate diamond error is at most $4D_g$. Indeed the channel difference sends the identity and each Pauli to a traceless Pauli vector of length at most $D_g$, hence trace norm at most $2D_g$. Expand any input with arbitrary reference as $\frac12\sum_{\mu=0}^3\sigma_\mu\otimes X_\mu$. Each $X_\mu$ has trace norm at most the input trace norm by duality, giving the claim.

## 3. Interpretation on the dot chains

The frame ambiguity is real. A parity-only experiment cannot determine complex conjugation of the whole apparatus. Both $OS_mO^t$ are proper rotations even when the frame is reflected. Without a physical anchor the theorem identifies the qubit representation up to this frame. Suppose the raw detector independently differs from physical $Z$ by at most $\xi$ in expectation on every qubit state. Then $\|Oe_z-e_z\|\le D_v+\xi$ by testing opposite states. Rotating the frame by the shortest correction to align these axes costs at most this much in operator norm. In that aligned frame the one-exchange and two-exchange outputs on reset differ in Bloch norm from $-y$ and $-z$ by at most $D_p+D_v+\xi$, since $B$ and $BB$ themselves are prefixes. Thus one obtains an equatorial coherent state up to relative phase and the transferred parity state, each with target pure-state fidelity at least $1-(D_p+D_v+\xi)/2$. Without the detector anchor these statements are relative to the reconstructed frame only.

With independent resets and $N$ trials per distinct word, use the largest empirical deviation plus $\sqrt{2\log(82/\alpha)/N}$ for simultaneous confidence $1-\alpha$ by Hoeffding's inequality. If an independently bounded fraction $\eta$ of trials per word can have arbitrary outcomes in a contamination mixture, add $2\eta$. This does not turn coherent leakage into a stochastic mixture. Randomizing the word order helps diagnose drift but cannot certify the assumed memory bound.

[Tsintzis et al.](https://arxiv.org/abs/2306.16289) set out the dot-chain roadmap. [Miles et al.](https://arxiv.org/abs/2501.16056) analyze an ancillary-dot exchange geometry and control errors. [Zatelli et al.](https://arxiv.org/abs/2607.09511) report parity oscillations, which do not furnish this table. General dimension-bounded certification without trusted state preparation or measurement is developed in [Sound certification of memory-bounded quantum computers](https://arxiv.org/abs/2411.04215). The contribution here is the particular two-generator parity table, the half-turn metric estimate and explicit linear, common-frame bounds. The test can also pass on ordinary calibrated coherent rotations. Establishing the microscopic exchange path, maintaining separated sweet-spot modes and checking path or speed robustness would require independent physical evidence. In particular this does not certify a holonomy from a finite table.

Run `python -I -B -X utf8 check.py` with NumPy. It enumerates the words, checks the order witness and tests all three estimates on noisy gate sets with arbitrary frames and nonunital channels. These are synthetic consistency checks.
