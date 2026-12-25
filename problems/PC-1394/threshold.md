# A density-dependent time criterion beyond the kinetic window

Here $|g|=1$. We combine the collision gas with exact chain estimates. The main point is to control **arbitrarily late times** at small density, although the passage to collision trajectories was only proved on compact intervals of scaled time.

In the $t$–$J$ chain let $r$ be the electron density. In EKS fix one singly occupied background color of probability $1-r$ and probabilities $r(\alpha/2,\alpha/2,1-\alpha)$ for the remaining colors as in [the collision limit](kinetic.md). The EKS result below assumes $\alpha$ bounded away from zero, and allows it to vary in that range. The statement concerns the joint limit $r\downarrow0,\ t\to\infty$.

* The normalized squared speed $M_2(t)/t^2$ tends to zero **if and only if** $rt\to\infty$. It tends to the free value two **if and only if** $rt\to0$.
* When $rt\to\infty$, the characteristic function of the step gradient on the ballistic scale tends to one at every fixed Fourier argument. Tested against any smooth function on the ballistic window the response collapses to a point at zero. When $rt\to0$ the profile instead has the free arcsine limit. For finite $rt\to\lambda>0$ and converging split use the nontrivial law (K1).
* For **every** fixed $0<\theta<2$ the first and last times at which $M_2(t)/t^2=\theta$ have order $1/r$. The first time at which the normalized current correlation $K(t)=\theta$ has the same order. There is no claim here about the last crossing of the instantaneous current correlation.

In particular the zero-spin-bias response close to a pure background leaves its ballistic regime on a determined density scale. This result does not fix the width or the shape at the smaller scales reached later.

## 1. From the gas to the chain

Let $V_r(t)=\sqrt{M_2(t)}$ and suppress the color split. By the integrated-current identity,
$$
       V_r(t+u)\le V_r(t)+V_r(u),\qquad
       V_r(t)\le\sqrt2\,t.                                        \tag{T1}
$$
The second estimate is the norm of the initial current divided by $\sqrt\chi$. These constants are uniform. For a fixed limiting split the kinetic convergence gives
$$
       r V_r(L/r)\longrightarrow L\sqrt{m_\alpha(L)}
             \quad (L>0),                                        \tag{T2}
$$
where $m_\alpha$ is the scaled gas second moment in (K5). Rescale the Poisson positions and times of (K1) by $L$. The intensity is now one and the elapsed time $L$. The [area argument for the two-color gas](gas.md) and [its graded extension](graded_gas.md) prove $m_\alpha(L)\to0$ as $L\to\infty$ for each $\alpha>0$ covered here.

Along any sequence with $rt\to\infty$, take a subsequence on which the split converges to a positive limit. For each fixed $L$, split $t$ into blocks of length $L/r$ and one remainder. By (T1)
$$
       V_r(t)/t\le V_r(L/r)/(L/r)+\sqrt2\,L/(rt).
$$
The upper limit is at most $\sqrt{m_\alpha(L)}$ by (T2). Now send $L$ to infinity. Subsequence compactness proves the assertion uniformly on compact sets of positive splits. This step requires only iterated limits in the gas theorem.

Conversely [the uniform lower bound (N1)](uniform.md), using $r_*=r$ near the pure background and $U(t)\le\sqrt2\,t$, gives
$$
                  V_r(t)/t\ge c/(1+\sqrt2\,rt) \qquad(t\ge1).
$$
Thus convergence to zero requires $rt\to\infty$. To see why convergence to the free value requires $rt\to0$, take any subsequence with $rt\ge\varepsilon>0$ and positive limiting split. For some small $0<L<\varepsilon/2$, $m_\alpha(L)<2$ by (R4) of [the profile expansion](profile.md). Full blocks of length $L/r$ cover at least half the observation interval, and each has speed bounded strictly below $\sqrt2$ for all sufficiently small $r$ by (T2). Use (T1) for the remainder. This excludes convergence to the free value on the subsequence. Sufficiency follows from (K1).

## 2. What the moment controls for the signed profile

For clarity, denote the Fourier function of the normalized response by $F_r(k,t)$. By Section 7 of [the width proof](lower.md), it is real and
$$
          1-F_r(k,t)=\frac{|1-e^{ik}|^2}{2\chi}\,
                              \|I^s(k,t)\|^2,\qquad |F_r|\le1 .
$$
The absolute bound follows by Cauchy–Schwarz in the fiber. In (14) of the same proof, the constant for the spin current can be taken independent of filling after division by $\sqrt\chi$, because the current is a centered two-site word with constant initial fiber and $\|L(k)-L(0)\|\le C|k|$. Variation of constants gives explicitly
$$
      \chi^{-1/2}\|I^s(k,t)\|
           \le V_r(t)+C |k|\int_0^t V_r(u)\,du .
$$
For $k=p/t$ and $rt\to\infty$ the right side divided by $t$ tends to zero. Use dominated convergence after setting $u=st$, with domination from (T1). Thus $F_r(p/t,t)\to1$. The signed response has a uniform exponentially small tail outside a sufficiently large ballistic cone by (K3) and locality. Fourier inversion and the bound one now give convergence against smooth tests after cutoff on that cone. This works also for the cut-transfer function $|x/t|/2$, whose smooth compact truncation away from infinity has an integrable Fourier transform because the second distributional derivative is a finite measure. In particular transfer across a cut is $o(t)$. For any **fixed** filling, (U1) and the same argument give the ballistic-scale collapse independently of the gas.

## 3. First and last crossings

The estimate $0\le 2-K(u)\le C r(1+u)$ from the proof of (K5) implies the same bound for the squared-speed loss after integrating the current. Hence both observables stay above $\theta$ for $0\le t\le c_\theta/r$ when $r$ is sufficiently small. Their continuous values at zero are two. The joint late-time limit just proved gives $M_2(t)/t^2<\theta$ for every $t\ge C_\theta/r$ for all sufficiently small $r$, since otherwise sequences violating the limit with $rt\to\infty$ could be selected. Continuity gives the two crossings of the squared speed, possibly coincident. Since
$$
        M_2(t)/t^2=2\int_0^1(1-s)K(st)\,ds ,
$$
a current value below $\theta$ must already have occurred by $C_\theta/r$. This proves the orders of the claimed times. For thresholds near two, [the density expansion](profile.md) also gives the limiting constants for the first crossings.
