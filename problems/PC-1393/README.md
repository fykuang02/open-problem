# When mobile charge defects first enhance SU(N) wall transfer

[Physics Commons PC-1393](https://openrsi.foundation/openrsi-physics/commons/p/PC-001393/) · Partial result for the full microscopic Hubbard chain

For a specified infinite-temperature flavour wall with a dilute charge admixture, defects first **decrease** linear-response transfer, then **increase** it. I determine the first reversal time on the interaction scale and a subsequent window where real defects dominate the clean background. This concerns the approach to exchange dynamics. It does not determine the fate of KPZ scaling at late times.

## Preparation and observables

Use $\hbar=1$, hopping $\kappa>0$ (the problem's $t$), time $\tau$, and

$$
 H=-\kappa\sum_{j,a}(c_{j+1,a}^\dagger c_{j,a}+c_{j,a}^\dagger c_{j+1,a})
   +U\sum_j n_j(n_j-1)/2,\qquad U>0,\quad N\ge3 .
$$

First take a finite open chain with a central cut, then move the ends to infinity. Independently at each site take $n=0,1,2$ with probabilities $(x,1-2x,x)$, respectively. Each defect type has density $x$, mean filling is one. Conditional on $n$, an occupied flavour subset $S$ has probability

$$
 \binom Nn^{-1}(1+\mu\,s_j Q(S)),\qquad
 Q(S)={\bf1}_{1\in S}-{\bf1}_{N\in S},
$$

where $s_j=+1$ on the left and $-1$ on the right. This specifies the doublon bias, which matters for the result. The charge sector is initially diagonal, with no spatial pairing imposed between a hole and a doublon. Evolution allows all occupancies.

Let $T_x$ be the derivative at $\mu=0$ of the increase of total $Q$ on the right. Write $y=\kappa\tau$, $z=U\tau$, $\lambda=\kappa/U$, $s(u)=\sin(u)/u$, $s(0)=1$. Define

$$
 a=(1-2x)\frac{3N-2}{N^2},\quad
 c=(1-2x)\frac{(N-2)(N+1)}{N^2(N-1)},\quad
 b=\frac{4(1-x)}{N}-\frac{4x(N-2)}{N(N-1)},\qquad
 F_x(z)=a-[b-c\cos^2(z/2)]s(z/2)^2 .
$$

## Results

1. Uniformly in real $z$, for sufficiently small $|y|$,
$$
 T_x-T_0=4xy^2[F_x(z)+O_N(y^2)] .
$$
For $0<x\le 1/4$ and small enough $\lambda$, the first positive sign change occurs at
$$
 U\tau_{\rm rev}=z_*(N,x)+O_N(\lambda^2),
 \qquad F_x(z_*)=0,\quad 0<z_*<2\pi .
$$
The root in this interval is unique. For $N=3,x=0.01$ it is approximately $2.442351468$. Transfer here is measured per unit bias, without dividing by initial polarization.
2. In the joint limit $x\to0$, $y\to0$, $\lambda/(\sqrt{x}\,y)\to0$ at fixed $N$,
$$
 T_x\sim 4\frac{3N-2}{N^2}x\,y^2,\qquad T_0=o(xy^2).
$$
Thus when $x\gg\lambda^2=(J/2\kappa)^2$ there is a window $1/(U\sqrt{x})\ll\tau\ll1/\kappa$ in which defect transport dominates. This is a sufficient early-time regime, not a necessary density threshold or a hydrodynamic crossover.

## Charge channels

Work in the interaction picture of the onsite term. For a labelled flavour present on the left and absent on the right, the hop from occupations $(n,m)$ changes interaction energy by $U(m-n+1)$. Its first-order amplitude squared is $y^2 s((m-n+1)z/2)^2$. In a diagonal preparation one can compute the transfer by summing transition probabilities times the change of right charge. Only hops across the cut contribute at second order.

For a uniform size-$n$ subset, $\mathbb E[{\bf1}_{a\in S} Q(S)]=q_a u_n$ with $q_a={\bf1}_{a=1}-{\bf1}_{a=N}$ and $u_n=n(N-n)/[N(N-1)]$, by counting subsets containing one given flavour or a given pair. Differentiating the initial weight gives the factor $Q_L-Q_R$ on the bond. Since $\sum q_a^2=2$ and the two orientations give equal averages after interchanging the sites, the coefficient for an ordered donor/receiver pair, after taking out $4y^2$, is

$$
 p_n p_m\,[u_n(1-m/N)+(n/N)u_m] .
$$

Writing $p=1-2x$, group the six possibilities by the absolute energy cost:

| Cost in units of $U$ | $(n,m)$ | Coefficient |
|---|---|---|
| 0 | (1,0), (2,1) | $A_0=x a$ |
| 1 | (1,1), (2,0), (2,2) | $A_1=p^2/N+2x^2 u_2$ |
| 2 | (1,2) | $A_2=x c$ |

The $(1,2)$ channel includes triples. The second-order answer is $4y^2\sum_{j=0}^2 A_j s(jz/2)^2$. Subtracting the clean term and using $s(z)=s(z/2)\cos(z/2)$ gives $4xy^2 F_x(z)$. Across a bond with equal bias on its two sites the averaged transfer vanishes at this order by reflection. Thus to this order the profile changes only at the two sites of the cut, by opposite amounts.

## Uniform control and the thermodynamic limit

Here are explicit majorants to justify the subtraction even for very small $x$. Give every bond an independent hopping variable on the finite chain. A monomial in the transfer vanishes unless its distinct bonds form a connected interval containing the cut. Indeed set all other bonds to zero before taking that coefficient. Components not crossing the cut conserve their entire right charge contribution, and the component crossing the cut evolves independently. The hopping terms are even fermion operators, so disjoint components commute. The normalized initial product state then eliminates spectators. Odd total degree also vanishes, by the staggered change of sign of fermion operators.

For a surviving monomial of total degree $r$, expand probabilities in two ordered Dyson series on that interval. There are at most $\sum_{k=1}^r k k^r\le r^{r+2}$ ordered bond lists over all connected supports (concatenate the two lists for each fixed split). At each step a given flavour has at most one allowed direction on a chosen edge. Thus there are at most $N^r$ paths per list for each fixed initial configuration, with the two amplitudes together using $r$ steps. Matching final configurations only reduces this count. The change of charge is bounded by $r$ and the derivative of the initial conditional probability costs at most $r+1$ relative to its unbiased value. The time simplex factors summed over splits give $2^r/r!$ in units of $\tau^r$. A bound on the absolute degree-$r$ contribution is therefore

$$
 M_r = r^{r+3}(r+1)(2N|y|)^r/r! .
$$

For the contrast with the clean sample, couple the initial charges on this interval. The probability of any defect is at most $2x(r+1)$. Subtract the two conditional expectations on that event to obtain the bound $4x(r+1)M_r$. All coefficients stabilize as the ends recede. Since $r!\ge (r/e)^r$, the series and these majorants converge for $2eN|y|<1$. In particular, on $|y|\le 1/(4eN)$ the contrast tail from degree four is $O_N(xy^4)$, uniformly in $z$. This is stronger than bounding two separate remainders independent of $x$.

There is an additional suppression in the clean sample. Only final configurations with changed right charge count, so each of the two amplitudes must contain at least one hop. Starting with all sites singly occupied, the first allowed hop always costs $U$. Integrate its earliest time first on **each** branch. With later times fixed the absolute integral is bounded by $2/U$ instead of $\tau$. For a split $m,r-m$ this leaves the two ordered volumes with factorials $(m-1)!$ and $(r-m-1)!$. Summing gives the improved bound $M_r\,r(r-1)/z^2$ for $z\ne0$. Consequently $|T_0|\le O_N(\lambda^2)$ throughout the indicated small-$y$ interval. Together with $F_x(z)=a+O_N(z^{-2})$ this proves the second result.

## Reversal

$F_x(0)=-2/[N(N-1)]$ while $F_x(2\pi)=a>0$. Put $u=z/2$. The function $(b-c\cos^2 u)s(u)^2$ is strictly decreasing on $(0,\pi)$. In fact $b>4c$ by linearity in $x$ and checking $0,1/2$. Half the logarithmic derivative is

$$
 \frac{c\sin u\cos u}{b-c\cos^2 u}+\cot u-\frac1u<0 .
$$

The fraction is at most $u/3$, and $1/u-\cot u>u/3$ follows by differentiating $\sin u-u\cos u-(u^2/3)\sin u$ from zero. This proves simplicity. For $0\le x\le1/4$ the roots stay in a compact interior interval and the slopes there at the roots are uniformly bounded below by continuity. For $y=\lambda z$ the normalized contrast differs from $F_x$ by $O_N(\lambda^2)$ throughout the first lobe. It has opposite signs outside a strip of width $O_N(\lambda^2)$ around the root, on the respective sides. Continuity and analyticity for each fixed positive $\lambda$ and small $y$ give the first sign change claimed above. Analyticity locally on real time also follows from the same series: each hop adds at most $N$ in absolute interaction frequency in units of $U$, giving an extra factor at most $\exp(rN|\operatorname{Im}z|)$ for the analytic continuation of the two branches.

## What changes if the initial polarization is held fixed?

The initial left polarization per unit bias is $\chi_x=2(1-2x/(N-1))/N$ by the same subset count. For the comparison $T_x/\chi_x-T_0/\chi_0$, replace the prefactor $4xy^2$ by $4xy^2/\chi_x$ and the leading function $F_x$ by

$$
 F_x^{\rm norm}(z)=F_x(z)+\frac{2s(u)^2}{N(N-1)}
 =a(1-s(u)^2)-c\sin^2(u)s(u)^2,\qquad u=z/2.
$$

Indeed the numerator after multiplication by $\chi_x$ acquires $2x T_0/(N-1)$, whose higher-order terms are $O_N(xy^4)$. In the first lobe the new leading sign is the sign of

$$
 \frac{u^2-\sin^2 u}{\sin^4 u}-\frac{c}{a}.
$$

The first term increases strictly from $1/3$ to infinity. For $u\ge\pi/2$ this follows directly by differentiating numerator and denominator. Below $\pi/2$ the derivative has the sign of $u\tan u+\sin^2u-2u^2$, positive since $\tan u>u+u^3/3$ and $\sin u\ge u-u^3/6>0$ there. The former bound follows by integrating $1+\tan^2u>1+u^2$.

Now $3c-a$ has the sign of $N-4$. At fixed $0<z<2\pi$ the normalized leading contrast is strictly positive for $N=3,4$, whereas for $N\ge5$ it changes from negative to positive at a unique interior point. This statement concerns the leading function. At $N=4$ its small-$z$ quadratic term cancels, so it does not give a uniform sign down to arbitrarily small $z$ at fixed finite $U$. This distinction separates a change in prepared polarization from a change in transport.

## Checks and context

Run `python -B -I check.py` with NumPy. [Output](check_output.txt) checks the six channels by labelled enumeration for $N=3,\ldots,7$, tests four-site evolution with all three-flavour states, and bisects the leading root. The $x=0$ roots are for the continuous dilute contrast coefficient only. Neither a four-site fit nor a projected exchange model is used in the proof.

[Ye et al.](https://arxiv.org/abs/2205.02853) motivate the clean-chain transport experiment. [Moca et al.](https://arxiv.org/abs/2306.11540) study KPZ behaviour in the two-flavour Hubbard setting. Here the scales $U^{-1}$ and $\kappa^{-1}$ are resolved in the microscopic model. The argument does not cover $\tau$ of order $J^{-1}$ or the late-time scaling profile.
