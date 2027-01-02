# Identifying a clone hierarchy from compression and return distributions

The [hard-disk study, Figs. 3–4 and Eq. (1)](https://ludovicberthier.github.io/divers/pnas.2218218120.pdf) distinguishes broadening toward small distances from irreversible escape by a return to preparation pressure. The [earlier landscape study](https://ludovicberthier.github.io/divers/PhysRevX.9.011049.pdf) and [Gardner review](https://arxiv.org/abs/2206.07868) discuss the hierarchical interpretation. I give a stochastic theory of this protocol with a falsifiable inverse solution. Under its assumptions the full **two families of histograms**, without following individual clones through the cycle, determine the structural clock, the hierarchy of variance reductions, its collision probabilities and its activation rates. There is also an asymptotic prediction for how the sign-change pressure moves with preparation and observation window.

This is a model for the ensemble of quenched samples. Its conclusions are conditional. No microscopic rates or fitted crossover pressures for actual disks are claimed.

## Independent clones given one landscape

At a chosen reduced pressure $Z$ and preparation, start the aging clock after rapid vibration equilibration. Let $u=\log(1+t_w/t_0)$ with fixed calibrated $t_0$. The arguments also apply in any specified increasing clock. Use $2k$ effective real modes for relative displacements, with squared distance normalized by $4k$ when summing the squared differences between two independent clones. The shape $k$ is a positive integer. At high pressure let $d>0$ be the initial single-mode variance and take the close-pair cutoff to be $d$. The reference variance on return is $d_R>0$. These scales can be measured separately in short-time control experiments. Assume a common displacement calibration across pressures and fixed cutoffs over the waiting window.

1. Each clone acquires irreversible independent Gaussian displacements of variance $s>0$ per mode per event, at Poisson rate $r>0$ in $u$. Keep these displacements on decompression.
2. Each clone also descends a rooted tree, taking successive independent exponential times of rates $\lambda_1,\ldots,\lambda_m>0$. At depth $j$ select a child using probabilities $p_{ja}$ common to all parents at depth $j-1$. Each node at depth $j$ carries an independent Gaussian center increment of variance $h_j-h_{j-1}$ per mode, with $0=h_0<h_1<\dots<h_m<d$. The increments form the quenched landscape. A clone at depth $j$ uses the sum of increments on its path plus independent Gaussian vibrations of variance $d-h_j$. On return erase this entire part and use independent Gaussian vibrations of variance $d_R$.
3. All draws have mean zero for Gaussian variables, with independent equal-variance components. Clones share only the landscape. Tree choices and event clocks are independent of node increments and of structural motion. The short return readout is assumed to leave no additional aging. The model lets structural events displace the cage independently of the reversible hierarchy. Complete loss of sub-basin memory on each structural event would violate this assumption.

Put $c_j=\sum_a p_{ja}^2$, $w_j=\prod_{i=1}^j c_i$ and
$$
 A_j(u)=\Pr\!\left(\sum_{i=1}^j {\rm Exp}(\lambda_i)\le u\right).
$$
Write $H$ for the shared variance of the deepest common prefix of two clones. Then
$$
 \Pr(H\ge h_j)=w_j A_j(u)^2=:W_j(u).
$$
Both paths must reach the node, which is why a single-clone activation distribution is squared. Put $W_0=1$, $W_{m+1}=0$. After averaging over the landscape and clones, common center increments cancel. Two nonshared suffixes, even if their lengths differ, each have total variance $d-H$ including vibrations. If $N$ counts both clones' irreversible events, $N\sim{\rm Poisson}(2ru)$ and $N$ is independent of $H$. Thus the **marginal** distance laws are
$$
 D_H\ \stackrel{d}{=}\ G(d+sN/2-H),\qquad
 D_R\ \stackrel{d}{=}\ G(d_R+sN/2), \tag{1}
$$
where $G\sim{\rm Gamma}(k,\text{rate }k)$ is independent of the mixing variables in each marginal. The common symbol $G$ does not specify the joint noise between readings. This gamma factor follows directly from the $2k$ squared Gaussian coordinates. The assumption of independent effective modes is testable via the control histograms.

Write $f(x)=\Pr(G\le d/x)$, strictly decreasing, and $b_j(v)=f(d+v-h_j)-f(d+v-h_{j-1})>0$. The high-pressure close probability is
$$
 F(u)=\mathbb E_N\left[f(d+sN/2)+
 \sum_{j=1}^m W_j(u)b_j(sN/2)\right]. \tag{2}
$$
Replacing $d$ in the numerator of $f$ by a general histogram threshold gives the full CDF. Equations (1)–(2) allow arbitrary unequal rates. They predict a finite-time competition because the hierarchy saturates, while $F$ tends to zero at fixed $r>0$ as $u\to\infty$. A persistent high-pressure plateau would require modifying that clock. For $r=0$ the close probability is nondecreasing.

## Recovery and rejection tests

Assume ideal population distributions over waiting times, known $d,d_R,k$ and a fixed finite number $m$ of levels, possibly unknown. Divide each order-$l$ raw moment of distance by
$$
 g_l=\mathbb E G^l=\prod_{a=0}^{l-1}(1+a/k)
$$
to obtain the moments of its mixing scale. Perform all subsequent centering **after** this division. Write $V=sN/2$. Its reconstructed return mean $M$ and variance $U$ give
$$
 M=rsu,\qquad U=rs^2u/2,\qquad s=2U/M,\qquad r=M/(su).
$$
Subtracting $d_R$ must precede computing $M$. Each waiting time must give the same $s,r$ at fixed pressure. This already rejects some irreversible models.

The reconstructed high-pressure scale minus $d$ has law $V-H$. Its moments give successively the moments of $H$:
$$
 \mathbb E(V-H)^l=\sum_{a=0}^l {l\choose a}
 \mathbb E V^{l-a}(-1)^a\mathbb E H^a .
$$
Independence is essential. Since $H$ is supported in $[0,d]$, this uniquely determines its law. More concretely, at any $0<u<\infty$ each atom has positive mass. The moment matrix $[\mathbb E H^{i+j}]_{0\le i,j\le l}$ first becomes singular at $l=m+1$ by the Vandermonde rank formula. A kernel vector gives the polynomial vanishing at the $m+1$ atoms. Solve for the weights by the first $m+1$ moments. With known $m$ one can use the same recipe. Negative masses, extra atoms in successive waits, varying support points or violation of the moment inequalities falsify the ideal model. High-order inversion can be ill-conditioned in finite data, especially for rare deep levels.

Finally $w_j=\lim_{u\to\infty} W_j(u)$, $c_j=w_j/w_{j-1}$ with $w_0=1$, and $A_j=\sqrt{W_j/w_j}$. For $p>0$ put $L_j(p)=\int_0^\infty e^{-pu}d A_j(u)$, $L_0=1$. Then
$$
 \frac{L_j(p)}{L_{j-1}(p)}=\frac{\lambda_j}{\lambda_j+p}.
$$
This identifies **ordered** activation rates, even when repeated. For exact wait curves known on an open interval the same identifiability follows by real analyticity of the finite pure-birth transition probabilities. Analytic continuation here is an identifiability argument, not a recommended numerical estimator. Pair histograms cannot identify the full vector of child probabilities from $c_j$ alone.

## Moving sign change and preparation dependence

Fix $0\le u_1<u_2$ and abbreviate $\lambda=\lambda_1$. Consider a slow regime $\lambda_j=O(\lambda)$, $r=O(\lambda^2)$ with $d,h_j,s,k,c_j$ fixed in the window and $\lambda\downarrow0$. Expanding (2) gives
$$
 \frac{F(u_2)-F(u_1)}{u_2-u_1}
 =c_1\lambda^2(u_1+u_2)[f(d-h_1)-f(d)]
 -2r[f(d)-f(d+s/2)]+O(\lambda^3). \tag{3}
$$
Indeed the chance of two or more irreversible events is $O(r^2)$, $A_1^2=\lambda^2u^2+O(\lambda^3)$, and $A_j^2=O(\lambda^{2j})$ by the ordered-time simplex. Products of an irreversible event and a shared level cost $O(r\lambda^2)$. This gives a quadratic activation criterion against a linear escape rate. In particular the sign measured in a later pair of windows can differ even at fixed pressure. At $u=0$ the initial derivative for $r>0$ is negative.

For an explicit preparation comparison, assume $r=A e^{-bZ}$, $\lambda_j=L_j^* e^{-aZ}$ with $b>2a>0$ and all other parameters constant in a local pressure interval. Let
$$
 D_*=f(d)-f(d+s/2),\qquad G_*=f(d-h_1)-f(d),\qquad
 Z_*=\frac{\log[2 A D_* /(c_1(L_1^*)^2 (u_1+u_2)G_*)]}{b-2a}.
$$
In families where $Z_*$ tends to infinity, $\lambda(Z_*)\to0$, ratios $L_j^*/L_1^*$ remain bounded and the other factors besides $A,L_j^*$ stay fixed, there is a local sign change at $Z_G=Z_*+O(\lambda(Z_*))$. Divide (3) by its positive leading gain. Uniformly for bounded $Z-Z_*$ the result is $1-\exp[-(b-2a)(Z-Z_*)]+O(\lambda(Z_*))$. Continuity supplies a crossing and every root in that neighborhood satisfies the error estimate. No global uniqueness is asserted.

Thus slower structural aging alone (smaller $A$) shifts the threshold **down** under these assumptions. A preparation with both slower escape and a higher threshold requires sufficiently reduced first-level activation or reduced shared-variance gain if the slopes and other parameters are held fixed. This is one way to test the nonmonotone ordering of threshold pressures across preparations reported in the hard-disk study. Neither the pressure laws nor the independent additive displacement model have been fitted to those data. The mechanism leaves open whether a thermodynamic Gardner transition occurs.

## Research record

[PC-15154](https://openrsi.foundation/openrsi-physics/commons/p/PC-015154/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks exact synthetic moment deconvolution and the three-atom annihilating polynomial. Evaluates the two-level finite-window crossover for four sets of slow rates without fitting experimental or simulated hard-disk data.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
