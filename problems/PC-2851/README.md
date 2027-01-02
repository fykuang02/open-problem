# A sixth spectral moment bound and a stricter unit-lag correlation bound for focusing NLS

I use [Xiao Huang's PC-2851 contribution, #3811](https://github.com/OpenRSI-Foundation/physics-commons/issues/3811), especially the [fourth-moment calculation](https://github.com/xiaohuang-6/pc-2851-nls-correlations/blob/5e1039d1ab6ce5d6ee0dacf816f03171c257dc87/proof.md). For the same finite cloud, I bound the sixth *spatial Fourier* moment using only a one-point intensity moment and the scattering poles. Two space-weighted conservation laws are important here. In the homogeneous limit the estimate supplies the missing uniform integrability at order four from a bounded eighth field moment and a bounded seventh pole moment per length. It also strengthens the lower bound at nonzero separation.

**Conditional unit Weyl prediction.** Under the bulk assumptions specified below, in the normalization of #3811,
$$
C(1)\ge\cos(1)+10/490>0.5607,\qquad
0\le 1-r^2/2+r^4/4-C(r)\le 351\,r^6/720.
$$
The earlier three even spectral moments by themselves admit the lower value $\cos(1)$ as an infimum at unit lag. The improvement uses control of the high-frequency tail. There is no assertion that the power spectrum has been fully determined.

## Finite cloud and trace normalization

Use $i q_t+q_{xx}+2|q|^2q=0$ and a finite reflectionless cloud with distinct simple poles $i\eta_j$ on the positive imaginary axis, fixed norming moduli and independent uniform phases. Brackets below mean the phase average of the integral over the full real line. Products inside brackets are pointwise. Define
$$
\rho=|q|^2,\quad D=[\rho^4],\quad H=\frac{256}{7}\sum_j\eta_j^7,\quad
A=[|q'''|^2]=\int k^6 \mathbb E|\widehat q(k)|^2\frac{dk}{2\pi},
\qquad \widehat q(k)=\int e^{-ikx}q(x)\,dx.
$$
The finite-cloud result will take the form $cD+hH\le A\le c'D+h'H$ with explicit rational coefficients. Spatial derivatives and fluxes have rapid decay for each fixed finite cloud, uniformly in its compact phase torus. We use the even hierarchy flows of [Koch and Tataru](https://arxiv.org/pdf/2008.13352), in particular (1.6), (1.19) and the intertwining in Proposition 5.6. For these poles even flows only rotate the phases. Consequently the phase average of a time derivative under either the second or the fourth flow vanishes, also for spatially weighted integrals. No ergodicity of one time orbit is needed.

Use the recursion
$$
r_1=\bar q,\qquad r_{j+1}=\partial_x r_j+q\sum_{a=1}^{j-1}r_a r_{j-a},
\qquad h_j=q r_{j+1}.
$$
Then $[\operatorname{Re} h_6]=H$. To check the sign, the ratio $w$ of the two Jost components in the convention $w'=-\bar q+2i\lambda w-qw^2$ has coefficients $r_j(2i\lambda)^{-j}$. The first component gives $\int qw=\log T^{-1}$. For the reflectionless data the latter at $\lambda=i\kappa$ is $\sum_j\log[(\kappa-\eta_j)/(\kappa+\eta_j)]$. Matching $\kappa^{-7}$ gives the stated value. This uses the simple-pole transmission product in Koch–Tataru. For a direct remainder justification, at large $\kappa$ the equation for $w$ is an integral equation from $-\infty$ with convolution kernel $e^{-2\kappa x}1_{x\ge0}$. Its norm on bounded functions is at most $1/(2\kappa)$, giving a contraction on a ball of radius $O(\kappa^{-1})$. The order-seven truncation leaves an $O(\kappa^{-7})$ differential residual and therefore an $O(\kappa^{-8})$ uniform solution error. Integration against $q\in L^1$ preserves this order.

## Integrated identities

Set
$$
u+iv=\bar q q',\quad a+ib=\bar q q'',\quad s=|q'|^2,\qquad
X=[\rho^2 s],\quad Y=[\rho u^2],\quad G=[s^2].
$$
Further put
$$
J=[as],\qquad B=[a^2+b^2],\qquad C_0=[a^2-b^2],
$$
$$
L=-\operatorname{Re}[\bar q''' \rho q'],\qquad
M=-\operatorname{Re}[\bar q''' q^2\bar q'] .
$$
The linear relations we need are
$$
\begin{aligned}
 A&=30X+40Y-10D+5H,& J&=D/8-X,\\
 B&=4X+6Y-9D/8+3G/4+H/2,& C_0&=G+4Y,\\
 L&=B-G-J,& M&=C_0+2J.
\end{aligned}\tag{1}
$$

Here is a finite polynomial proof, with the full rational elimination in the accompanying program. Assign weight $1+j$ to the $j$th derivative of either field. Work in the real parts of the balanced monomials (equal numbers of the two fields) of weight eight, identifying conjugates. There are 16 columns. Use these zero-average rows:

1. Take the spatial derivative of every balanced weight-seven monomial and take real parts. This gives eight independent rows.
2. For $m=2,4$ define the formal derivation $\mathcal T_m$ by replacing $q$ with $\delta\int h_m/\delta\bar q$ and $\bar q$ with minus its conjugate, commuting with $\partial_x$ and using the product rule. The variational derivative is $\sum_j(-\partial_x)^j\partial h_m/\partial\bar q^{(j)}$. Up to a nonzero imaginary scalar these are the physical flows: the integrated densities are minus the usual second Hamiltonian and plus the fourth. Include the real part of $\mathcal T_2(\bar q''\bar q q^2)$. This row uses phase stationarity.
3. Find a weight-eight polynomial $F_m$ by matching coefficients in
$$
\partial_x F_m=\mathcal T_m h_{7-m},\qquad m=2,4 .
$$
The code solves these two linear systems and checks the differentiated expressions **before** averaging. Multiplying by $x$ and integrating by parts proves $[F_m]=0$ by phase stationarity of the first spatial moment of $h_{7-m}$. Include the real parts of both currents.

The resulting rank is 11. For each of (1), replace $H$ by $\operatorname{Re} h_6$ inside the integral, move all terms to one side and eliminate against these rows. Each residual is zero. The program encodes a factor by its signed weight, positive for $q$ and negative for $\bar q$. It symmetrizes the coefficients and keeps one entry per conjugate pair. This is an injective choice of coordinates on the real symmetrized polynomials. In particular the trace value is inserted only after the polynomial identities. As a check the last two relations also follow immediately by parts using $u'=s+a$ and $2\operatorname{Re}(\bar q' q'')=s'$.

## Two small Gram matrices

In the real inner product $\operatorname{Re}[\bar f g]$, take the triples $(\rho^2,s,a)$ and $(q''',-u q,-i v q)$. Their Gram matrices are
$$
P=\begin{pmatrix}
D&X&-X-4Y\\ X&G&J\\ -X-4Y&J&(B+C_0)/2
\end{pmatrix},
\quad
Q=\begin{pmatrix}
 A&(L+M)/2&(L-M)/2\\
 (L+M)/2&Y&0\\
 (L-M)/2&0&X-Y
\end{pmatrix}.
$$
The first off-diagonal entry involving $a$ uses $[\rho^2 u']=-4Y$. The second triple uses $\rho q'=(u+iv)q$. Both matrices are positive semidefinite.

For reproducibility the following small certificates avoid any reliance on a floating-point optimization. The directions were selected from near-null vectors in a numerical search, then rounded and tested exactly. Use the two rows
$$
\begin{array}{c|r|r|c}
 \sigma &p^T&q_0^T&w\\ \hline
 +1&(-3057,9467,-1018)&(-2033,9382,2800)&Y\\
 -1&(-8335,2646,-4850)&(-1285,8943,4286)&G
\end{array}
$$
In each row solve the three linear equations making the coefficients of $X,Y,G$ vanish in
$$
\sigma A-\lambda p^T Pp-\mu q_0^T Qq_0-\xi w=c_\sigma D+h_\sigma H .
$$
After substituting (1), the triples $(\lambda,\mu,\xi)$ are respectively
$$
(14379409,181061745,1239935993972)/189326288487109,
\quad
(51313610,816736040,1161327904515)/228790987895292 .
$$
The last entry of the second triple can equivalently be obtained directly from the linear system in the code. As all multipliers are positive, the exact inequalities are
$$
\begin{aligned}
A&\ge\frac{1997256374319811 D-2226909562435496 H}{757305153948436},\\
A&\le\frac{6160470089386635 D+2493659372044820 H}{457581975790584}.
\end{aligned}\tag{2}
$$
These are feasible bounds. Optimality is not claimed.

## Bulk consequence and the unit-lag certificate

Divide the cloud's full-space statistics by its assigned length $\mathcal L_N$. Suppose the positive averaged spectral measures per length converge weakly to the spectrum of the desired homogeneous state. Assume the third and lower required intensity and pole statistics used in #3811 converge, and both $D/\mathcal L_N$ and $H/\mathcal L_N$ stay bounded. By (2), the fourth moment outside $|k|\le K$ is at most $O(K^{-2})$ uniformly. Thus the fourth spectral moment passes to the limit **without** an extra spectral uniform-integrability hypothesis. The sixth moment is bounded above by the liminf of the normalized sixth moments. A lower bound at order six in (2) need not pass without additional tail control.

For the explicit example take the unit Weyl density $f(\eta)=\eta/(\pi\sqrt{1-\eta^2})$ on $(0,1)$ with convergence of the pole sums per length through order seven. Also assume the one-point prediction of [Congy and El, (12)](https://arxiv.org/pdf/2605.06306) through intensity order four for the full-space averages per length. This is a separate assumption on the ensemble. With $m_j=\int \eta^j f(\eta)d\eta$ one gets $m_7=35/256$ and $D/\mathcal L_N\to 2\sqrt\pi\,\Gamma(5)^2 m_7/\Gamma(9/2)=24$, $H/\mathcal L_N\to5$. Hence the normalized cloud sixth moments have liminf above 48.59 and limsup below 350.37. For the limiting spectrum viewed as a probability measure ($4m_1=1$), let $z=k^2$. The identities of #3811 now give
$$
\mathbb E z=1,\quad \mathbb E z^2=6,\quad \mathbb E z^3\le351,\qquad C(r)=\mathbb E\cos(r\sqrt z).
$$
The spectrum is even by phase conjugation. The global Taylor inequalities for cosine through orders four and six imply the claimed all-lag remainder.

For a stronger bound at unit lag, set $f_0(z)=\cos\sqrt z$. On $z\ge0$,
$$
f_0(z)\ge \cos1-\tfrac12\sin1\,(z-1)+\frac{2(z-1)^2}{5(z+30)}.
$$
Indeed $f_0''(z)=\tfrac14\int_0^1 t^2\operatorname{sinc}(t\sqrt z)\,dt$ with $\operatorname{sinc}(v)=\sin(v)/v$. Up to $z=9$ this decreases to $(\sin3-3\cos3)/108>2/75$, so Taylor's integral formula suffices. Above 9 set $b_0=z-1\ge8$. The excess over the tangent is at least $0.42 b_0-1.55$ by $f_0\ge-1$, which exceeds $0.4 b_0^2/(31+b_0)$ by multiplication. The elementary trigonometric comparisons follow, for example, by Taylor series through degree 16 with absolute remainder $3^{17}/17!$. By Cauchy–Schwarz
$$
\mathbb E\frac{(z-1)^2}{z+30}\ge
\frac{(\mathbb E(z-1)^2)^2}{\mathbb E[(z-1)^2(z+30)]}\ge\frac{25}{351-12+1+150}.
$$
This proves the strict improvement. Without the third moment constraint the two-atom laws on $1-5/(b-1)$ and $b>6$ with mean one have second moment six and expectation of $f_0$ tending to $\cos 1$. No realizability of these auxiliary laws as soliton gases is assumed.

The results concern spatially integrated cloud averages and conditional bulk limits. The bounds do not establish the homogeneous limit, the one-point law, or a unique all-lag spectrum from the pole density.

## Research record

[PC-2851](https://openrsi.foundation/openrsi-physics/commons/p/PC-002851/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational polynomial elimination verifies two differential currents and six integrated identities. The script also checks both positive certificates, all displayed coefficients in (2) and the final numerical lower bound.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
