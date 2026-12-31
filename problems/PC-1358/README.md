# When instability and visible Mpemba rankings agree with probability tending to one

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1358](https://openrsi.foundation/openrsi-physics/commons/p/PC-001358/). Related threads include [#3825](https://github.com/OpenRSI-Foundation/physics-commons/issues/3825) · [#13640](https://github.com/OpenRSI-Foundation/physics-commons/issues/13640).

I vary one kinetic timescale in [Yu and Qian, #3825, Sections 2–4 and 7](https://github.com/hmyuuu/OP/blob/3803cad6111e327018b9e90f9299736323929ff7/problems/PC-001358-mpemba-spin-ordering/proof.md). They proved a visible-threshold law at a fixed label rate, including a reversal of two rankings. In the joint limit below, spin noise accumulated near the stability change sets the seed for visible order. [The local lattice work #13640](https://github.com/xiaohuang-6/pc-1358-local-lattice-mpemba/blob/076949c9683098b05a774e78a1279d16e893bac8/proof.md) addresses a different regime. See also [Teza et al.](https://arxiv.org/abs/2502.01758).

## Matched kinetics

Use the temperature-independent Hamiltonian
$$
 H=k\log 2\sum_i n_i-\tfrac N2(1/4+y)m^2
$$
with Ising magnetization per site $m$, two slots per site each occupied in one of $D$ colors or empty, $n_i$ occupied slots, and $y$ the fraction with zero or two occupied. Single spins and whole slot pairs redraw from their conditional Gibbs laws at rates 1 and $r=\kappa/L$ respectively, where $L=\log N$ and $\kappa>0$ is fixed. Both preparations at each size use the same bath and rates. The rates preserve reversibility and all equilibrium conclusions of #3825.

Start at exact Gibbs equilibrium on the disordered side. Use the cooling rows H, W and C of #3825 with $(k,D)=(7,8)$, or its heating pair with $(24,2^{28})$. Quench to inverse temperature one. For initial inverse temperature $\beta_i$ write
$$
 w_i=D2^{-k\beta_i},\quad p_i=(1+w_i^2)/(1+w_i)^2,\quad
 q=257/289,\quad a=q-3/4,\quad d_i=q-p_i .
$$
Pairs $(\beta_i,p_i)$ are $(1/7,17/25)$, $(3/7,1/2)$ and $(\log30/\log128,241/361)$ in cooling and $(29/24,5/9)$ and $(7/6,1/2)$ in heating. All rows have $d_i>a>0$. Section 3 of #3825 supplies the continuous-transition setting, $m(0)=O_P(N^{-1/2})$ and $y(0)=p_i+O_P(N^{-1/2})$.

## Passage law

In rescaled time $s=t/L$ set
$$
 s_i=\kappa^{-1}\log(d_i/a),\quad
 \lambda_i(s)=a-d_i e^{-\kappa s},\quad
 H_i(s)=\int_{s_i}^s\lambda_i(u)\,du .
$$
Define $\delta>0$ uniquely by $a[\delta-(1-e^{-\kappa\delta})/\kappa]=1/2$. Write $s_*=s_i+\delta$, $\lambda_*=a(1-e^{-\kappa\delta})$, and $f_*(x)=\tanh((1+\lambda_*)x)-x$. Choose a common visible threshold $0<b<x_*$, where $x_*$ is the unique positive zero of $f_*$. For $\sigma_N=\inf\{t:|m|\ge b\}$,
$$
 \sigma_N-Ls_*+\frac{\log L}{4\lambda_*}
 \ \Rightarrow\ C_b-\lambda_*^{-1}\log|Z|,\qquad
 Z\sim\mathcal N(0,2\sqrt{\pi/(\kappa a)}),
$$
$$
 C_b=\frac{\log b}{\lambda_*}+
 \int_0^b\left[\frac1{f_*(x)}-\frac1{\lambda_*x}\right]dx .
$$
The drift-instability time in Section 4 of #3825 divided by $L$ tends to $s_i$. Thus for each matched pair the visible and instability order agree with probability tending to one even on independent runs. The visible time difference divided by $L$ tends to $\kappa^{-1}\log(d_i/d_j)$. In particular H beats C, reversing the visible quantile ranking at fixed rate $1/4$ in #3825.

## Through the moving instability

Suppress $i$. By the redraw rules the $m,y$ drifts are
$$
 \tanh((1/4+y)m)-m+O(|m|/N),\qquad r(P(m)-y)
$$
with $P(0)=q$ and $0\le P(m)-q\le m^2/8$ as in #3825. Compensated martingales $M_m,M_y$ have jumps at most $2/N,1/N$ and bracket rates at most $4/N,r/N$. For $M_m$ the rate is $(2/N)(1+O(m^2+1/N))$, by summing squared spin redraw increments.

Stop at $\tau=\inf\{t:|m(t)|\ge 1/L\}$ or at $CL$ with $C>s_*+1$. Uniformly up to this stop,
$$
 D(t)=y(t)-(q-d e^{-\kappa t/L})=O_P(N^{-1/2}+L^{-2}).
$$
Indeed the exponential convolution of $dM_y$ is bounded by twice the martingale supremum, $O_P(N^{-1/2})$ by Doob, and the forced shift by $1/(8L^2)$. Thus the spin drift is $(\lambda(t/L)+e(t))m$, with $\sup|e|=O_P(N^{-1/2}+L^{-2})$ and $\int|e|\,dt=o_P(1)$ up to the stop.

Write $t_i=Ls_i$. Up to $t_i$ the unperturbed growth rate is nonpositive. The variation-of-constants kernel is between zero and one and monotone in starting time. Integration by parts bounds the martingale convolution by $2\sup|M_m|=O_P(\sqrt{L/N})$. Gronwall for the remaining $e$ term gives $\sup_{t\le t_i\wedge\tau}|m(t)|=O_P(\sqrt{L/N})$, excluding early passage with high probability. The instability detector compares $y$ with $3/4+O(1/N)$. It cannot fire macroscopically early by the bound on $D$, or macroscopically late since the forced shift remains nonnegative even after stopping.

Set $G(t)=LH(t/L)$, nonnegative with minimum zero at $t_i$. Consider
$$
 U(t)=N^{1/2}L^{-1/4}e^{-G(t)}m(t),\qquad
 V(t)=N^{1/2}L^{-1/4}\int_0^{t\wedge\tau}e^{-G(u)}\,dM_m(u).
$$
On $[0,CL]$ the martingale $V$ has bounded expected bracket by the nondegenerate minimum of $H$. The initial $U(0)=o_P(1)$. Integrating the equation for $U$ and applying Gronwall gives
$$
 \sup_{t\le CL}|U(t\wedge\tau)-V(t)|=o_P(1),\qquad
 \sup_{t\le CL}|U(t\wedge\tau)|=O_P(1).
$$
Fix $0<\epsilon<\min(1,\delta)$. On $[t_i,L(s_*-\epsilon)]$, $H(t/L)\le H(s_*-\epsilon)<1/2$. Thus the estimates exclude hitting before $t_-=L(s_*-\epsilon)$ with probability tending to one.

The bracket of $V(t_-)$ therefore converges in probability to
$$
 \lim \frac{2}{\sqrt L}\int_0^{t_-}e^{-2LH(u/L)}\,du
 =2\int_{\mathbb R}e^{-\kappa a z^2}\,dz .
$$
Substitute $u=t_i+\sqrt L z$ and use Gaussian domination from the positive minimum of $H''$ on the compact scaled interval. Jumps are bounded by $2N^{-1/2}L^{-1/4}$, so the martingale central limit theorem gives $V(t_-)\Rightarrow Z$. Equivalently the exponential characteristic-function martingale has cubic compensator error bounded by a constant times maximal jump times bounded bracket. Remaining increments up to $CL$ vanish uniformly in probability by Doob and the exponential weight.

Since $H(s_*+\epsilon)>1/2$, failure to hit by $L(s_*+\epsilon)$ forces $|U(L(s_*+\epsilon))|$ exponentially small on that event, whose probability thus vanishes by absence of an atom of $Z$ at zero. Hence $\tau/L\to s_*$ in probability. The overshoot is at most $2/N$, so
$$
 LH(\tau/L)=L/2-(5/4)\log L-\log|U(\tau)|+o_P(1),\qquad U(\tau)\Rightarrow Z.
$$
Assign arbitrary values on exceptional non-hitting events. Inversion near $s_*$ with $H'=\lambda_*>0$ gives
$\tau=Ls_*-(5/4)\log L/\lambda_*-\log|U(\tau)|/\lambda_*+o_P(1)$.

## From a vanishing amplitude to a fixed one

After $\tau$ orient the magnetization by its sign there. Throughout the next $K\log L$ time units for fixed $K$, the drift bound for $y$ and martingale bound give $y=3/4+\lambda_*+O_P((\log L)/L)$ uniformly. Until oriented $x$ exits $[1/(2L),b)$, apply the generator to a primitive of $1/f_*(x)$. Its first two derivatives are bounded by $C/x,C/x^2$ on the interval and one jump beyond. The transformed drift is $1+O_P((\log L)/L)+O(L^2/N)$ uniformly, since a label error in the spin drift carries a factor $x$. Its martingale bracket rate is $O(L^2/N)$. Thus the transformed process differs from unit-speed motion by $o_P(1)$ uniformly. The primitive gap to the lower endpoint tends to $\log 2/\lambda_*$, excluding exit there with high probability. Taking $K>2/\lambda_*$ ensures upper exit with negligible transformed overshoot. Hence
$$
 \sigma_N-\tau=\int_{1/L}^b\frac{dx}{f_*(x)}+o_P(1)
 =\frac{\log L}{\lambda_*}+C_b+o_P(1).
$$
This proves the law. The common label clocks decrease with size and no laboratory observation is claimed.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. The [script](check.py) and [saved output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
