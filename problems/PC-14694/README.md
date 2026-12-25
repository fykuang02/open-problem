# PC-14694 · A size-dependent saddle exponent and its quantum turnover

**Partial result.** In an integrable oscillator chain with a dispersively coupled dilation coordinate the early growth rate of the averaged squared commutator depends continuously on $t/n$, where $n$ is the number of oscillator pairs. The formula below holds uniformly for arbitrary $n\ge2$. It gives concentration at the equilibrium saddle for $n=o(\sqrt t)$ and at its invariant transition manifold more generally. A finite-difference formula also resolves the quantum turnover.

[The question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014694/) was already answered affirmatively in [#2855](https://github.com/OpenRSI-Foundation/physics-commons/issues/2855). Its [proof](https://github.com/bochencs/pc14694-saddle-dominated-scrambling-integrable-manybody/blob/95f5894c9daad611fcd194ad8d56275683e2cc7b/PROOF.md) uses a scattering barrier modulated by actions, physical oscillator hopping and coherent-state averaging for $n\le t^{1/4}$. We keep the dispersive architecture and change the barrier, speed distribution and probes to solve the joint time and size limit as well as the departure from classical growth. Related mechanisms are discussed by [Xu, Scaffidi and Cao](https://arxiv.org/abs/1912.11063), in the [transition-state calculation](https://arxiv.org/abs/2604.12369), in [Krylov complexity studies](https://arxiv.org/abs/2203.03534) and for [localized versus extended preparations](https://arxiv.org/abs/2303.14839).

## Family and predictions

As in Bo Chen's #2855 the normal oscillator coordinates use a sine transform. The uniform mark law used below comes from choosing the actions exponentially distributed and replacing the barrier by a stabilized dilation.

Use $n$ unit oscillator pairs with actions $J_j=(Q_j^2+P_j^2)/2$, and a canonical pair $(q,p)$ with $D=qp$. Put
$$
\omega_j=3+\cos(j\pi/(n+1)),\quad
\lambda(J)=1+\frac1n\sum_j e^{-J_j},\quad
H=20+\sum_j\omega_j J_j+\lambda(J)g(D).
$$
Take $g(u)=u$ for $u\ge-8$, and $g(u)=u+y^2 e^{-1/y}$ for $y=-8-u>0$. This smooth stabilization gives $g\ge-9$ by $e^{-1/y}\ge1-1/y$. In physical oscillator coordinates obtained by the orthogonal sine transform $\sqrt{2/(n+1)}\sin(ij\pi/(n+1))$ on both positions and momenta, the quadratic oscillator matrix is tridiagonal with diagonal 3 and adjacent entries $1/2$, by the sine addition identity. A displacement at one site drives a neighbour. The modulation is global. Each action changes the dilation rate and the oscillator frequencies $\omega_j-e^{-J_j}g(D)/n$ respond to the dilation energy. On small one-mode periodic orbits the transverse positive exponent varies with the orbit. Thus it cannot be a fixed independent hyperbolic factor near the origin.

The $J_j,D$ commute and are independent on an open dense set, and $D$ can there be replaced by $H$ after excluding zeros of $g'$ (isolated below $-8$ by analyticity). The flow is complete since actions and $D$ are constant. The origin has one hyperbolic pair with rate 2. Quantize by $\hat p=-ih\partial_x$, $\hat D=-ih(x\partial_x+1/2)$, $\hat J_j=h(N_j+1/2)$, using the self-adjoint generator of unitary dilations and oscillator number operators. Joint spectral calculus gives a lower-bounded quantum Hamiltonian and commuting integrals. Even at the quantum level changing a single number changes the nonscalar dilation operator's coefficient.

Prepare product coherent states with wavefunctions
$(\pi h)^{-1/4}\exp(-(x-q)^2/(2h)+ip(x-q)/h)$
and their oscillator equivalents. Independently choose $q,p$ uniform on $[-1,1],[-\pi,\pi]$, actions exponential of mean one and oscillator angles uniform. Use bounded Hermitian $A=f(\hat q)$, $f(x)=e^{-x^2/2}$, and $B=\sin\hat p$. Let $C_h$ be the mixture expectation of $[A(t),B]^\dagger[A(t),B]/h^2$, with evolution $e^{-it\hat H/h}$. Write $L=\log(1/h)$ and $E=\exp(t\lambda(J))$.

**Turnover formula.** Uniformly for $\sqrt L\le t\le L$ and every $n\ge2$,
$$
C_h(t)=(1+o(1))\frac{\sqrt\pi}{2h^2}
\mathbb E_J\left[\frac{1-e^{-(hE)^2/4}}{E}\right].
\tag{1}
$$
In particular for $t\le (1/2-\delta)L$ with fixed $0<\delta<1/2$,
$$
C_h(t)=(1+o(1))\frac{\sqrt\pi}{8}
e^t\left(\frac{e^{t/n}-1}{t/n}\right)^n.
\tag{2}
$$
At $t/n\to r$ the logarithm divided by $t$ tends to $1+r^{-1}\log((e^r-1)/r)$ with endpoint values $3/2$ and 2 for $r=0,\infty$. Formula (2) also gives the leading classical average. At $t=L$ the factor $(1-e^{-(hE)^2/4})$ lies between $1-e^{-1/4}$ and 1. Consequently the rate there is $1+r^{-1}\log((1-e^{-r})/r)$, with endpoints $1/2$ and 1. These are rates from the preparation time, not instantaneous derivatives.

## Derivation

In each joint number sector the effective evolution time for $g$ is $s=t\lambda(J^h)$, $J_j^h=h(m_j+1/2)$. Conditional on the coherent centers the $m_j$ are independent Poisson variables of means $J_j/h$, by expanding the eigenvector of the annihilation operator in the number basis. Squared commutators are diagonal in these sectors. First replace $g$ by the linear function, giving $A(t)=f(e^s\hat q)$ exactly by dilation.

This replacement has error smaller than any power of $h$ in the normalized expectation, uniformly also on subensembles of centers. Indeed on a coherent vector $\psi$ or either of its translates by $\pm h$ let $c$ be its position center times $p$. Then $|c|<7$ for small $h$, and $\|(\hat D-c)^m\psi\|\le C_m h^{m/2}$ by centering and rescaling to the fixed Gaussian (the operator is a sum of $\sqrt h$ and $h$ times polynomial differential operators with bounded coefficients). The same bound holds after multiplication by $f(e^s x)$, by commuting each factor through the multiplier. Each commutation costs $-ihx\partial_x$ on the multiplier and all iterates of $x\partial_x$ on it are uniformly bounded. Hence projection onto $\hat D<-8$ has norm $O_m(h^{m/2})$ on all these vectors. The evolution difference annihilates the complementary spectrum and has norm at most two. For the backward evolution following multiplication, move the forward linear dilation through $f$ and use commutation with the projection. Telescoping the two evolutions proves the assertion, taking $m$ arbitrarily large even after division by $h^2$.

Set $R=e^s$, $z=hR$. The operator $B$ is the difference of translations by $\pm h$ divided by $2i$. In the squared norm, the cross term carries $e^{2ip}$ or its conjugate and integrates to zero. Averaging the position center gives a density equal to the convolution of the uniform law on $[-1,1]$ with the Gaussian of variance $h/2$. It is $1/2+O(e^{-c_0/h})$ on $|x|\le1/2$ for some $c_0>0$. Outside this interval the squared Gaussian differences have integral $O(R^{-1}e^{-c_1 R^2})$ for small $h$, for a fixed $c_1>0$. These errors stay smaller than every power after normalization since $R\ge e^{\sqrt L}$. Now
$$
\int_\mathbb R [f(Rx)-f(R(x+h))]^2dx
=\frac{2\sqrt\pi}{R}(1-e^{-z^2/4}).
$$
Combining both shifts with weights $1/(4h^2)$ and density $1/2$ gives (1) with $E$ replaced by $R$.

To replace $R$ by $E$, the logarithmic derivative of $u^{-1}(1-e^{-h^2u^2/4})$ in $\log u$ is $-1+2v/(e^v-1)$, $v=h^2u^2/4$, of modulus at most one. Conditional on any actions, the mean relative error is thus at most $\mathbb E[\exp(t|\lambda(J^h)-\lambda(J)|)-1]$. For a Poisson variable $M$ of mean $\mu$, Chernoff's bound gives
$\Pr(|\sqrt M-\sqrt\mu|\ge x)\le2e^{-x^2}$
by optimizing the exponential moment $\exp(\mu(e^u-1))$ on each side and using $b\log(b/\mu)-b+\mu\ge(\sqrt b-\sqrt\mu)^2$ (from $y\log y-y+1\ge0$). Zero mean is direct. Since $e^{-x^2}$ is Lipschitz, each absolute mark error is at most $C\sqrt h(1+|\sqrt M-\sqrt\mu|)$. Jensen over the $n$ marks and integration of this tail give $O(t\sqrt h)=o(1)$ uniformly. The main normalized expression is bounded below by a positive constant since $1\le E\le h^{-2}$ and $1-e^{-v}\gtrsim\min(v,1)$. This proves (1), uniformly also for conditioning on any bath centers. Expansion at $hE=o(1)$ gives (2) because $e^{-J_j}$ is uniform on $[0,1]$.

Classically $D=qp$ on the support gives $g'(D)=1$, hence the bracket is $E f'(Eq)\cos p$. Squaring and integrating gives the same factor $\sqrt\pi E/8$ up to uniform relative $o(1)$ by $\int (f')^2=\sqrt\pi/2$.

## Which centers carry the growth?

Restrict now to $\sqrt L\le t\le L/5$. Under the quantum contribution measure normalized by $C_h$, asymptotically all weight comes from $|q|\le t/E$. Indeed the probability in the Poisson average of $|\log(R/E)|>1$ is smaller than every power of $h$, by the preceding exponential moment bound applied with parameter $h^{-1/4}$ and Markov's inequality. This costs at most $4/h^2$ per exceptional event. Otherwise if $|q|>t/E$, except for Gaussian tails of mass $O(e^{-c t^2/(h E^2)})$ the position and both shifts have modulus at least $t/(3E)$, using $E\le h^{-2/5}$. The mean value theorem then bounds the normalized squared difference by $C E^2 e^{-c' t^2}=o(1)$ uniformly. The classical bound is immediate as well.

The original probability of this tube is exactly
$t e^{-t}[(1-e^{-t/n})/(t/n)]^n$, exponentially small. Throughout $[3\log t,t-3\log t]$ these trajectories have $|q(u)|\le t^{-2}$ and $|p(u)|\le\pi t^{-3}$. This is residence near the invariant manifold $q=p=0$. For $n=o(\sqrt t)$ we can additionally require $\sum J_j\le n/\sqrt t$. Indeed by (2) the bath contribution is asymptotically the product tilt of $U=e^{-J}$ by $e^{rU}$ with $r=t/n$. Its expectation of $J=-\log U$ is $O(1/r)$ for $r\to\infty$, splitting at $U=1/2$ and using $-\log U\le2(1-U)$ above the split. Markov bounds the discarded fraction by $O(n/\sqrt t)=o(1)$. Thus the full Euclidean distance to the **equilibrium saddle** tends to zero on that interval, for instance for $n=\lfloor L^{1/5}\rfloor$ throughout the window. No full-equilibrium concentration is claimed for an extensive bath.

## Reproduction and scope

Run **python -I -B -X utf8 check.py** with NumPy and SciPy for [direct overlap and bath checks](output.txt). The geometric number weights used there follow by integrating the conditional Poisson mass against $e^{-J}dJ$. The model is noncompact, the state is nonstationary, and the action modulation couples globally to a one-dimensional chain. The calculation does not establish comparable behavior for a finite-range interacting spin Hamiltonian or for a microcanonical state.
