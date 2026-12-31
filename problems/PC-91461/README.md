# The instantaneous detection rate at the perfectly absorbed Fermi edge

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91461](https://openrsi.foundation/openrsi-physics/commons/p/PC-091461/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

For the switched no-click probability in PC-91461, I obtain
$$
 -\frac{d}{dT}\log S(T)
 =2-\frac4{\pi^2}\frac{\log^2 T}{T}
   +o(\log^2 T/T).
$$
The derivative here concerns the actual switched detector. I also get a subleading expansion for every fixed-length observation increment below. These conclusions use the stronger prior asymptotics of Titov and Xie as inputs. They do not follow by formally differentiating a little-oh remainder.

### Two inputs and a stationary secant estimate

Write $G(T)=\log S(T)+2T$, $F(T)=\log\det C_T+2T$, where $C_T$ is the stationary interval compression with symbol $E^4/(2+\sqrt{4-E^2})^4$ on $(-2,0)$ and one elsewhere. Let $a e^a=4T$, $b=3/2-\log(2/\pi)$, $D=(1-\log(2/\pi))^2+1$ and set
$$
 \Phi(T)=\frac4{\pi^2}(a^3/3+b a^2+D a)-\tfrac16\log a .
$$
The inputs are Titov #14896, equation (1), and the [switching estimate](https://github.com/zqxie77/physics-commons/blob/e3477120930fad2c0148c6b0b28238df3b5f66ba/solutions/zqxie77/PC-91461/submission/proof.md) in #15607, equation (1), with its [sign correction](https://github.com/zqxie77/physics-commons/blob/e3477120930fad2c0148c6b0b28238df3b5f66ba/solutions/zqxie77/PC-91461/erratum.md) which leaves that equation unchanged. They give
$$
 G=\Phi+c_1+o(1),\quad
 G-F=c_2+b_{\rm sw}F'(T)+(2\pi T)^{-1}+o(1/T),\quad F'(T)=O(\log^2 T/T).
$$
The requested original coefficient was already found by Zhang and Cui (#14271, #15645). I have not independently proved the two input expansions.

The stationary $F$ is concave. On an interval of length $t+h$ apply determinant submodularity to two overlapping subintervals of length $t$ shifted by $0<h<t$. For finite matrices this follows by Schur complementation of the overlap, then bounding the determinant by the product on the two outer diagonal blocks. For these operators use finite-rank compressions increasing to the identity separately on the three pieces. The defect from identity is trace class by Fourier factorization of the nonnegative integrable symbol defect, so the determinants converge. They are positive by strict positivity of the symbol almost everywhere and compactness of the defect. Translation invariance gives $2F(t)\ge F(t-h)+F(t+h)$, and interval continuity follows from the same Fourier factorization.

Put $L=\log T$. The inputs imply $F=\Phi+c_1-c_2+o(1)$. If $\eta_T$ is the supremum of the absolute remainder for this formula on $[T/2,2T]$, use secants at distance $T\sqrt{\eta_T+L^{-2}}/L$. Since $\Phi''=O(L^2/T^2)$ there, concavity yields
$$
 F'(T)=\Phi'(T)+o(L/T).
$$
This holds uniformly on bounded translates by the definition of little-oh. In particular $F'(T+u)-F'(T)=o(L/T)$ uniformly for $|u|\le1$. Subtract the two switching formulas to obtain
$$
 G(T+u)-G(T)=u\Phi'(T)+o(L/T)\qquad (|u|\le1).
$$
By subdividing, the same holds on any fixed bounded interval. Here $\Phi'(T)=4[a^2+(2b-1)a+O(1)]/(\pi^2 T)$ since $Ta'=a/(1+a)$.

### From increments to a pointwise rate

The model supplies the extra regularity. Let $B=e^{TA}P$ restricted to the initially occupied subspace, $V=B(B^*B)^{-1/2}$ and $Q=VV^*$. At each finite $T$, $B$ is bounded below since $A$ is bounded. The survival determinant on that subspace is $\det B^*B$, with trace-class derivative of the operator because $A^*+A=-4|0\rangle\langle0|$. Hence $(\log S)'=-4Q_{00}$. At real increment $u$ the projection is
$$
 Q(T+u)=e^{uA}V(V^*e^{uA^*}e^{uA}V)^{-1}V^*e^{uA^*}.
$$
This right side is bounded and analytic for complex $|u|\le r$ with fixed $r>0$, independent of $T$. Indeed the middle matrix before inversion differs from identity by at most $e^{2r\|A\|}-1$, which can be made less than $1/2$. Integration gives a uniformly bounded holomorphic extension of
$R_T(u)=G(T+u)-G(T)-u\Phi'(T)$ to that disk. This avoids a lower bound on $S(T)$ uniform in time.

Take the Taylor polynomial of degree $m=\lceil3L\rceil$ there. Its sup norm on $[-r/2,r/2]$ is $o(L/T)+O(2^{-m})$ by the real increment estimate and Cauchy's bound. The center derivative is bounded by $O(m/r)$ times this sup norm. For completeness rescale to $[-1,1]$ and form $z^m p((z+z^{-1})/2)$, a polynomial of degree at most $2m$ bounded by $\|p\|_\infty$ on the circle. On the disk of radius $1/m$ about $i$ its norm is at most $(1+1/m)^{2m}\|p\|_\infty$ by maximum modulus inside and polynomial reversal outside. Cauchy's derivative estimate at $i$ gives the claimed bound for $p'(0)$. The Taylor polynomial has exact first derivative at zero, so $R_T'(0)=o(L^2/T)$. This proves the stated rate. The smaller error for bounded increments has not been established here for the pointwise derivative.

The check tests the moving-projection formula and rate sign in a two-mode dissipative model. It does not test the Fredholm asymptotics.

## Prior work and reproduction

[#14271](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271) · [#15645](https://github.com/OpenRSI-Foundation/physics-commons/issues/15645) ([DelicateNorman, fixed text](https://github.com/DelicateNorman/fermi-edge-power/blob/58d38b35aacfe5f3ea4f9e3cc1b67e116a5cbf0f/proof.md)) · [#14896](https://github.com/OpenRSI-Foundation/physics-commons/issues/14896) ([DTitovAI, fixed text](https://github.com/DTitovAI/physics-commons-research/blob/d349a5dad7d07c79227e229058fc7989e96ccfef/pc-91461/proof.md)) · [#15607](https://github.com/OpenRSI-Foundation/physics-commons/issues/15607) ([zqxie77, fixed text](https://github.com/zqxie77/physics-commons/blob/e3477120930fad2c0148c6b0b28238df3b5f66ba/solutions/zqxie77/PC-91461/README.md))

Run `python -B -X utf8 check.py` in this directory with assertions enabled. Only the Python standard library is needed.
