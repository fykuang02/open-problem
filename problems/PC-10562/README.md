# PC-10562 · A finite-time obstruction to persistent translation in the quartic spin field

**Partial negative result.** A fixed nonzero solid-angle momentum, energy and total spin deficit permit arbitrarily diffuse profiles. More strongly, on a polarized background a smooth solution with uniformly bounded second spatial derivative cannot carry a uniformly tight nonzero spin deficit forever in any frame of speed bounded below by a positive constant. I give a quantitative bound on the lifetime of such a packet. This includes moving breathers and profiles whose internal motion is a spin rotation. It does not treat a packet exchanging spin with a thermal background.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010562/) · [Anomalous transport in non-integrable classical field theories, Fig. 3 and Appendix E](https://arxiv.org/pdf/2601.19894). The images in that paper concern a finite thermal window and a numerical cutoff. The distinction between that setting and the continuum equation is essential here.

## 1. Testing the proposed conservation mechanism

Take the north-pole convention $z=1-m_3$, $P=\int z\phi_x\,dx$ where $\phi$ is the azimuth. A sign or constant convention can be absorbed into $P$. Intrinsically the area is defined modulo $4\pi$. Work even with a fixed real representative $P>0$. Given deficit $M>0$ and energy $E>0$, choose $k=P/M$, $L=2\pi n/k$ with integer $n$ growing. Set
$$
 z=M/L,\qquad \phi=kx+(A/2)\sin(2kx).
$$
Both transverse averages vanish by shifting through $\pi/k$. The momentum is exactly $P$, and the energy is
$$
 \frac{L}{4}z^2(2-z)^2 k^4(1+3A^2+3A^4/8).
$$
For all sufficiently large $L$ there is a unique $A>0$ giving exactly $E$. Then $A=O(L^{1/4})$. The spin deficit and energy in every fixed-length interval vanish uniformly in position, even though their integrals and the solid angle stay fixed. The maximum first derivative is $O(L^{-1/4})$ and the second derivative stays bounded. Reflection treats negative $P$. This is a kinematic failure of a concentration bound, not a trajectory connecting two prescribed profiles. In particular reversal of a packet with no momentum transferred anywhere else is excluded when the change of area is nonzero modulo $4\pi$. Redistribution among several carriers or a background is a different question.

## 2. A one-sided flux bound

On the line let $f=m-e_3$, so $z=|f|^2/2$. The actual quartic precession law gives
$$
 z_t=J_x,\qquad J=|m_x|^2(m\times m_x)_3,\qquad |J|\le |f|\,|f_x|^3.
$$
Assume a smooth solution with fixed finite $M=\int z>0$ and $\|m_{xx}\|_\infty\le K$ uniformly, $K>0$. On **any** right half-line $I$ put $M_I=\int_I z$ and $V_I=\sup_I|m_x|$. Then
$$
 V_I^5\le 768K^3 M_I,\qquad \int_I |J|\le C K V_I M_I,\qquad C=310.           \tag{1}
$$
For the first bound project $f$ on the unit tangent direction at a point of speed $v>0$. On the next $l=v/(2K)$ units its derivative is at least $v/2$. The squared integral of that scalar component (integral of its square) is at least its integrated variance, hence at least $v^2 l^3/48$ by the pairwise-difference identity. Divide by two and take the supremum.

For the second bound translate the endpoint to zero and extend $f$ to $x<0$ by $3f(-x)-2f(-2x)$. This matches value and derivative. The extension $F$ has $\|F''\|_\infty\le11K$ and $\|F\|_2\le\sqrt{21}\|f\|_{L^2(I)}$. Integration by parts gives
$$
 \int |F'|^4\le 3\|F''\|_\infty\|F\|_2\left(\int|F'|^4\right)^{1/2}.
$$
One may first integrate over bounded intervals with endpoints tending to infinity where $F$ tends to zero, since the first derivative is bounded by the first estimate. This first bounds the finite integrals and then justifies the infinite identity. Cauchy–Schwarz applied to $|f||f'|^2 V_I$ gives (1), since $66\sqrt{21}<310$.

## 3. A propagation test over a finite window

Take coordinates $y=x-X(t)$ with $\dot X\ge c>0$ on $[0,T]$ (reflect space if needed). Write
$$
 A(a,t)=\int_{y>a} z\,dy,\qquad B(a,t)=\int_{y>a}(y-a)z\,dy,\qquad
 U(a)=\int_0^T A(a,t)\,dt.
$$
Suppose initially the positive first moment in this frame is finite. Then
$$
 B(a,T)-B(a,0)=-\int_0^T\!\left[\dot X A(a,t)+\int_{y>a}J\,dy\right]dt .
$$
This follows by truncating the ramp at a constant height, using (1) and then monotone convergence. Finite $M$ and bounded speed of the chosen frame on the finite window suffice for the limit.

Define
$$
 v=\frac{c}{4CK},\qquad \delta=\frac{v^5}{768K^3},\qquad h=v/K,\qquad
 V_*=(768K^3M)^{1/5}.
$$
If $A(a+h,t)\le\delta$, then $V_{(a,\infty)}\le2v$ by (1) and Lipschitz continuity of $m_x$. At all other times use $V_*$ and bound the duration by $U(a+h)/\delta$. Nonnegativity of the terminal moment gives
$$
 U(a)\le\frac{2 B(a,0)}{c}+\frac{2CKV_* M}{c\delta}U(a+h).                  \tag{2}
$$
Now suppose a fraction $\rho>0$ of the deficit is always to the right of $a_-$ and at most $\delta$ lies to the right of $a_+\ge a_-$ throughout the window. With $m_*=\lceil(a_+-a_-)/h\rceil$ and $Q=2CKV_* M/(c\delta)$, the test is
$$
 \boxed{\displaystyle
 T\le\frac{2B(a_-,0)}{c\rho M}\sum_{j=0}^{m_*} Q^j.}                       \tag{3}
$$
Indeed at the last cut $a_-+m_*h$ apply the small-tail estimate directly throughout the window, then iterate (2) back to the first cut where $U(a_-)\ge \rho M T$. This permits time-dependent packet shapes. Uniform tightness on the line supplies fixed cuts, so indefinite persistence is impossible. The same proof applies to a smooth periodic packet separated from its periodic copies by an open polarized region throughout the window, if one can lift just that copy to the line with a smooth polarized extension. A generic periodic thermal state has no such extension.

One can drop the initial first moment from the **infinite-duration** obstruction. Use the ramp truncated at height $R$ and write $U_c(a)=\int_0^T\dot X A(a,t)\,dt$. Then the transport term is $U_c(a)-U_c(a+R)$. The absolute flux integral over the strip is at most the corresponding bound over the entire half-line. The same split of times yields
$$
 U_c(a)\le 2RM+Q U_c(a+h)+2U_c(a+R).
$$
At the final cut omit the middle term. Iterate this finite number of times and divide by $X(T)-X(0)$. First send $T$ to infinity, which eliminates the initial cost. Then send $R$ to infinity. Uniform tightness eliminates every remaining far-tail term, contradicting the lower bound $\rho M$.

The bound is conservative. A vanishing speed, an increasing curvature scale, a radiating tail or an extensive background can all invalidate its uniform use. In particular it does not bound the observed thermal lifetimes numerically. The conserved area alone supplies no positive lower bound on concentration, and the dynamics actually forbids permanent smooth ballistic localization under the stated assumptions. The scattering rate and any finite-temperature approximate selection rule remain undetermined.

Run `python -B -I -X utf8 check.py`. [Checks](check.py) preserve the prescribed invariants while spreading a profile, and test the continuity-law sign and one-sided constants on a smooth twisted packet. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
