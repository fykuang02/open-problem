# Differentiating the logarithmic correction to cosine diffusion

**[Updated version · 2027-01-02](review-20353/README.md)** · [Revision log](review-20353/log.md)

The earlier version follows for reference.


Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91113](https://openrsi.foundation/openrsi-physics/commons/p/PC-091113/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

Use the notation of [Yohtaro Soga §§1–8](https://github.com/gawakkyu0603-bit/physics/blob/f739e3f4089678ff7e2f2417cbe485f202ccb809/OpenRSI-Physics/physics-commons-pc91113/solution.md), [#10501](https://github.com/OpenRSI-Foundation/physics-commons/issues/10501), building on Xinglang Zhang and Zhiqing Cui [#9752](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752). Set $\ell=J_0$, $c=\alpha/\sqrt\ell$ and $b_*=\alpha^2/64$. We show
$$
 \frac{d\mathcal D_\gamma}{d\gamma}
 =\frac c{2\sqrt\gamma}+b_*\log(1/\gamma)+O(1).
$$
In particular in Soga's decomposition $\phi=f+D_{\rm odd}+P_{\rm even}$, the even energy $\|(P_{\rm even})_p\|^2$ equals $c\sqrt\gamma/4+(b_*/2)\gamma\log(1/\gamma)+O(\gamma)$, and the odd correction energy $\|(D_{\rm odd})_p\|^2$ has the complementary $3/4$ leading share and the same logarithmic term. These statements need control beyond a scalar $O(\gamma)$ remainder.

## Fixed physical energy

Put $\delta=\sqrt\gamma$, $\partial=\delta\,d/d\delta$, and $T_E=\partial_E^2+\partial_E$. Use Soga's physical primitive $H=\delta^2 X_*(\xi,E/\delta)$ and trial $K=\delta^2 U(\xi,E/\delta)$. Multiplying his forms by $\delta$ gives
$$
 Q(k,k)=\int e^E[w(T_E k)^2+\delta^{-4}w^{-1} k_\xi^2]\,d\xi\,dE,\qquad
 L(k)=-\bar k_E(0)-\bar k(0)+\int_{E>0} b T_Ek\,d\xi\,dE .
$$
Here $w,b$ are fixed functions in physical variables, and $Q$ integrates over $a+2E>0$. Use polarization and write $\|k\|_Q^2=Q(k,k)$. On the span of all solutions and trials at neighboring positive frictions, $Q(H,k)=L(k)$. For trials this is Soga (2). For a second solution at $\tilde\gamma$, test the odd equation with its odd correction. Moving $A$ (the kinetic transport here) to that correction uses $A D_{\rm odd,\tilde\gamma}=\tilde\gamma S P_{\rm even,\tilde\gamma}$. Thus the spatial cross term is $(\tilde\gamma/\gamma)\langle(P_{\rm even,\gamma})_p,(P_{\rm even,\tilde\gamma})_p\rangle$ by Soga §1, exactly as in $Q$. This integration uses the same fixed-friction weighted cutoff justifications as §1.

Subtracting equations at two nearby parameters and testing by the solution difference gives local norm continuity, since the norms are locally equivalent and only the second term varies. By symmetry the difference of $L(H)$ equals minus the form difference tested on the two solutions. Consequently
$$
 \partial L(H)=-(\partial Q)(H,H)=4\|(P_{\rm even})_p\|^2.
$$
Set $R(k)=L(k)-Q(K,k)$, $e=H-K$. Soga (15) and the square identity give $\|e\|_Q=O(\delta)$. We need the additional estimate, with $k$ held fixed,
$$
                  |(\partial R)(k)|\lesssim\delta\|k\|_Q.                 \tag{1}
$$
Indeed subtracting the derivative of $2L(K)-Q(K,K)$ from that of $L(H)$ gives $2(\partial R)(e)-(\partial Q)(e,e)=O(\delta^2)$. This only uses differentiation of the explicit trial, available in the form norm by its smooth cutoffs away from the turn and the bounds below. The identity $Q(H,\partial K)=L(\partial K)$ follows by difference quotients.

## Proof of (1)

From now on $A=W_{rr},D=W_\xi$ denote Soga's limiting fields, $r=E/\delta$. In physical variables (11) of that proof gives the constant
$$
 \int (A k_{EE}+\delta^{-2}D k_\xi)\,d\xi\,dE=-\bar k_E(0).
$$
It holds for our fixed tests by the same integrations by parts, since their turn conditions and decay bounds persist under a fixed change of scale. Subtract this constant from $Q(K,k)$ before differentiating. The coefficient differences paired against $T_Ek,\delta^{-2}k_\xi$ are
$$
 C_1=e^E w TU-A,\qquad C_2=e^E w^{-1}U_\xi-D,
$$
plus a term $A k_E$. Here $T=\partial_r^2+\delta\partial_r$. In Soga (12)'s two weighted $L^2(d\xi\,dr)$ norms,
$$
             \|C_i\|+\|(\delta\partial_\delta-r\partial_r)C_i\|
                 \lesssim\sqrt\delta .                                  \tag{2}
$$

We detail the extra derivative in (2). Write $J=r\partial_r$. The bounds (9) on $A,D$ individually hold for $JA,JD$ with changed constants. In Soga (8), $JG_u$ is bounded by a widened Gaussian. For $G_u*g(-\cdot)$ split the derivative using the variation of $g$ (rapidly decreasing bounded density plus a point mass at zero, §3). Multiplication by the coordinate absorbs the Gaussian from that mass. For $Q_u$ in §3 the symbol $-i/t$ at infinity is killed by $-\partial_t(t\,\cdot)$ and the differentiated symbol is uniformly Schwartz. The same argument covers the smooth remainder. Integrating $JD$ from the seam on the negative half-line gives the negative-side $W$ bound (10) for $JW$, since $\int_0^d F_s(r)\,ds\lesssim\sqrt d\,e^{-c' r^2/d}$. When a radial cutoff derivative multiplies $JW_r$, use $|JW_r|/\rho=|rA|/\rho\le |A|$ directly in (13).

The operator $\delta\partial_\delta-J$ holds $E$ fixed and leaves $e^E,w,\chi$ unchanged. It preserves the cutoff bounds of §5 for $\psi$ and its derivatives up to the same constants, by the chain rule on their transition regions. Thus on $d\le M\delta\rho$ all differentiated principal terms obey (13) with a wider Gaussian. The differentiated cutoff costs have the same bound there by the preceding $JW,JW_r$ estimates, using $|rA|/\rho\le|A|$. On $d>M\delta\rho$ each $A,D$ in (14) may be replaced by its $J$ derivative. The other differentiated terms in $TU-\chi A$ are $O(\delta)$ on the strip of length $O(1/\delta)$ by boundedness of $W_r,rA$ and linear growth of $W$. Outside it rapid decay suffices as in (12). This proves (2).

Since $dE=\delta\,dr$, weighted Cauchy–Schwarz gives (1) for the coefficient terms, including differentiation of the factor $\delta^{-2}$. For $JA\,k_E$, use Soga (3) on $X=k/\delta^2$ and $k_E=\delta X_r$. The spatial $L^2$ norm of $JA$ is at most logarithmically singular at zero by the Gaussian bound and rapidly decreasing at infinity. This costs $O(\delta^{3/2})\|k\|_Q$. These integrable bounds also justify the differentiations locally in $\delta$.

## Trial derivative in scaled variables

Write $G=2L_\delta(U)-B_\delta(U)$ in Soga's scaled notation. His §§6–8 give $G=c+2b_*\delta\log(1/\delta)+O(\delta)$. We claim
$$
                   \partial G=2b_*\delta\log(1/\delta)+O(\delta).
$$
Here differentiate at fixed $r$ before using the regional estimates. There is no moving-domain contribution because $U$ vanishes near the turn. On the negative side where the trial or its derivatives survive, $d\ge M\delta\rho/2$ and $w$ is bounded below. For positive $r$ the relative derivatives of either weight are bounded. On the narrow region the energy derivative therefore costs $O(\delta)$ by (13), since $\partial\psi$ obeys the same cutoff estimates. In the remaining strip the derivative of $TU$ is $O(\delta)$ plus the rapidly decaying $\partial\chi$ times $A$ on the far transition. The exponential derivative costs $O(\delta)$ by the first moment bound. The principal derivatives of $w,w^{-1}$ are $\sigma,-\sigma$ up to $O(\sigma^2)$, $\sigma=\delta r/a$. Thus (14) leaves exactly the same integral of $\sigma(A^2-D^2)$ as in §6, to $O(\delta)$.

For the linear term the mean traces differentiate at cost $O(\delta)$ by (10), since the seam cutoff at $r=0$ covers length $O(\delta^2)$. Both $b$ and $\partial b$ have zero spatial mean and satisfy $\int |\,\cdot\,|^2/w\,d\xi=O(E)$ for small $E>0$ by §2, using $|\partial w|\le 2|w-1|$ and $\partial J(E)=O(E(1+|\log E|))$ for the action. Hence for $0<r<1$ pairing either with $TU-A$ or $\partial(TU)$ costs $O(\delta)$ by (13)–(14) and Cauchy–Schwarz. For $r>1$ discard the spatial mean in the trial and use the rapid tails as in §6. The remaining integral pairs $\partial b$ with $A$. Its mean drops out. The derivative of $1/J(E)$ multiplying $w-1$ costs $O(\delta)$ after integration by the same square bound and the rapid tails. For $\partial w$ the narrow part again costs $O(\delta)$ by (13) and the square bound for small $r$, or rapid tails and spatial mass $O(\delta\rho)$ there for $r>1$. The remaining part gives the same $\sigma A/J(E)$ integral up to $O(\delta)$ by (14). These are precisely the two trace integrals evaluated in §§6–8, proving the claim.

Finally $L(H)=\mathcal D_\gamma-\mathcal D_0$ and the physical trial value is $\delta G$. Applying (1) and dividing its derivative comparison by $2\delta^2$ proves the assertion.

## Scope and verification

Uses the cell, trial, symbol and trace estimates of #10501 as inputs. The constant term of the derivative is not determined. Run `python check.py` in this directory with Python 3.10 or newer and mpmath. The finite check is separate from the proof.
