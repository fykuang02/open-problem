# What can a low variational energy certify?

Let $\omega_L$ be any state at the exact total count, with mean excess per site $\epsilon_L=(\langle H\rangle-E_L(N))/V\ge0$. For any real supporting slope $\mu$ at $7/8$,
$$
 \langle J_\mu^2\rangle_{\omega_L}=O(L^{-1}+\epsilon_L),\qquad
 J_\mu=i[H-\mu\mathcal N,(B+B^\dagger)/2]. \tag{12}
$$
The bound is uniform for the grid fields in [RESPONSE](RESPONSE.md) and for the normalized arbitrary pair fields in [FULL](FULL.md). In particular a corner implies
$$
 \lambda_{\max}(\Gamma)/V,\ \max_q P_q=O(L^{-1}+\epsilon_L),\qquad
 |Q_L|=O((L^{-1}+\epsilon_L)^{3/4}).
$$
Thus at a corner, a size-independent positive pair weight requires a size-independent positive energy-density cost in the limit. No assumption on energy variance or spatial stationarity is needed.

## From a spectral cutoff to a mean energy

Put $D=H-\mu\mathcal N-\min(H-\mu\mathcal N)$ and let $J=J_\mu$. The preceding commutator estimates give $\|[D,J]\|=O(1)$ by the incidence estimate or the fixed-order row estimate. Choose a nonnegative Schwartz function $f$ of integral one with Fourier support in $[-1,1]$, for instance the normalized squared modulus of the inverse transform of a smooth nonzero bump supported in $[-1/2,1/2]$. With $b=L$ define
$$
 J_b=\int_{\mathbb R} f(t)e^{itD/b}J e^{-itD/b}\,dt .
$$
Then $\|J_b-J\|\le\|[D,J]\|\int |t|f(t)\,dt/b$. In the energy basis $J_b$ has zero entries for energy differences larger than $b$. Denote by $P_n$ the spectral projection of $D$ onto $[nb,(n+1)b)$, $n\ge0$. For a unit vector $\psi$,
$$
 \|J_b\psi\|^2\le3\sum_{n\ge0}\|J_bP_n\psi\|^2
 \le3\sum_{n\ge0} R_\mu((n+1)b)\|P_n\psi\|^2 .
$$
At any output bin at most three input bins contribute. The second inequality follows from (5) inside the integral since both rotations preserve the bins. The sum is $O((\langle D\rangle_\psi+b+1)/V)$. For the given ensemble $\langle D\rangle=d_\mu+V\epsilon_L$. Squaring the approximation error, averaging and using (2) proves (12). The corner consequences follow by taking two different slopes and applying the norm comparison in (7) and the mask bound (11).

## An explicit energy cost by Gaussian averaging

There is also a direct operator estimate. For arbitrary real $\nu$ write $D=K_\nu-\min K_\nu$, $J=J_\nu$, $C=C_\nu$, $A=D_\nu$, using the constants for the chosen field. Then
$$
 J^2 \le (2 C D+\sqrt{C A}\,I)/V. \tag{13}
$$
To see this, the rotation bound preceding (5) implies $2uJ-u^2 I\le 2 C D/V$ for every real $u$ by taking $t=|u|V/C$ and the appropriate sign, with zero immediate. For $\sigma>0$ multiply on both sides by $G_u=(2\pi\sigma^2)^{-1/4}\exp[-(J-uI)^2/(4\sigma^2)]$ and integrate in $u$. On the left the spectral theorem gives $J^2-\sigma^2I$. On the right, $\int G_u D G_u\,du$ equals the average of $e^{itJ}De^{-itJ}$ for a centered real Gaussian $t$ with variance $1/(4\sigma^2)$. In the $J$ eigenbasis both maps multiply the $(\lambda,\lambda')$ block by $\exp[-(\lambda-\lambda')^2/(8\sigma^2)]$. The linear term averages to zero. By the double-commutator bound on $J$ the average differs from $D$ in norm by at most $A/(8V\sigma^2)$. The resulting scalar remainder $\sigma^2+C A/(4V^2\sigma^2)$ gives (13) at $\sigma^2=\sqrt{CA}/(2V)$.

For two different supporting slopes $\mu_1,\mu_2$, if $\liminf_L\langle B^\dagger B\rangle\ge p>0$, then
$$
 \liminf_L\epsilon_L
 \ge \frac{p(\mu_1-\mu_2)^2}{(\sqrt{C_{\mu_1}}+\sqrt{C_{\mu_2}})^2}.
$$
Indeed in the state seminorm $\|A\|_\omega=\langle A^\dagger A\rangle_\omega^{1/2}$, apply the triangle inequality to $J_{\mu_1}-J_{\mu_2}$, bound the two terms by (13) with (2) and use the charge-sector lower bound in (7). Take a subsequence realizing the energy liminf. The estimate also holds with the full-matrix constants when $B$ is a maximizing orbital at each size.

## The single-density tangent test also holds

If $\epsilon_L\to0$ and some pair weights approach $p>0$ along a subsequence, (9) and (10) still hold with their corresponding constants. Purify mixed states with an inert auxiliary space, taking operators to act on the original space. Charge conservation, the moment argument and the filtering probability are unchanged. For $D$ as above,
$$
 \|D\psi\|^2\le\|D\|\langle D\rangle_\psi=o(V^2)
$$
since the Hamiltonian has bounded energy per site in operator norm. Thus on this fixed-count vector $(K_\nu-E_L(N)+\nu N)\psi=o(V)$ in norm for every fixed $\nu$. Commuting through the fixed smooth filter now gives the same limiting energy as in [RESPONSE](RESPONSE.md), and (12) gives the required small $J_\mu$ on the source. The rest of the proof is unchanged.

These tests do not transfer a positive order parameter from a trial state to an exact canonical ground state. In particular the reverse implication from a chain of transitions in [TOWERS](TOWERS.md) uses its exact ground-state anchor.
