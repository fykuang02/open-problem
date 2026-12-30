# Pair removal and stripes on the remaining sites

Exploratory follow-up after the two archived-start validation streams, before their joint estimators or the unmixed validation. The primary comparison uses all three Release endpoints for both streams of the archived L2 starts (test0, test1), followed by the same four-arm experiment's all-field endpoint for the unmixed starts (pure0, pure1). Use the existing 80 thinned configurations in each of 16 chains at each endpoint. Never concatenate the training repeats. These measurements share the data of the corresponding pair estimates. They add an observable, without drawing independent validation data.

Let $Z=\sum_x e^{iKx}(n_{x\uparrow}-n_{x\downarrow})/(2V)$ and $C=\sum_x e^{2iKx}n_x/V$, with $K=2\pi(7,8)/16$ and $V=256$. For a configuration of the remaining 222 particles define diagonal observables
* $1$, $|Z|^2$, $|C|^2$, $\mathrm{Re}(\bar C Z^2)$,
* $B_s=1_{\{|Z|\ge0.12\}}$ and $B_c=B_s1_{\{|C|\ge0.02\}}$,
* $B_+=B_c1_{\{\mathrm{Re}(\bar C Z^2)\ge|\mathrm{Im}(\bar C Z^2)|\}}$ and $B_-=B_c1_{\{-\mathrm{Re}(\bar C Z^2)\ge|\mathrm{Im}(\bar C Z^2)|\}}$.

The sign convention follows the electron-density phase observable in our H8 study. Both signs are shown because the present trial states differ. The thresholds are descriptive. They were chosen after seeing the unconditioned structure factors in the archived-start study.

For each observable $B$, compute its ordinary mean before removal, the uniform matrix element $J(B)=\langle D^\dagger B D\rangle$ with $D=\sum_x\Delta_x/V$, and its ratio $J(B)/J(1)$ using a delete-one-chain jackknife. For indicators the ratio is a probability on measuring the residual configuration of the normalized vector $D|\psi\rangle/\|D\psi\|$. Do not interpret this ratio as a probability of spontaneous order. In addition compute
$$
 R(B)=\frac{1}{V|\mathcal R|}\sum_{x,r\in\mathcal R}^{*}
 \langle\Delta_x^\dagger B\Delta_{x+r}\rangle,\qquad
 \mathcal R=\{r:|r|_{\rm per}^2\ge32\}.
$$
Here the star means all $V$ origins and all indicated displacements. This is a signed, raw large-distance correlation. It has no positivity guarantee. It is not Wick subtracted. The principal tests compare $R(B_s)$ and $R(B_c)$ to $R(1)$ and zero separately in Coex, Stripe and dBCS. The masks refer to the intermediate configuration. Replacing them by the mask on the sampled initial configuration would define another matrix element. Exact weights and sign conventions will be checked against direct Fock vectors before analysis. Numerical consistency checks require the unmasked means to agree with the saved full Gram estimates. Report a descriptive cutoff sensitivity to roundoff on ties.
