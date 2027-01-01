# Research log for PC-90665

2027-01-01 · Redacted summary

Compared #5237, #5724, #5995 and #12639. Retained the spin-half trial and conditioning step of the latter. Optimizing its scalar shift alone offered little room. Instead used the trace norm of the commutator to recover a term involving the longitudinal projection. Bounded the cross products from the three lengths and the common mean, then checked the integral and all mean-length intervals with rational arithmetic.

## 2027-01-01 · Revision after review

The [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/16555#issuecomment-8262443089) pointed out that the Hilbert–Schmidt estimate gives a projection coefficient of $2/(t+3)$ once the two other colors have both been included. Repeating the interval calculation with the original length bound $0.4662$ confirmed that $0.489$ fails this test and the reviewer's suggested $0.4908$ passes. The failure is a gap in the certificate.

Recomputed the length bound at $m_0=0.4897$, which allows $\ell=0.4684$. Checked the trial energy and integral, the analytic quadratic lower bounds and the separate 5,000-bin calculation with exact rational arithmetic. Both lower-bound calculations give $e>-0.5005$ under the exclusion hypothesis. The upper-bound conclusion uses the trial and conditioning of #12639 and leaves positivity open.
