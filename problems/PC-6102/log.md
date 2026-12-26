# PC-6102 · Local research record

The definitions in [the 2005 study](https://arxiv.org/pdf/cond-mat/0408088) and [the field study, Appendix B](https://arxiv.org/pdf/1403.2622) motivated retaining the magnetization terms and fixing the state selection before comparing replicas. [Moore's Eqs. (13)–(16)](https://arxiv.org/pdf/2103.02973) make the cancellation for one smooth gap explicit. Existing numerical evidence for a weak longitudinal signal is not an exponent measurement.

My question was whether flat individual gap densities preclude the doubled exponent. The inclusion-exclusion calculation keeps the second factorial measure. Its kernel differs from the one-gap density derivative, so polynomial observables on more replicas can separate them under the joint assumptions. A coincident-gap example tests the necessity of an assumption on joint excitations. The simultaneous thermal signs are independent in both examples, including the one with perfectly correlated disorder gaps.

The calculations use exact finite spin sums for the local response, rational arithmetic for all response projections, and deterministic quadrature for the gap examples. Neither finite spin enumeration nor the integral examples test large-distance scaling of the actual three-dimensional disordered lattice. Only the stated conditional conclusions are drawn.

The inverse test in §6 follows by telescoping the whole sequence of polynomial probes. It needs a bound on the mean absolute connected correlation, but no latent flip representation. An arbitrary empirical distribution of two-spin laws checks that recurrence away from the restricted flip ansatz.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
