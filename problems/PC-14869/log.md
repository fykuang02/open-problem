# PC-14869 research log

* 2026-12-23 10:08–10:10 UTC · Read catalogue and screened the submission search. No prior solution under this identifier appeared in the search. The research concerns a disordered one-dimensional system.
* 2026-12-23 10:18:29 UTC · Read Drogin on the rank-one fluctuation method and Peled et al. on deformed block Gaussian bounds. A rank-one perturbation of a triangular interblock generally leaves its support. Use radial changes instead and condition on an arbitrary irregular component. Cost of fluctuation is W cubed per block. Target fixed-energy Poisson approximation with unknown finite-size intensity.
* 2026-12-23 10:23:52 UTC · Completed finite-N intensity Poisson comparison at subcritical width under explicit residual and Gaussian assumptions. Kept pointwise identification of the expected density and the critical regime open.
* 2026-12-23 10:31:17 UTC · Additional target after checking fixed-energy density literature. Show unconditional unit intensity for some deterministic centers within W to the power minus one eighth of each prescribed bulk energy. Use a smoothed self-consistency estimate averaged over sites and transfer by continuity.
* 2026-12-23 10:35:35 UTC · Added deterministic nearby centers via an averaged Schur equation and the density bound. 
* 2026-12-23 10:35:35 UTC · Repeated the calculation successfully. The trace/events.jsonl file records selected commands and source-heading checks at UTC return times. It overlaps the separate tool chronology.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014869/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:42+08:00 to 2026-12-23T18:48:43+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
