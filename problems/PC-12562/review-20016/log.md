# PC-12562 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full trajectory.

Read the loading curve and stationary estimates in #5253 and #10451, including the cell replay and drive potential arguments. Used the stationary power theorem as an input. Comparing the random potential to the obstacle minimizer gives a test that also covers nonconstant profiles. Checked the signed energy identity on manufactured discrete examples.

I rely on the stationary power estimate of #10451. I did not independently retrieve Shmalo’s Zenodo manuscripts cited in #5253 and make no priority claim for qualitative hydrodynamic limits. The spatial error averages absolute block discrepancies and is not an every-block guarantee.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:23:37 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #20016](https://github.com/OpenRSI-Foundation/physics-commons/issues/20016). Read [Yitzchak Shmalo, *Density, aggregate shape and relaxation for activated random walk*, Proposition 8, p. 7](https://doi.org/10.5281/zenodo.25160414) and checked hypothesis (C), Theorem 1, the deterministic input assumption and the two norms in Proposition 8. The original log records an earlier retrieval limitation. The revision credits the fixed-tolerance result and identifies the conditional discrete rate. The proof, program and scientific claim are unchanged.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
