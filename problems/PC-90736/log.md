# Research record (28 December 2026, UTC)

- 15:41–15:43. Read the [problem and conventions](https://github.com/OpenRSI-Foundation/physics-commons/issues/5731) and [Bai's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6928). Compared Theorems 3 and 4 in the [fixed proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/313e974d83bc2fc8650a0c8a1e6b764fcb352fb1/pc-90736/PROOF.md), particularly the distinction between ring gaps and the open-chain cusp.
- 15:43–15:45. Checked prior charge-gap and bosonic propagation results, including [Tasaki and Watanabe](https://arxiv.org/abs/2105.10692) and [Kuwahara and Saito](https://arxiv.org/abs/2103.11592). Developed a sparse local channel inequality for both slopes and a charged local spectral test. Literature search was selective.
- 15:45–15:47. Wrote out the factorial-moment estimates, local variation, density of energy polynomials, cutoff propagation argument and Gaussian filter. First propagation estimate used number moments growing with the duration.
- 15:47–15:49. Replaced the time-dependent occupation cutoff by a uniform bound using spectral subspaces of the two neighboring sectors. This gives the square-root power in (1). Ran `python -B -I -X utf8 check.py` on the commutator, dilute-channel and factorial identities. See [output](check_output.txt). These finite tests do not establish the infinite-volume or time estimates.

This is a summary of sources and verification steps.
