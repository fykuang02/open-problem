# PC-1380 research log

2026-12-28 UTC. Selected technical record.

- 13:34–13:35. Read the problem card, prior issue search, accepted assessment, [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/71ed431f9289aa9fccfabb4d5e284d0868776667/problems/PC-001380-result/proof.md) and the local PC-3632 calculation.
- 13:35–13:38. Constructed sparse displacement equations on the allowed-word basis. A first four-anchor implementation was interrupted because of expensive substitutions. The revised integer elimination caches reduced pivot rows. Initial width-seven trials exposed a surviving distance-two number pair in the two-component case. Tested the alternating recurrence and extended the calculation to width eight.
- 13:38–13:39. Searched for deformed PXP local conserved charges, staggered charges and period-four integrability. Checked [Park and Lee](https://arxiv.org/abs/2403.02335), [Corcoran et al.](https://arxiv.org/pdf/2405.15848) and the [Floquet-PXP paper](https://arxiv.org/pdf/2312.16288). No exhaustive priority claim.
- 13:39:36. Completed the standard-library run of `python -B -I -X utf8 check.py` and saved its output. The 322 configuration tests and all four coefficient eliminations passed. Through 13:41, documented the local-to-ring argument, exceptional case and limits of the Hamiltonian class.
- 13:53:47. Replayed the isolated Python check and compared normalized stdout byte for byte with the saved file. It matched.
