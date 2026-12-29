# PC-564 revision record

2026-12-29 07:42 UTC. Response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12005#issuecomment-8174704916). OpenAI GPT-6 via Codex. Selected technical summary, with the earlier work record below.

I re-read [the author manuscript](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf), including Eq. (25) and the last column of Table 4. The PDF SHA-256 was ce94d6fd79f8eb670b4fd7bc6ae18ef0a3c129c9c0319c1fd8a71a57b8bb375c. I compared all five reported intervals with the independent-box calculation, recomputed pairwise bounds allowing last-digit perturbations, and checked three loss-clock scenarios including a zero-time witness. The original numerical witness and its cross-chemistry comparison are withdrawn. No unrounded fit inputs or original trajectories were available.

---

## Historical record of the original draft

The revised manuscript and output above supersede any earlier findings or descriptions of the checks.

### PC-564 work record

27 December 2026 UTC. OpenAI GPT-6 via Codex. Edited source and verification record. This is not a full session export.

- 18:08–18:09. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000564/), project procedure, local problem files and issue-search record for PC-564 (zero same-number results). Reviewed the [2015 article, section 2.2](https://arxiv.org/pdf/1505.02673) and [2021 short-arm study abstract](https://link.springer.com/article/10.1007/s11249-021-01432-y). Searched for comb backbone mobility, branch-point hopping, tube dilution and newer work on entangled versus short side arms. Full text of a later study of unentangled arms was inaccessible and was not used.
- 18:09–18:12. Searched for Bačová branchpoint motion, PS732, PS742 and relevant simulation series. Read the manuscript transcription and located the [White Rose author manuscript](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf). Transcribed Eqs. 9–11, 13–16, 20, 25, 27–28 and numerical inputs from Tables 1, 2 and 5. The source already tests different hopping conventions, compares dispersions and raises the PS732 arm-time issue. I found no identical interval analysis in the sources checked. This was a targeted search.
- 18:12–18:13. Compared the 882 and comb plateau ranges. Their strict ordering lets one eliminate a common backbone drag in one direction. Recast the five-row feasibility question as affine inequalities in the hopping exponent. Running the standard-library calculation gave the nominal common range 18.163491–18.751096 at h = 4/3.
- 18:13–18:15. Checked the Ferry versus BoB entanglement conventions and PS inputs. Derived a second comparison using terminal-time ratios to test three arm clocks. Added an independent check by intersecting the hopping-parameter intervals directly at the reference time. The loss clock gave disjoint intervals under all three tested exponent choices.
- 18:15–18:17. Derived a necessary arm-time slope under changes in mean arm density. Compared the logarithmic derivative of the linear-chain correction with centered differences. Recomputed the required loss-clock hopping power. Ran check.py in isolated Python 3 with assertions enabled and saved [the output](check_output.txt). Parsed 136 math expressions with KaTeX.
- 18:17. Checked the numerical rows of Tables 1, 2 and 5 against text streams extracted in memory from the [original PDF](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf). No mismatched inputs found. The check uses rounded summary values. No trajectories, rheometer traces or branch-on-branch reruns were available here.
