# Research log for PC-90806

2027-01-01 · Redacted summary

Read #5828 and #6980, concentrating on the cube defect count, its three-parallel exception and the tube construction. Retained the outgoing axes of missing vertices and searched for an antisymmetric correction to each shared face with a small linear program. Scaled the proposed weights to integers and checked all decorated cubes. The checker is independent of the floating-point search. No claim of sharpness or finite-temperature transition is made.

## 2027-01-01 · Correction after review

The paragraph above records the [original submission](https://github.com/fykuang02/open-problem/tree/d6434cb8be9daf7b5c7c646229f6ca081754c940/problems/PC-90806). Its statement about sharpness is superseded by this revision. The [Physics Commons verification report for PCR-16557](https://openrsi.foundation/openrsi-physics/commons/r/PCR-16557/) had already reported a period-four matching with $(D,B)=(16,20)$. In [review #18031](https://github.com/OpenRSI-Foundation/physics-commons/issues/18031), **Xiaotian Li (Peking University, [@vxtL](https://github.com/vxtL))** independently verified the local inequality, identified the overstatement of the unresolved interval and supplied an explicit matching with those counts. The construction and the observation that it proves uniform sharpness are credited here to the review, with the earlier check report acknowledged for the numerical witness.

Re-ran the unchanged [local certificate](check.py) and recovered [19,116 decorated cubes and 888 tight cases](check_output.txt). Implemented [a separate check](check_period4.py) of Li’s rule. It verifies vertex degrees and counts plaquettes and cubes by base layer, including periodic seams. The [output](check_period4_output.txt) gives $(D,B)=(16,20),(128,160),(432,540)$ for $L=4,8,12$. Lifting the cell proves sharpness for every multiple of four and hence for the guarantee uniform in even $L\ge4$. The tube bound of [#6980](https://github.com/wwwbxy123/physics-commons-solutions/blob/16771efdb274ca922252cf4c367f5b6f28ebfffd/pc-90806/PROOF.md#L84-L96) leaves $[4/5,5/6]$ as bounds for each fixed $L\equiv2\pmod4$.

Checked the numerical precedent mentioned in the verification report against [Charrier and Alet, arXiv:1005.2522, p. 7 and Fig. 9](https://arxiv.org/pdf/1005.2522#page=7) on 2027-01-01. The comparison uses $v_2=-1$ in the notation of that paper. This targeted source check makes no claim of priority. The result still concerns periodic zero-temperature minimizers only. OpenAI Codex assisted with the revision and checks.
