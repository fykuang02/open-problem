# PC-90909 research record

Read the official problem, its original community formulation and the two Widder preprints linked in the note. The gap for the precise weak question is the adjoint domain. A backward estimate or an arbitrary dense domain does not alone give dense range.

The key cutoff is the oscillator heat kernel. Checked its normalization by taking the ground-state limit and its commutator by integration by parts on the second kernel argument. Both formal adjoints require only one derivative of the drift. The maximal/minimal sandwich explicitly uses the order of closure and right projection in the question. The adjoint test construction works on every finite horizon.

The additional observation result uses Gaussian derivatives in the original variables. Its failure example uses independent finite blocks, so convergence in every compressed graph norm cannot repair the divergent resolved projection. The numerical script tests only algebra and normalization. The estimates at infinity are analytic. No extension to general linear projections is assumed.

A new same-problem submission appeared during this round. Checked issue 8674 and its fixed proof, then separated the common uniqueness claim from the observation domain and obstruction results.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
