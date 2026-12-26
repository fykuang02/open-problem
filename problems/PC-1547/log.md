# PC-1547 · Local research record

I compared the outer-disorder averaging prescription in [Billoire et al.](https://arxiv.org/pdf/1704.01390), [Read's high-dimensional analysis](https://arxiv.org/pdf/1407.4136) and the discussion of the conditioned replicon in the [finite-dimensional review](https://arxiv.org/pdf/2006.12930). The [structural study](https://arxiv.org/pdf/2406.13071) uses covariance of a metastate under local coupling tilts. It is important here to justify a related absolute continuity step even for a pair obtained from a rare zero-overlap sector. None of the papers was treated as establishing equality of the two sampling laws.

The surface-cost argument is shared with the independent question of the conditional link response in PC-9115. The new use here is an entropy budget for window refilling. Conditioning on every other spin would reveal the exact missing overlap, so a packed system with many unused windows is required. The resulting quantitative estimate controls a square root of a small observable. The one-shell moment test only uses the scalar prediction from independent fills. The additional test at a single bond uses changes on a full finite path and the two-replica tail law.

The verification uses a small periodic strip to enumerate all boundary words and both conditional block laws. With nonconstant disorder the entropy bound controls a sum, so the check keeps both windows even when their numerical costs differ. The sign-tilt test compares all path subset normalizers with direct spin correlation in independent finite-volume samples. No asymptotic law for a 3D or 4D phase is inferred.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
