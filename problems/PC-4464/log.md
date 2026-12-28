# Work log for PC-4464

2026-12-28, UTC. This is a work record, not a session transcript.

- 11:13–11:15. Read PC-4464, the accepted-thread list and the issue search. Issue 10597 is a proposal on free sticky clusters. Opened [Charbonneau et al.](https://arxiv.org/pdf/2011.10899) and the CALiPPSO and Lorentz gas abstracts. Downloaded the common v3 source PDF by curl and inspected Figs. 1–2 using `pdftoppm -png -f 7 -l 8 -r 118` and pypdf.
- 11:18. Checked the UC marker radii, OC panel translation and tick calibrations in objects 335 and 347. Used Python to rescale coordinates. At 0.1 and 16384 the UC/OC ratios were about 0.58 and 2.82. Some OC vertices were widely spaced, so replaced interpolation for the principal test by monotonicity brackets.
- 11:19. Verified [Appendix D](https://arxiv.org/pdf/2203.05654) and [the Lorentz gas comparison](https://arxiv.org/html/2410.05784v2). Derived the count-invariant product. Swept coordinate errors up to 0.05 dex. At 0.03 dex the lower bound already fell below one. Retained the nominal, 0.01 and 0.02 cases and calculated separate within-protocol linear fit errors.
- 11:20. Ran `python -B -I -X utf8 check.py` both with the source PDF path and offline. The product lower endpoints were 1.45291, 1.36075 and 1.13260. These are figure checks only. The finite set of independent packings prevents treating these as statistical bounds.
