# Research log

UTC+08, 25 December 2026. AI-assisted partial result.

- 16:59:00 — Read the site statement and Peled–Spinka, section 4 (question (66), Figure 13), and screened earlier work. Enumerated three-color instances with four vertices in the observed part and up to five other non-leaf vertices. A direct FKG strategy failed with neighborhood masks 3,5,14 already. Testing all upward-closed events by a polynomial certificate instead.
- 17:00:13 — The two-replica Bernstein sign test passed in a floating-point exploratory matrix calculation for zero, one and two distinct triple neighborhoods, including each one-site pin. Switching all certificate arithmetic to integers. The three-or-more case can be treated analytically by excluding three-color images.
- 17:01:35 — Ran python -B check.py (NumPy integer operations). All free and pinned coefficient minima nonnegative. Direct independent enumeration on seven vertices gives 10 × 10 > 2 × 46. Verified that gluing uses one-bit conditional association only in the incoming block, not inductively on the assembled graph.
