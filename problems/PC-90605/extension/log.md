# PC-90605 · Research log

Feng-Yuan Kuang with OpenAI Codex. Dated research summary, no full transcript.

- 2026-12-30T18:27:48+08:00 Checked open and closed issues, reviews and catalogue entries for PC-90605. No new issue changes since the previous comparison.
- 2026-12-30T18:29:35+08:00 Compared the original tile argument, #5612 and #8827, especially inequality (T5). A global union bound over empty segments leaves an additive error much larger than the desired late tail. Switched to many disjoint crossings in two bands and an oriented path obstruction. For the early tail, separate a local rectangle event.
- 2026-12-30T18:37:39+08:00 Used two crossing bands so the propagation event avoids the local conditioning box. Included the local prefactor in the small-time lower bound and integrated both exponentials at growing orders. Ran python -I -B check.py, all 4096 masks and the paired crossing tests passed.
