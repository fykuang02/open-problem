# PC-15459 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This public summary omits session details and is not a full trajectory.

Read Yu's endpoint block construction and loop encoding. Variable connector lengths interfered with exact polygon sizes. Balanced pair counts and straight lengths separately in five runs, then used opposite displacement pairs and randomization at both ends. Joined erased cycles before applying pattern smoothing. Checked discrete displacement injectivity, cyclic separation and exponent balances, without extrapolating counts.

I take the counting theorem in #14449 and the classical pattern theorem as inputs. The bounds do not identify γ, imply an amplitude, or compare opposite parities.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:13 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19789](https://github.com/OpenRSI-Foundation/physics-commons/issues/19789). I specified both slot counts after the length change and wrote the binomial ratio. Keeping the same shell fixes the total number of slots.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
