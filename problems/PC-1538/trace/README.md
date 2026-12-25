# PC-1538 · Research tool extract

[Read the key derivation calls in plain text](derivation.txt) or [open the 66 timestamped events](events.jsonl). The plain-text file displays 18 of the same events with line breaks restored. In the JSONL file each line is one object, and the event numbers below are also line numbers.

This is a selected, redacted extract of the original Codex research run on 22 December 2026 (UTC+08), prepared on 23 December. The main and parallel tool streams are interleaved by call time. Times in the file are UTC, so some entries fall on 21 December. A call can finish after a later call starts. The research log and the navigation table are retrospective. Timestamps identify the sequence of work within this run and are not evidence of priority.

| Events | Call times, UTC | What to inspect |
| --- | --- | --- |
| [1–2](events.jsonl#L1-L2) | 19:39:25–19:39:36 | Symbolic Fourier matrix, characteristic polynomials and the proposed factorization tested by expansion. |
| [3–17](events.jsonl#L3-L17) | 19:42:23–19:48:22 | Signed polynomials, the transfer argument, finite checks and the periodic-limit proof. |
| [18–34](events.jsonl#L18-L34) | 19:48:28–19:52:09 | Further transfer checks, statement, cofactors and the sharp exponent. |
| [35–50](events.jsonl#L35-L50) | 19:52:13–19:54:33 | Axial and transverse estimates, a failed check and revisions to the amplitude argument. |
| [51–62](events.jsonl#L51-L62) | 19:54:42–19:55:58 | Includes a SymPy Boolean conversion error at event 56 and the corrected identities at 60. |
| [63–66](events.jsonl#L63-L66) | 19:57:03–19:57:56 | Stress test for the asymptotic amplitude, its revision and final output. |

## How to read the evidence

* The field `input` holds tool code. The mathematics is often in the input, where a proof was drafted, written or amended. A successful file operation can return only `{}`. For instance, `store` saves a string, `load` retrieves it, and `file` and `edit` write or patch text. In several drafting calls `§` stands for a dollar sign in the Markdown written to disk.
* `returns` gives the time and output of the call. Deferred outputs are grouped with their originating call and marked `via` when collected with a wait. Failed attempts and early drafts can disagree with the final manuscript. Only the revised proof defines the submission.
* Selection focuses on this problem. The extract excludes conversations, account operations, unrelated work and much routine setup. Absolute personal paths and private identifiers have been removed or replaced. Stream names and event numbers are local aliases. Formatting and tool wrappers have been normalized. Some original outputs were already truncated. Mixed calls may be excerpted as indicated.
* For web calls the search or lookup input is retained. Third-party response text is omitted. `url_excerpts` lists selected URLs actually visible in the returned text and can be empty. Internal web handles are masked. Consult the paper citations for the sources used.
* This is a documentary extract. Helpers and dependencies outside the selected calls are omitted. Use the verification programs supplied with the manuscript for reproduction. No tool outputs have been regenerated for this record.
