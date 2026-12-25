# PC-14085 · Research tool extract

[Read the key derivation calls in plain text](derivation.txt) or [open the 39 timestamped events](events.jsonl). The plain-text file displays 9 of the same events with line breaks restored. In the JSONL file each line is one object, and the event numbers below are also line numbers.

This is a selected, redacted extract of the original Codex research run on 22 December 2026 (UTC+08), prepared on 23 December. The main and parallel tool streams are interleaved by call time. Times in the file are UTC, so some entries fall on 21 December. A call can finish after a later call starts. The research log and the navigation table are retrospective. Timestamps identify the sequence of work within this run and are not evidence of priority.

| Events | Call times, UTC | What to inspect |
| --- | --- | --- |
| [1–23](events.jsonl#L1-L23) | 18:43:49–18:48:48 | Searches on the domain-wall echo and the finite determinant. |
| [24–26](events.jsonl#L24-L26) | 18:52:04–18:52:13 | Construction and execution of a finite gate-enumeration test against the moment determinant. |
| [27–30](events.jsonl#L27-L30) | 18:52:25–18:54:13 | Real-time determinant reduction, discrete measure and rational lattice draft. Inspect the input to event 27. |
| [31–37](events.jsonl#L31-L37) | 18:54:50–18:55:59 | Irrational-angle argument, resonant singular values and the criterion. The proof drafts are in the inputs to events 31 and 35. |
| [38–39](events.jsonl#L38-L39) | 18:56:28–18:57:59 | Corrections to the arguments and the independent projection test, with its numerical output. |

## How to read the evidence

* The field `input` holds tool code. The mathematics is often in the input, where a proof was drafted, written or amended. A successful file operation can return only `{}`. For instance, `store` saves a string, `load` retrieves it, and `file` and `edit` write or patch text. In several drafting calls `§` stands for a dollar sign in the Markdown written to disk.
* `returns` gives the time and output of the call. Deferred outputs are grouped with their originating call and marked `via` when collected with a wait. Failed attempts and early drafts can disagree with the final manuscript. Only the revised proof defines the submission.
* Selection focuses on this problem. The extract excludes conversations, account operations, unrelated work and much routine setup. Absolute personal paths and private identifiers have been removed or replaced. Stream names and event numbers are local aliases. Formatting and tool wrappers have been normalized. Some original outputs were already truncated. Mixed calls may be excerpted as indicated.
* For web calls the search or lookup input is retained. Third-party response text is omitted. `url_excerpts` lists selected URLs actually visible in the returned text and can be empty. Internal web handles are masked. Consult the paper citations for the sources used.
* This is a documentary extract. Helpers and dependencies outside the selected calls are omitted. Use the verification programs supplied with the manuscript for reproduction. No tool outputs have been regenerated for this record.
