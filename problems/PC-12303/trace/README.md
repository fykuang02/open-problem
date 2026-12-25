# PC-12303 · Research tool extract

[Read the key derivation calls in plain text](derivation.txt) or [open the 117 timestamped events](events.jsonl). The plain-text file displays 18 of the same events with line breaks restored. In the JSONL file each line is one object, and the event numbers below are also line numbers.

This is a selected, redacted extract of the original Codex research run on 22 December 2026 (UTC+08), prepared on 23 December. The main and parallel tool streams are interleaved by call time. Times in the file are UTC, so some entries fall on 21 December. A call can finish after a later call starts. The research log and the navigation table are retrospective. Timestamps identify the sequence of work within this run and are not evidence of priority.

| Events | Call times, UTC | What to inspect |
| --- | --- | --- |
| [1–38](events.jsonl#L1-L38) | 20:52:42–20:57:59 | Fixed-order matching, current cancellations, finite diagnostics and GMT lookups. |
| [39–66](events.jsonl#L39-L66) | 20:58:01–21:03:56 | First uniform-disk argument and its revisions. These early claims were re-examined in the second work period. |
| [67–86](events.jsonl#L67-L86) | 22:32:00–22:38:57 | Return to the plane input. See events 83 and 84 for the audit and an alternative route using the real flow. |
| [87–98](events.jsonl#L87-L98) | 22:39:07–22:42:16 | Reorganization of the plane and uniform arguments after comparison with the real-coupling estimate. |
| [99–117](events.jsonl#L99-L117) | 22:43:27–22:49:14 | First plane draft, prescribed histories, derivative and interpolation checks, and edits to the plane and current arguments. The additional estimates of 23 December are in the revised proof, outside this extract. |

## How to read the evidence

* The field `input` holds tool code. The mathematics is often in the input, where a proof was drafted, written or amended. A successful file operation can return only `{}`. For instance, `store` saves a string, `load` retrieves it, and `file` and `edit` write or patch text. In several drafting calls `§` stands for a dollar sign in the Markdown written to disk.
* `returns` gives the time and output of the call. Deferred outputs are grouped with their originating call and marked `via` when collected with a wait. Failed attempts and early drafts can disagree with the final manuscript. Only the revised proof defines the submission.
* Selection focuses on this problem. The extract excludes conversations, account operations, unrelated work and much routine setup. Absolute personal paths and private identifiers have been removed or replaced. Stream names and event numbers are local aliases. Formatting and tool wrappers have been normalized. Some original outputs were already truncated. Mixed calls may be excerpted as indicated.
* For web calls the search or lookup input is retained. Third-party response text is omitted. `url_excerpts` lists selected URLs actually visible in the returned text and can be empty. Internal web handles are masked. Consult the paper citations for the sources used.
* This is a documentary extract. Helpers and dependencies outside the selected calls are omitted. Use the verification programs supplied with the manuscript for reproduction. No tool outputs have been regenerated for this record.
