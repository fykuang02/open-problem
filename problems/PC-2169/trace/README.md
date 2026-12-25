# PC-2169 · Research tool extract

[Read the key derivation calls in plain text](derivation.txt) or [open the 147 timestamped events](events.jsonl). The plain-text file displays 23 of the same events with line breaks restored. In the JSONL file each line is one object, and the event numbers below are also line numbers.

This is a selected, redacted extract of the original Codex research run on 22 December 2026 (UTC+08), prepared on 23 December. The main and parallel tool streams are interleaved by call time. Times in the file are UTC, so some entries fall on 21 December. A call can finish after a later call starts. The research log and the navigation table are retrospective. Timestamps identify the sequence of work within this run and are not evidence of priority.

| Events | Call times, UTC | What to inspect |
| --- | --- | --- |
| [1–22](events.jsonl#L1-L22) | 23:32:38–23:36:11 | Literature search on long-range spin transport. |
| [23–40](events.jsonl#L23-L40) | 23:36:16–23:42:13 | Ordered-spin-area identity and velocity argument in the Drude drafts at 23, 30 and 31. The Yangian cutoff estimates leading to the lower bound start at 32. |
| [41–51](events.jsonl#L41-L51) | 23:42:19–23:46:23 | Three-spin argument, initial upper bound, sharp times and finite commutator test. |
| [52–73](events.jsonl#L52-L73) | 23:47:34–23:53:40 | Iterated cubic identity and power saving at 52, 54 and 55, followed by checks, an audit and revisions. |
| [74–95](events.jsonl#L74-L95) | 23:53:51–23:58:10 | Exploratory tests and the bound uniform in the interaction range. |
| [96–132](events.jsonl#L96-L132) | 23:58:18–00:06:56 | Upper- and lower-bound explorations, inverse-square endpoint and further checks. |
| [133–147](events.jsonl#L133-L147) | 00:07:15–00:30:21 | Later tests and alternative approaches, including finite consistency checks. Some exploratory proposals are superseded. |

## How to read the evidence

* The field `input` holds tool code. The mathematics is often in the input, where a proof was drafted, written or amended. A successful file operation can return only `{}`. For instance, `store` saves a string, `load` retrieves it, and `file` and `edit` write or patch text. In several drafting calls `§` stands for a dollar sign in the Markdown written to disk.
* `returns` gives the time and output of the call. Deferred outputs are grouped with their originating call and marked `via` when collected with a wait. Failed attempts and early drafts can disagree with the final manuscript. Only the revised proof defines the submission.
* Selection focuses on this problem. The extract excludes conversations, account operations, unrelated work and much routine setup. Absolute personal paths and private identifiers have been removed or replaced. Stream names and event numbers are local aliases. Formatting and tool wrappers have been normalized. Some original outputs were already truncated. Mixed calls may be excerpted as indicated.
* For web calls the search or lookup input is retained. Third-party response text is omitted. `url_excerpts` lists selected URLs actually visible in the returned text and can be empty. Internal web handles are masked. Consult the paper citations for the sources used.
* This is a documentary extract. Helpers and dependencies outside the selected calls are omitted. Use the verification programs supplied with the manuscript for reproduction. No tool outputs have been regenerated for this record.
