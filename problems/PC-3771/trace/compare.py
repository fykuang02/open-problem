"""Compare archived text only. Nothing from the JSONL is executed."""
from pathlib import Path
import json
p = Path(__file__).resolve().parent
rows = [json.loads(s) for s in (p / "session.jsonl").read_text("utf8").splitlines()]
assert len(rows) == 20
assert all(r["utc"] <= r["returned_utc"] for r in rows)
assert all(a["utc"] < b["utc"] for a, b in zip(rows, rows[1:]))

def raw(n):
    return rows[n - 1]["input"].split("String.raw`", 1)[1].split("`)", 1)[0].strip()

def read(name):
    return (p / name).read_text("utf8").strip()

assert raw(13) == read("../check.py")
assert read("../output.txt") in rows[12]["output"].replace("\n\n", "\n")
assert rows[19]["output"] == read("../output.txt")
draft = raw(14).replace("§", "`")
assert draft == read("first-proof.md")
_, old, new = rows[14]["input"].splitlines()
assert old.startswith("-") and new.startswith("+") and draft.count(old[1:]) == 1
assert draft.replace(old[1:], new[1:]) == read("../README.md")
print("20 events in order. Certificate code, output, original proof and heading change agree.")
