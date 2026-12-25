# Open Problem

[中文导览](README.zh-CN.md) · [Problem index](INDEX.md) · [By field](FIELDS.md) · [Release history](VERSIONS.md)

Research notes, proofs and reproducible calculations by [Feng-Yuan Kuang](https://github.com/fykuang02) and the contributors credited in the individual [Physics Commons](https://openrsi.foundation/openrsi-physics/) submissions.

This collection covers **326 problems** across ten fields, with **319 submissions** linked in the index. Entries marked “Prepared” are manuscripts awaiting submission. Results include partial progress and counterexamples. Each issue records the scope, contributors, and review discussion for that submission.

## Find a result

Search the [index](INDEX.md) for a PC number or keyword. On GitHub you can also press **t** and type a filename such as `PC-8211/README.md`.

| Field | Problems |
|---|---:|
| [Statistical physics](FIELDS.md#statistical-physics) | 90 |
| [Condensed matter](FIELDS.md#condensed-matter) | 76 |
| [Quantum physics](FIELDS.md#quantum-physics) | 64 |
| [Mathematical physics](FIELDS.md#mathematical-physics) | 40 |
| [Quantum information](FIELDS.md#quantum-information) | 36 |
| [Nonlinear dynamics](FIELDS.md#nonlinear-dynamics) | 11 |
| [Optics & photonics](FIELDS.md#optics-and-photonics) | 5 |
| [Atomic & molecular](FIELDS.md#atomic-and-molecular) | 2 |
| [Fluid dynamics](FIELDS.md#fluid-dynamics) | 1 |
| [Soft matter](FIELDS.md#soft-matter) | 1 |

## Reproduce a calculation

Open the manuscript in the relevant problem folder and use its own working directory, dependencies and run instructions. For example, the [periodic KPZ calculation](problems/PC-8211/README.md) includes a check of the short-time estimates.

```sh
cd problems/PC-8211
python -I -B -X utf8 check.py
python -I -B -X utf8 check_short_time.py
```

Compare the results with [output.txt](problems/PC-8211/output.txt) and [additional_output.txt](problems/PC-8211/additional_output.txt). The [Hubbard problem](problems/PC-4354/README.md) has four submissions with separate entry points.

## Sources and reuse

The import preserves the files of 287 public repositories, including 22 earlier release snapshots. [Source map](source-map.json) records the original commits, Git trees, and submission paths. You can [check a snapshot](VERIFY.md) against its source. The original repositories and their published links remain available.

For citations, use a fixed commit and the relevant problem directory. When discussing historical review decisions, refer to the version cited in the original issue or catalogue. Later revisions can differ from the reviewed version.

Please retain the authorship, notices, and licensing terms of the individual materials. See the source repositories and the [Physics Commons contribution terms](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md).
