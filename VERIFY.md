# Checking an imported snapshot

The [source map](source-map.json) has one record per imported directory. Its `tree` field identifies the complete file tree at `source_commit` in the original repository. The `submissions` records connect the public issues to the corresponding material folders and the website listings as observed on the import date.

In a Git checkout, the following two commands compare the Git trees for PC-8211. The first uses the imported commit and the second uses the original public commit.

```sh
git rev-parse HEAD:problems/PC-8211
git -C /path/to/PC-8211 rev-parse 592a9756eb810f22fec20d9e6d2d7f8934b98fe3^{tree}
```

The two identifiers should agree at import. A later edit changes the tree identifier. Use the original import commit in place of HEAD when verifying an older state.

For a new problem, keep its proof, checks, outputs and any public research record together in a new `problems/PC-<number>/` directory. For multiple independent contributions to one problem use separate subdirectories. Link the complete folder at an immutable commit in the submission's Materials field. Point the AI trajectory field to the relevant redacted public trace. Keep the [index](INDEX.md) and [subject guide](FIELDS.md) up to date. The import map is a historical record.
