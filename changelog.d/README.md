# Changelog fragments

Each pull request with a user-facing change adds a file here instead of editing `CHANGELOG.md`, so that open pull requests do not conflict with each other.

Name the file `<PR number>.<type>.md`, where `<type>` is `added`, `changed`, `deprecated`, `removed`, `fixed`, or `security`. If the pull request has no number yet, use `+<short-name>.<type>.md`. The file holds the entry itself, without a leading `-`:

```text
`relax_job` no longer ignores `copy_files`.
```

## Releasing

Run `towncrier build --version <version>`, which is installed by `pip install -e .[dev]`. It writes the fragments into `CHANGELOG.md` and deletes them.

The 1.15.0 section was started by hand, and `towncrier build` refuses to add a second section for the same version. For that release only, run `towncrier build --draft --version 1.15.0`, copy the printed entries into the existing section, and delete the fragment files.
