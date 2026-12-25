# Changelog fragments

Each pull request with a user-facing change adds a file here instead of editing `CHANGELOG.md`, so that open pull requests do not conflict with each other.

Name the file `<PR number>.<type>.md`, where `<type>` is `added`, `changed`, `deprecated`, `removed`, `fixed`, or `security`. If the pull request has no number yet, use `+<short-name>.<type>.md`. The file holds the entry itself, without a leading `-`:

```text
`relax_job` no longer ignores `copy_files`.
```

## Releasing

Publish a GitHub release as usual. The `changelog` workflow then writes the fragments that are part of the release into `CHANGELOG.md`, deletes them, and pushes that commit to `main`. If the version already has a section, the new entries are added to it. Pre-releases are skipped.

### One-time setup

`main` requires status checks, so the workflow cannot push with its built-in token. It needs a repository secret named `CHANGELOG_TOKEN` holding a [fine-grained token](https://github.com/settings/personal-access-tokens/new) from a repository admin, limited to this repository, with **Contents: Read and write**. When the token expires the workflow fails; replace the secret and re-run the job.
