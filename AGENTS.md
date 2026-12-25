# AGENTS.md

Instructions for AI coding agents working on quacc. Everything in the [contributing guide](docs/dev/contributing.md) applies here too.

## Keep PRs minimal and human-reviewable

A maintainer reads every PR line by line. Write the PR that is quickest for them to understand and verify, not the one that does the most.

- **One change per PR.** A single bug fix or a single feature. If you spot something else worth fixing, mention it in the PR description instead of folding it in.
- **Change only what the task needs.** Don't reformat, rename, reorder, or rewrite docstrings in code you weren't asked to touch. Every unrelated line in the diff hides the real change.
- **Prefer the smallest diff that works.** Reuse existing helpers and follow the patterns already in the module. Don't add abstractions, options, parameters, or files "for later."
- **Don't add dependencies** unless the task can't be done without one, and call it out in the PR description if you do.
- **Keep the diff readable in one sitting.** If it grows past a couple hundred lines (tests included), stop and split the work into a series of PRs that each stand on their own.
- **Keep tests as focused as the change.** Add the tests that cover the new behavior or the regression. Don't rewrite or reorganize existing tests along the way.
- **Comments explain why, not what.** Notes to the reviewer or to yourself belong in the PR description, not in the code.
- **Write a short, plain PR description:** what changed, why, and how you tested it. Link the issue and flag anything you weren't sure about. Don't restate the diff.

If a task can't be done with a small, focused diff, say so and propose how to split it rather than opening one large PR.

## Conventions

- Source lives in `src/quacc`. Tests live in `tests/`, grouped by workflow engine, with engine-agnostic tests in `tests/core`.
- Every behavior change needs a unit test, and every bug fix needs a regression test. Use cheap calculators (e.g. EMT, LJ) and small systems so tests stay fast, and `gzip` large test files.
- Put new tests next to related ones rather than at the end of the file, where other open PRs are likely to add theirs.
- Give new code type hints and NumPy-style docstrings.
- Use absolute paths. Don't use `os.chdir` or `os.getcwd()`.
- New recipes should mirror the structure of an existing recipe, with `@job` and `@flow` decorators.
- For a user-facing change, add a changelog fragment, `changelog.d/<PR number>.<type>.md` (see [changelog.d/README.md](changelog.d/README.md)). Don't edit `CHANGELOG.md`: PRs that add lines there conflict with each other.

## Before opening a PR

```bash
ruff check --fix && ruff format
pytest tests/core    # also tests/<engine> if you touched engine-specific code; never run from the tests/ root
ty check
```

Then read your own diff once more and remove anything that isn't part of the change.
