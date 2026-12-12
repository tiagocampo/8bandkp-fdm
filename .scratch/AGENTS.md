# `.scratch/` Agent Guide

## Scope

`.scratch/` holds planning artifacts that should travel with an in-flight change:
PRDs, issue briefs, investigation notes, and workflow records. Active work lives
under `.scratch/<name>/`; completed work moves to `.scratch/archive/<name>/`.
This directory is intentionally tracked. Use `tmp/` for disposable local material.

## Archive workflow

Before archiving, inspect `git status --short -- .scratch` and identify the exact
source directory and destination. Preserve history with:

```bash
git mv '.scratch/<name>' '.scratch/archive/<name>'
```

Then check `git diff --summary`, `git status --short`, and references to the old
path. The archive step is complete only when the intended rename is visible, links
and references resolve, and no active issue/PR points at the old location.

Use these references when their trigger applies:

- issue state or artifact layout: `docs/agents/issue-tracker.md`
- triage labels: `docs/agents/triage-labels.md`
- domain context and ADR routing: `docs/agents/domain.md`

## Cleanup and recovery

Treat generated build trees and planning artifacts as separate concerns. For a
stale tracked build directory, first verify the exact path with `git ls-files`,
confirm the intended untracking with the user, and use
`git rm -r --cached <exact-directory>` so the working files remain recoverable. Remove the on-disk
directory only as a separate, explicitly approved cleanup after checking its
contents; never make recursive deletion the default recovery step.

Do not infer current file counts, archive contents, or tracking status from this
guide. Verify them with `git ls-files`, `git status`, and the directory itself.
