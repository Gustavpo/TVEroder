# Integration Finalization

Created: 2026-06-19 10:35:11 CEST

## Status

The integration branch is now `integration`. The previous
`origin/integration-analysis` branch remains on the remote temporarily.

The integration comparison work is complete. The current branch is the
authoritative integration result, and future work should proceed from this
branch without further reference to `GJO_improvements`.

## Resolved Decisions

- `integration` is the authoritative branch for the integrated codebase.
- No further changes will be imported from `GJO_improvements`.
- GJO parameter defaults are intentionally excluded.
- GJO `.gitignore` additions are intentionally excluded.
- The current `src/TVEroder.py` physics implementation is authoritative.
- `Wmax` in config means full maximum channel width.
- `poro` is the chosen config key for sediment porosity.
- `.codex/` remains local and untracked.
- Generated model artifacts remain ignored and untracked.
- `models/experiment1/inspectModel.ipynb` was removed from the tracked branch
  because it was a legacy, unaudited interactive notebook with embedded output.
  If needed, it can be recovered from Git history and migrated into a script.
- Model-local `makeMeltwater.py` scripts are acceptable for the finalized
  integration branch and are intentionally treated as model-specific entry
  points for now.
- Clearly dead legacy/commented blocks were removed from `src/TVEroder.py`
  without changing model behavior. Deeper physics/code restructuring remains
  deferred.
- `models/experiment1/config.yaml` is covered by the lightweight config
  contract test. The full `experiment1` model is still excluded from pytest
  workflow runs because it is a real model experiment.

## Remaining Finalization Work

- Re-run final validation before starting broader refactoring.

## Deferred Refactoring

The following items should be handled after the integration branch is finalized:

- Refactor duplicated meltwater generation logic into reusable APIs if it
  remains useful across models.
- Consider deeper cleanup of `src/TVEroder.py` once behavior is locked by tests.
- Add CI configuration once test commands and runtime expectations are stable.
