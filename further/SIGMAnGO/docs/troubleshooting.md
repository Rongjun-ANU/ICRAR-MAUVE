# Recovery

- **Install or import failed.** Start a new CPython 3.13 environment.
  Verify the local archive against its trusted SHA256SUMS and reinstall
  using [installation.md](installation.md). Check the executable with
  `python -c 'import sigmango; print(sigmango.__file__)'` from outside
  the checkout. Remove PYTHONPATH overrides. If pPXF cannot import
  lsq_lin_cvxopt, check capfit 2.6.6 even if pip check passed.
- **Missing model or changed resource.** Use the ICRAR reference versions
  in pyproject.toml. Recover the authorised file from its owner, confirm
  its independent digest and rerun resources and plan. Never bypass the
  adapter hash check or replace missing lines with zeros.
- **Plan blocked.** Read issues in --json output. Keep one matching input
  per role, including compressed alternatives. Match the branch, keyword,
  fit and CONFIG. Set --resources explicitly for installed code. Use real
  paths without symlinks. Keep outputs outside protected input trees.
- **Interrupted build or existing file.** Preserve the partial directory
  and logs. Choose a fresh build ID or export path. Rebuild from the
  same verified inputs. An existing FITS alone does not establish success.
  Keep each manifest with its products. Test each module with validate.
  The experimental cache and table reader are outside this candidate.
- **Unknown schema or bad checksum.** Recover the original manifest and
  FITS as a pair. Use their matching software and recipe. Do not edit the
  header to pass validation. Preserve legacy continuum counts separately
  if they overflowed. Recount with the original fitted continuum.
- **Rollback.** Keep old environments, hashes and results until the new
  example and required comparisons pass. Reactivate the old environment
  or recreate the candidate from the frozen wheel and recorded dependencies.
  Existing science products need no in-place migration.
