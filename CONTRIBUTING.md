# Contributing to TaxaID

Thank you for helping improve TaxaID. This file explains how to report a
problem, how changes are proposed and reviewed, and what every change needs.

## Reporting issues

Open an issue at <https://github.com/DOI-USGS/TaxaID/issues>. Include:

- your R version and operating system (`sessionInfo()` output is ideal);
- the TaxaID package and version involved;
- the exact error message or the unexpected output;
- a minimal reproducible example, with a small input if possible.

Do not post API keys, credentials, personal information or sensitive data
(for example, precise locations of sensitive species) in an issue. If a
problem can only be shown with such material, contact the maintainer
directly (see Contact below).

## Proposing a change

1. Open an issue first for anything beyond a small fix, so the approach can
   be agreed before you write code.
2. Work on a branch (or a fork), one topic per pull request.
3. Open a pull request against `main` that says what changed, why, and how
   you tested it.

Every pull request is reviewed by the maintainer before it is merged; `main`
is protected and is not pushed to directly. Changes to `.github/workflows/`
need review from a code owner (see `.github/CODEOWNERS`).

A pull request must not add a new exported function or a new argument
without the maintainer's agreement. New arguments go at the end of a
function's formals, so existing positional calls keep working.

## Tests

Each package has a `testthat` suite in `tests/testthat/`.

- New behaviour needs a test, and a fix needs a test that fails without it.
- Run the affected package's tests (`devtools::test()`) and `R CMD check`
  (`devtools::check()`) before opening the pull request. CI runs
  `R CMD check` on every pull request.
- Tests must run offline or skip cleanly: a test that needs the network, an
  API key or a local data set must skip when it is unavailable.
- Test fixtures must be small, synthetic or public, and free of credentials
  and personal information.

## Documentation

Function documentation is written with roxygen2 comments in `R/`. After
changing them, run `devtools::document()` and commit the regenerated
`man/` files and `NAMESPACE`; do not edit those by hand.

`llm_prompts/`, `inst/TaxaID_Workflow_Template.R` and the Software Inventory
table in the root README are generated. The reviewer regenerates them as the
last commit of a pull request; contributors do not edit or regenerate them.

Behaviour changes are recorded in the package's `NEWS.md`.

## Coding conventions

- Native pipe `|>`.
- `package::function()` for calls into another package.
- Internal helpers start with `.` and are tagged `@noRd`.

## Disclaimer and licence

The `main` branch is the development line and carries the USGS provisional
software disclaimer. Approved releases carry the official USGS software
disclaimer (see `DISCLAIMER.md` in each). TaxaID is in the public domain
under CC0 1.0 (see `LICENSE.md`); by contributing, you agree that your
contribution is released under the same terms.

## Contact

Kevin D. Lafferty, U.S. Geological Survey, Western Ecological Research
Center, <klafferty@usgs.gov>. For bugs and feature requests, please use the
issue tracker above.
