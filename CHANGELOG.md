# Changelog

## Unreleased (branch `dev/nitrogen-update`)
Output is identical to `v1.0-paper` for the same parameters, apart from the reaction label names (below).

### Changed
- Reaction labels are now `Product_1x`, `Product_2x`, `Product_3x` (number of reagent molecules added); the precursor columns and pair labels follow (`Suspected_precursor_Product_1x`, `Product_1x_1`). CD parameter keys (`Thiol Mass`, `DiThiol Mass`, `Custom 1`) are unchanged.
- Product, precursor and pair matching now share one mass-shift join (`mass_shift_pairs()`, `flag_reaction()`).
- `Pairs` is added with a keyed update join (row and column order preserved).
- `node.json` holds placeholders instead of machine-specific paths; use `setup_node.R` or `node.json.template`.

### Added
- Optional parameters: `Tolerance Unit` (Da/ppm), `Extra Reactions` (`Label=Mass; ...`), `Estimate False Pairs` (target-decoy estimate, `false_pair_estimate.csv`).
- Input validation with clear errors (tolerance, unit, required columns, reaction labels) and warnings (no Control files, no active reactions).
- Per-workflow output folder; `CD_NODE_OUTDIR` and `CD_NODE_DEBUG` environment variables.
- Test suite (`Rscript tests/run_tests.R`), `setup_node.R`, `docs/VALIDATION.md`, AI assistance disclosure.

### Removed
- Unused `dplyr`, `tidyr`, `stringr` dependencies; the R session image is saved only with `CD_NODE_DEBUG=1`.

## v1.0-paper
Version described in the manuscript (commit `72480c5`).
