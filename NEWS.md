# MAFFIN 1.0.1

## Normalization and evaluation

- MDFC bandwidth optimization now uses the same reference sample and intensity
  threshold as final normalization. A user-specified bandwidth is respected
  even when a sample group contains only one sample.
- All six normalization methods evaluate only features labeled `high` when
  quality labels are present. Features labeled `low | ...`, `low`, or with
  missing or unrecognized quality labels receive `NaN` evaluation values.
- `EvaPRMAD` and `EvaPRSD` now use the groups specified in `GroupNames`, with
  case-insensitive matching. Their `output` arguments write per-feature results
  to `PRMAD.csv` and `PRSD.csv`, respectively.
- A group containing a single sample no longer invalidates pooled variation
  calculated from other groups. When no group has replicates, pooled variation
  is undefined (`NaN`) and automatic MDFC bandwidth defaults to 0.25.

## Input handling and intensity correction

- Fixed processing of samples arranged in rows and tables containing only one
  feature or one biological sample.
- Intensity correction now recognizes serial QC samples in the first sample
  column and handles reordered sample and metadata columns correctly.
- Constant or undetected serial QC signals and insufficient calibration data
  are handled without invalid model fitting.
- Invalid normalization factors, non-finite intensities, unavailable
  high-quality features, and missing shared detections produce clear errors.

## Installation and documentation

- Added the required `preprocessCore` dependency for quantile normalization.
- Updated installation instructions, evaluation examples, and example-data
  documentation.

The corrected reference selection and quality filtering can change normalized
values and evaluation results compared with version 1.0.0. Re-run normalization
and evaluation with version 1.0.1 when comparing results across versions.
