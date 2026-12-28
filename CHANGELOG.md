# Changelog

## v2026.12

Same model and results as v2026.10.1: `model/` is byte-identical, and in the other `.m` files only
comments changed.

- The documentation names the base law of the model: Wu et al. (2017) in the form of Qian et al. (2023).
  Earlier versions named von Wolffersdorff (1996) (`README.md`, `CITATION.cff`, `driver_HYP_istr.m`,
  `params/`).
- The cyclic memory follows Poblete et al. (2016), Fuentes et al. (2020) and Duque et al. (2020).
- `README.md`: criterion of each count of cycles to liquefaction, why Karlsruhe fine sand has two
  parameter sets, and which tests of the database are not included.
- The DOI in `README.md` is the one that always leads to the latest release.
- `CITATION.cff`: shorter title and updated abstract.

## v2026.10.1

Same model and results as v2026.10: in `model/` only comments and the text of three messages changed.

- Comments of `model/` in English: development notes, references to internal reports and commented-out
  code removed. The code statements are those of v2026.10, whose `model/` is byte-identical to the
  calibrated core of the thesis; `docs/MD5.csv` lists the MD5 of both versions.
- `tests/test_ydelta.m`: the six requirements of the detector y_δ of the cyclic memory and a negative
  control with the previous form of the detector.
- `README.md` and `NOTICE.md`: how the form of y_δ was developed and tested.
- `docs/NOMENCLATURE.md`: line numbers of `model/` for this version.
- Verified on 2026-10-30 with MATLAB R2020a: `reproduce_thesis` 113 checks, 113 EXACT, largest difference
  0.0e+00 (9.3 min); `tests/test_ydelta` `RESULT: PASS`.

## v2026.10

First public release. Supporting code of the MSc thesis of J. Rozas P. (Universidad Católica de la
Santísima Concepción) and of a manuscript in preparation for *Computers and Geotechnics*.

- Constitutive core (`model/`), byte-identical to the calibrated core of the thesis (`docs/MD5.csv`):
  equations in the compression-negative convention, laboratory boundary in `model/espejo_estado.m`.
- Element-test workflow of the original constitutive driver of C. Tamagnini and D. Mašín:
  `driver_HYP_istr.m`, `input_data.m`, `init_state.m`, `xyplot_vmh.m`.
- Parameter sets of Karlsruhe fine sand and Bío-Bío sand, cyclic and monotonic (`params/`).
- Undrained cyclic tests cycle by cycle with the two cycle counts of the thesis (`tools/cyclic_test.m`).
- `reproduce_thesis.m`: 49 element tests and 113 reference values of the thesis run of 2026-09-23;
  verified with MATLAB R2020a on 2026-10-16 (113 EXACT, largest difference 0.0e+00, 10.1 min).
- Test data of Karlsruhe fine sand (Part I of Wichtmann & Triantafyllidis 2016); the Bío-Bío data are
  not redistributed.
