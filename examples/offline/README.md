# Replay two calculations with the bundled data

From the repository root, install ChiroptMap once with `python -m pip install .`.
Both examples then run offline, read files next to the scripts and write only to
the terminal. They need no Gaussian or ORCA installation and no additional data.

```shell
python examples/offline/check_m5.py
python examples/offline/sum_m2.py
```

## M5, second singlet — is the grid fine enough?

The first script calls ChiroptMap's `compare_grids` on two consecutive pairs
of complete ORCA/TDA grids. It recomputes errors from the saved vectors at the
ORCA electric-property origin (ElOri) using the whole molecule. It compares
the finer grid of each pair with the corresponding analytic vectors and
checks the absolute change in the cancellation fraction C_R between grids.

| Grid spacing (bohr) | Electric error | Magnetic error | Absolute change in C_R | Decision |
|---|---:|---:|---:|---|
| 0.20 → 0.10 | 3.521091% | 0.00814579% | 0.000142938 | FAIL |
| 0.10 → 0.05 | 0.257315% | 0.00070618% | 0.0000136402 | PASS |
| Target | ≤ 0.5% | ≤ 0.01% | ≤ 0.001 | |

**The first FAIL is expected.** C_R already changes very little, but the
electric vector still misses its target at 0.10 bohr. Only the second pair
meets all three targets. The script exits successfully when it reproduces
both decisions. The limits apply to this example and this box. The script
does not rerun the grid integrations.

To inspect a single verdict as JSON, choose a fresh output filename and run
the following command on one line from the repository root.

```shell
chiroptmap-check-convergence --coarse examples/offline/data/m5_s2_h010.json --fine examples/offline/data/m5_s2_h005.json --origin ElOri --partition whole_molecule --electric-rtol 0.005 --magnetic-rtol 0.0001 --cancellation-atol 0.001 --result precision.json
```

The standalone command returns 0 for this pair. Using h020 and h010 instead
and a second fresh filename gives exit code 1 and a negative verdict. Inspect
the new report's `checks` to see which target failed.

## M2/R2, first singlet — which regions oppose each other?

The second script uses only the Python standard library. It sums the
seven signed regional couplings in the CSV at 0.10 bohr using the common
zero origin and equal-radius Becke weights on all nuclei. Each coupling is
the negative dot product of the global analytic electric vector and the
regional reduced magnetic vector. The two wings contribute −0.0302480920
together. The central ring with its hydrogens contributes +0.0230189759,
partly cancelling the wings. Including both cyano groups and both hydrogen
caps gives −0.0153032164 in reduced units. The script compares the unrounded
sum to the archived grid coupling with an absolute tolerance of 1e−12.
This checks additivity for one partition. The result depends on the origin
and the regional values also depend on the boundaries.

## Data source and license

Yuuya Nagata and Takashi Hirose, *Research data for ChiroptMap*, version
1.1.0, Zenodo, [doi:10.5281/zenodo.24347726](https://doi.org/10.5281/zenodo.24347726).
The data excerpts and the reference value used by the second example are
licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The Python scripts are covered by the repository's [MIT license](../../LICENSE.txt).

Paths below refer to the extracted research archive. Its `MANIFEST.csv`
lists SHA-256 checksums for the original files.

- `data/m5_s2_h020.json` comes from `fields/benchmark_tda_M5/S2/h020/result.json`.
- `data/m5_s2_h010.json` and `data/m5_s2_h005.json` come from
  `precision/M5_S2/h010/result.json` and `precision/M5_S2/h005/result.json`.
  These are comparison excerpts. We retained the original geometry, grid,
  completion checks, input and implementation hashes, analytic reference
  and ElOri values. We removed unrelated sections and replaced absolute
  paths with basenames. The added `example_source` records the original
  file's checksum, not the checksum of the excerpt.
- `data/m2_r2_s1_regions.csv` contains seven unmodified rows and the header
  from `derived/regional_coupling.csv`. The filters are `case=M2_R2`,
  `state=1`, `h=h010`, `origin=common_zero` and
  `partition=equal_becke_all_nuclei`. The reference in `sum_m2.py` is
  `analysis.origins.common_zero.partitions.equal_becke_all_nuclei.q_grid`
  in `fields/M2_R2/S1/h010/result.json`.
