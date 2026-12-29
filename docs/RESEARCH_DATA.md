# Research data and manuscript reproduction

Yuuya Nagata and Takashi Hirose. *ChiroptMap: Mapping and testing cancellation in molecular transition moments*.

| Record | DOI | Use |
| --- | --- | --- |
| Software v0.3.2 | [10.5281/zenodo.25743976](https://doi.org/10.5281/zenodo.25743976) | Install the package and run the [offline examples](../examples/offline/README.md) |
| Research data v1.1.0 | [10.5281/zenodo.24347726](https://doi.org/10.5281/zenodo.24347726) | Original input files, complete results, resource measurements and frozen production code |
| Software v0.3.1 | [10.5281/zenodo.24241780](https://doi.org/10.5281/zenodo.24241780) | Previous documentation and citation release |
| Software v0.3.0 | [10.5281/zenodo.23644576](https://doi.org/10.5281/zenodo.23644576) | Direct route for the live M1 resource measurement |
| Software v0.2.0 | [10.5281/zenodo.22168280](https://doi.org/10.5281/zenodo.22168280) | Core used in the original direct-map benchmark |

The M1 measurement used the
[`v0.3.0` tag](https://github.com/yuuyanagata/ChiroptMap/tree/v0.3.0),
commit `cd8e6eb016cf2d2a8fd1bb959b5d5b7f1487df2d`. The dataset records
the exact revisions for both routes in `resource_benchmark/SOFTWARE_PROVENANCE.json`.
Use the frozen implementation for each historical calculation. To check
existing results, compare a pair produced with the same implementation.
Do not combine a newly generated grid with one from a different code revision.

## Archive and integrity

The published `ChiroptMap_research_data_v1.1.0_merged.zip` contains 998 files
and is 1,990,129,692 bytes. Its SHA-256 is

```text
68c06fc9c4cd758adf19b5fb02bf9df5eb261d41ac7dc972323eae8acee11df3
```

`MANIFEST.csv` records the path, size and SHA-256 of all 997 payload files.
The data are licensed under CC BY 4.0 and the accompanying code retains
its MIT license. `DATA_DICTIONARY.txt` documents the units and directories.
The archive includes the following material.

- live M1 process-group memory and disk measurements for both routes
  and the separate M1–M5 file inventory under `resource_benchmark/`
- 27 additional quantum-calculation records, including ten exact-C2 scan
  points, four CAM controls, four Gaussian full-response endpoints, four
  unconstrained excited-state candidates, two ground-state geometries and
  three M3-M5 TDA benchmarks
- four fixed-core composition/geometry controls in `fixed_core/`
- 22 production field conditions in `fields/` and two additional M5/S2
  precision conditions in `precision/M5_S2/`
- eight separate S1 reference fields, sixteen post-processing controls, and
  the five-molecule Gaussian/ORCA implementation benchmark
- unrounded tables in `derived/`, atom-region definitions in `definitions/`,
  and numerical implementations in `code/`

Quantum records and field conditions have different counts. Separable
one-dimensional quadrature diagnostics are not additional full-grid fields.
Regenerable visualization and intermediate orbital cubes are not duplicated.
Gaussian, ORCA and their licensed utilities are not distributed.

## Reproduction

For a quick check of the full saved results, install ChiroptMap and run
the following from the extracted dataset root. Use a new output path.

```bash
chiroptmap-check-convergence --coarse precision/M5_S2/h010/result.json --fine precision/M5_S2/h005/result.json --origin ElOri --partition whole_molecule --electric-rtol 0.005 --magnetic-rtol 0.0001 --cancellation-atol 0.001 --result precision.json
```

For the matching failed check, use `fields/benchmark_tda_M5/S2/h020/result.json`
as the coarse input and `precision/M5_S2/h010/result.json` as the fine input.
Use a different result filename. Check the newly written verdict and the
individual tests. The first pair above returns 0. The coarser pair returns 1.

To validate the availability of archived inputs, run the first command below.
The second command starts a computationally expensive full-grid calculation
with the frozen code. Run it only if you intend to regenerate the field.

```bash
python code/recompute.py fields/M1_R1/S2/h010/parameters.json --output NEW_DIRECTORY --validate-only
python code/recompute.py fields/M1_R1/S2/h010/parameters.json --output NEW_DIRECTORY
```

The output directory must not exist. `--maps` requests scalar map exports.
Matplotlib is required only for plotting. Full-grid runs may require
substantial computing resources. Parameter paths are relative to the dataset
root; preserve atom ordering, coordinate frames and the associated origins.

## Precision and interpretation

For the eight fixed-core responses at 0.1-bohr spacing, the maximum electric
and magnetic relative vector errors against same-origin all-space integrals
are 0.002285% and 0.041385%, respectively. Halving the spacing changes C_R by
at most 0.00034617. These are quadrature checks with shared electronic inputs.

For M5/S2, the selected complete 0.05-bohr grid at ElOri gives electric and
magnetic relative vector errors of 0.257315% and 0.00070618%, and C_R is
0.8841588934. Its difference from the 0.1-bohr C_R is 0.0000136402. These
satisfy the explicit 0.5%, 0.01% and 0.001 targets. The approximately 14%
electric-vector error belongs to the coarse 0.2-bohr grid and must not be
assigned to C_R or to the selected fine-grid result.

M3/S2 has an unresolved near-zero signed coupling on its single 0.2-bohr
grid: its ElOri grid and analytic couplings have opposite signs. A completed
field calculation or a large cancellation fraction alone does not prove a
converged residual sign. Native C1 state labels are not exact C2 irreducible
representations. Neither these field results nor electronic optimization
convergence establishes a frequency-certified minimum, an emitting-state
population or optical brightness.
