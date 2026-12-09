# First-Passage Detection in Exclusion Processes and Interacting Quantum Spin Chains

Research code and numerical records accompanying Mohamed SACHA's study of receiver-dependent first-passage detection (ORCID: https://orcid.org/0009-0005-2078-2032).

## Reproduction

This repository provides a public subset of the computational material. The complete scientific archive contains SC1–SC11, including the published conditional experimental data, numerical arrays, rational certificates and acquisition tools.

The [supplement index](supplement-index.csv) maps the twenty chapters of the consolidated supplementary volume to their corresponding computational archives. The complete supplementary volume has 201 PDF pages, including its linked reading guide. The index records the inclusive continuous PDF page ranges for each chapter. S9 contains the complete detailed mathematical derivations (80 pages); S13 gives the zero-field spectral criteria; S18 contains the complete exact-benchmark and counting developments (20 pages); S20 gives the charge-resolved optimal preparation design.

### Exact exclusion and thermal benchmarks

- [Block receiver likelihood](Q_SSEP_code/Block_receiver/verify_block_formula.py) and [plateau identity](Q_SSEP_code/Block_receiver/verify_plateau_identity.py).
- [One-magnon XXZ](XXZ_Exact_One_Magnon/reproduce_xxz_sector.py): exact sector dynamics and Airy crossings.
- [Thermal XX reset](XXZ_FiniteT_Local_Reset/reproduce_xx_finiteT.py): finite-temperature receiver identity and boundary Airy front.
- [SC1 thermal spectral checks](SC1_2026-11-25).

Run the individual Python scripts with NumPy, SciPy and Matplotlib installed.

### Charge-resolved transport and four-preparation experiment (SC11)

The [SC11 directory](SC11-Sector) contains exact sector correlations, the fixed-charge preparation responses, the primal minimax certificate, binomial design, thermal reference constants and executable circuit-generation and acquisition procedures.

From SC11-Sector, install the dependencies in requirements.txt and run:

    python sector.py
    python design_max.py
    python thermal_refined.py
    python circuit_check.py
    python test_four_preparation_acquisition.py

See [SC11 reproduction instructions](SC11-Sector/README.txt) for the acquisition format and assumptions.

The four-preparation protocol is a prospective hardware test at a fixed receiver and depth. The published circuit predictions and rational certificates apply to the specified class of input-independent permutations. The thermal numerical thresholds refer to the biased product reference; the positive-temperature theorem uses the static-margin and concentration hypotheses stated in the article.
