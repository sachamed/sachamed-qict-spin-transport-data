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

### Balanced receiver ensembles and first-passage inference (SC10)

The complete [SC10 directory](SC10-Receiver) contains the original twenty files from the scientific archive: exact rational encoder weights, receiver trajectories, binary outcome distributions, the figure, acquisition and statistical inference code, tests, documentation and the SHA-256 manifest. The [SC5 ideal-response design table](SC5-Identifiability/witness-design.csv) is included as an input dependency.

From SC10-Receiver, install the dependencies in requirements.txt and run:

    sha256sum -c SHA256SUMS.txt
    python test_first_passage.py
    python test_shot_bounds.py
    python test_stratified_receiver.py

For reconstruction and independent dense-circuit verification, extract SC3 from the complete scientific submission (or obtain the matching published source from [Rosenberg and Andersen, Zenodo 10957534](https://doi.org/10.5281/zenodo.10957534), CC BY 4.0). Place the original Delta=1_mu=0.0.pickle in SC3-Google/data beside the SC10 directory. Its SHA-256 must be 4deafc9b84da14287b1128e6ee5850c9110e64f22e1c1783c9be4b301b0a5fac. Use a separate working copy to regenerate files:

    python verify.py ../SC3-Google/data
    python receiver.py ../SC3-Google/data ../SC5-Identifiability
    python plot.py

See [SC10 reproduction instructions](SC10-Receiver/README.txt) for the full assumptions, frozen acquisition plan and count formats. The published conditional spin means are not shot-level measurements. SC10 reconstructs standardized mixtures of these means; the acquisition programs provide prospective finite-sample certification from all attempted shots.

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
