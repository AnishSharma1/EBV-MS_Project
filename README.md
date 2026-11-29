# Register-Aware Computation Prioritizes EBV–Self Peptide Pairs for Experimental Testing Across HLA Class II Contexts

[![Verify Computational Package](https://github.com/AnishSharma1/EBV-MS_Project/actions/workflows/verify_package.yml/badge.svg)](https://github.com/AnishSharma1/EBV-MS_Project/actions/workflows/verify_package.yml)

Anish Sharma · Liberal Arts and Science Academy, Austin, Texas

This study screened 6,400 within-allele EBV–self peptide pairs across four HLA class II contexts. Two pairs met the strict three-output routing rule at the 20th-percentile cutoff. Neither passed that rule at the 10th percentile, and both had a family-wise maxT *p* of 1.0. Structural comparisons describe sensitivity to peptide length and template selection. The results support prioritizing candidates for experimental testing.

## Manuscript and supporting materials

| Material | Location |
| --- | --- |
| Latest manuscript and supplement tracked here | [V20 manuscript PDF](manuscript/paper_v20_main.pdf) · [V20 supplement PDF](manuscript/paper_v20_supplement.pdf) · [LaTeX sources and figure index](manuscript/README.md) |
| Evidence behind the paper | [Supporting-materials index and verification status](docs/supporting-materials.md) |
| Structural-template provenance | [6CQQ and 1BX2 input audit](docs/structural-template-audit.md) |
| Frozen input and result files | [Computational package](computational_package/) · [Revision analyses and evidence tables](output/) |
| Source and verification | [Analysis code](code/) · [Test suite](code/tests/README.md) |

## Verify the checkout

From the repository root:

```bash
python3 computational_package/scripts/verify_package.py
python3 code/tests/test_repository_integrity.py
python3 code/tests/test_peptide_coordinate_integrity.py
```

These checks cover the package checksums, manuscript snapshot integrity, and peptide coordinate consistency. The supporting-materials index records which analyses can be audited from the tracked files and which require original run records or external data. The [package scope](computational_package/docs/SCOPE_AND_LIMITS.md) describes additional replay dependencies.

## Project history

[Earlier modeling exports](outputs/), [exploratory notebooks](notebooks/), [archived scripts](archive/), and [workspace snapshots](work/) document earlier phases. [Study plans](plans/) and [audit logs](logs/) record project decisions and validation history.

## Citation and licensing

For the current study, cite Anish Sharma (2026), *Register-aware computation prioritizes EBV–self peptide pairs for experimental testing across HLA class II contexts*, and include the repository URL and the manuscript version or commit used. [CITATION.cff](CITATION.cff) describes the earlier v1.1.0 archive associated with V18.

Code is available under the [MIT License](LICENSE). Manuscript text, figures, and data tables are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
