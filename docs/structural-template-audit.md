# Structural-template input audit

## 6CQQ reference and preparation

[RCSB PDB 6CQQ](https://www.rcsb.org/structure/6CQQ) is the 2.80 Å X-ray structure of F24 TCR bound to HLA-DR15 and the 13-residue HIV-1 p24 peptide RQ13. The study used 6CQQ as the sensitivity template for its HLA-DRB1*15:01 pMHC comparison. The deposit contains two copies of the complex.

| Component | Deposited chains | Prepared chain | Observed residues | Source ATOM records |
| --- | --- | --- | ---: | ---: |
| HLA-DR alpha | A, F | M from A | 178 | 1,464 |
| HLA-DR beta | B, G | N from B | 188 | 1,545 |
| RQ13 peptide | C, H | P from C | 13 | 113 |
| F24 TCR alpha and beta | D/E, I/J | Excluded | | |

The RQ13 sequence in chains C and H matched the repository's 6CQQ template record. The checked-in preparation routine was tested on a fresh [RCSB legacy PDB download](https://files.rcsb.org/download/6CQQ.pdb). Chains M, N, and P preserved the atom coordinates and observed residue order of A, B, and C with sequential renumbering. The modeled inputs thus represent the first pMHC copy with the TCR and second copy excluded, as specified in the [V20 supplement](../manuscript/paper_v20_supplement.pdf).

| File checked locally on 2026-11-29 | SHA-256 |
| --- | --- |
| Fresh legacy PDB download | `fe723c9f4f060f99eb639397c2a8d133e7a44f960a4d4bb148594a45a40ca297` |
| pMHC-only file reconstructed for this audit | `7955a5552cc11d0eec519de0c9874dfa15ae00ae4f7ea8f950906f842eb82ccb` |

These hashes describe the audit files. The historical prepared input and template manifest are required to establish byte-for-byte identity with the original run. The public checkout also lacks the original scored calibration and stress-test ensembles, so the reported 120- and 1,200-model results remain manuscript-reported.

## 1BX2 peptide length

[RCSB PDB 1BX2](https://www.rcsb.org/structure/1BX2) lists a 15-residue MBP peptide in chain C. Its coordinate records cover MBP residues 85–98 (14 residues). The terminal Arg99 appears in the deposited sequence and lacks coordinates. The 14-residue peptide in the checked-in template metadata matches the observed coordinate span. Manuscript wording can distinguish the deposited 15-mer from the 14 residues present in the structural template.
