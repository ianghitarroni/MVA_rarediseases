# MVA Rare Diseases

Privacy-preserving research workflow for exploring a local germline VCF and prioritizing variants relevant to Mosaic Variegated Aneuploidy (MVA).

This repository contains code and reproducible documentation only. Patient genomic files, clinical documents, intermediate files, annotation databases, and patient-level result tables are intentionally excluded from version control.

## Components

- `explorer_app.py`: local Streamlit explorer for the full VCF-derived Parquet table and prioritized candidate CSV.
- `pipeline/prepare_target_snpeff.py`: prepares and normalizes variants in configured MVA loci.
- `pipeline/run_target_annotation.py`: runs local SnpEff consequence annotation through WSL.
- `pipeline/build_candidate_report.py`: creates a transparent, readable candidate CSV.
- `pipeline/build_variant_parquet.py`: converts one local compressed VCF into a query-friendly Parquet dataset.
- `METHODS.md`: deidentified analysis methods, evidence model, validation plan, and limitations.

## Local setup

1. Create a Python environment and install `requirements.txt`.
2. Put exactly one `*.vcf.gz` file in `data/`; keep its index beside it.
3. Configure the reference and annotation resources described in `METHODS.md` under `resources/`.
4. Run the pipeline scripts in order, then start the explorer:

```powershell
.\run_explorer.ps1
```

The application reads local ignored files from `outputs/`. It does not need to upload genomic or clinical data.

## Security and clinical boundary

- Keep credentials in environment variables such as `HF_TOKEN`, never in source code.
- Inspect `git status` before every push. The supplied `.gitignore` excludes common genomic, clinical, reference, and result artifacts.
- A private repository reduces exposure but is not a substitute for an approved data-governance environment.
- Candidate scores are research prioritization, not ACMG/AMP classifications or clinical diagnoses. Findings require expert review, segregation/phasing where relevant, and orthogonal confirmation.
