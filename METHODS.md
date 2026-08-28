# Methods

## Scope and privacy model

This workflow supports research prioritization of germline small variants for Mosaic Variegated Aneuploidy (MVA) and related chromosome-instability disorders. Patient VCF/FASTQ files, phenotype documents, sample identifiers, intermediate files, and patient-level results remain local and are excluded from Git. The repository stores only analysis code and deidentified methods.

The workflow is not a validated clinical pipeline and does not itself establish a diagnosis.

## Inputs

The primary input is a single-sample, bgzip-compressed VCF aligned to GRCh38, accompanied by a tabix or CSI index. The analysis uses genotype (`GT`), allelic depth (`AD`), read depth (`DP`), genotype quality (`GQ`), site quality, filter state, and caller-provided quality annotations when available.

A structured phenotype profile is maintained locally using HPO identifiers. Phenotype terms inform gene and disease-model prioritization but are not committed to this repository. Family reproductive history is treated as phenotype evidence because it may support chromosome-instability or recessive inheritance models.

## VCF quality control and normalization

The VCF is checked for decompression, header integrity, declared reference assembly, contig naming, sample count, sorted order, and successful indexing. Variants in target regions are decomposed and left-normalized against the matching GRCh38 reference where needed. Reference/alternate allele agreement is checked before annotation.

The full VCF is converted in streaming chunks to Zstandard-compressed Parquet. This provides responsive local filtering without loading the complete call set into memory. The original VCF remains the source of truth.

## Disease-focused analysis

The initial MVA panel contains the established core genes `BUB1B`, `CEP57`, and `TRIP13`. An exploratory extended set includes `CENATAC`, `SLF2`, `SMC5`, and `MAD1L1`, which are reviewed separately from the core disease genes. Genomic intervals and transcript assumptions are tied to GRCh38 and must be rechecked when annotation releases change.

The focused analysis does not replace genome-wide rare-disease review. If the MVA-focused model is unresolved, the next pass should include phenotype-driven genome-wide coding/splice prioritization, CNV and structural-variant analysis, mitochondrial review where indicated, repeat expansions where clinically relevant, and assessment of coverage gaps.

## Functional and population annotation

Target variants are annotated locally with SnpEff 5.2b using a GRCh38 transcript database built from Ensembl release 116. Consequences are evaluated across transcripts while retaining a nominated clinically relevant transcript where available. ClinVar GRCh38 assertions and review status are added from a locally downloaded release. Population frequency and selected computational evidence can be added from gnomAD v4 or another versioned local source.

Every external database release, reference FASTA checksum, transcript build, and annotation command should be recorded in the local analysis log. Database assertions are evidence inputs, not automatic classifications.

## Candidate prioritization

The candidate CSV retains traceable fields for locus, alleles, genotype, depth, allelic balance, consequence, transcript/HGVS representation, ClinVar evidence, population frequency, computational annotations, inheritance model, and limitations.

The transparent research score gives greater weight to:

- membership in a core MVA gene;
- predicted loss-of-function or relevant splice consequences;
- sufficiently supported calls passing quality filters;
- rare or absent population observations;
- curated pathogenic/likely pathogenic assertions with appropriate review;
- a plausible second allele in a recessive gene; and
- concordance with the phenotype and family history.

Benign evidence, excessive population frequency, poor call quality, incompatible inheritance, or annotation limited to a non-relevant transcript reduce priority. The score is a triage device only and is not an ACMG/AMP classification.

## Explorer and report

The Streamlit application uses Polars lazy scans over the local Parquet file. Users can filter by chromosome, genotype, variant type, caller filter, depth, genotype quality, MVA locus, rsID, or exact coordinate/key. The candidate view reads a UTF-8 CSV designed to remain understandable to both analysts and downstream software.

No patient-level rows are embedded in the application source. Findings appear only when the locally generated, Git-ignored result files are present.

## Validation and reanalysis

Prioritized calls should be inspected in an alignment viewer and confirmed with an orthogonal method suitable for the variant class. Recessive candidate pairs require parental segregation and/or read-backed or laboratory phasing to establish whether variants are in trans. Copy-number, structural, low-complexity, mosaic, and poorly covered events require dedicated methods.

FASTQ reanalysis is most useful when the VCF is incomplete, a candidate has uncertain read support, coverage must be assessed, phasing is needed, or CNV/SV calling is required. A resource-conscious implementation can align and sort one lane at a time, merge lane-level BAM/CRAM files, mark duplicates, and retain CRAM rather than BAM when a verified reference is available. Reprocessing does not guarantee a more informative result; it enables questions the small-variant VCF cannot answer.

MVA is characterized by chromosome-number instability. Cytogenetic testing such as karyotype, chromosomal microarray, or appropriately designed FISH remains important because a germline small-variant VCF cannot by itself demonstrate mosaic whole-chromosome aneuploidy.

## Software environment used during development

- Python 3.13.1
- bcftools 1.19
- SnpEff 5.2b
- Streamlit 1.52.2
- Polars 1.41.0
- PyArrow 22.0.0
- pandas 2.2.3
- huggingface-hub 1.29.0

## Public resources

- GRCh38 reference and Ensembl annotation: https://www.ensembl.org/
- ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- gnomAD: https://gnomad.broadinstitute.org/
- Human Phenotype Ontology: https://hpo.jax.org/
