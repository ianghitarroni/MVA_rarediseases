"""Build the input files for a local, MVA-targeted SnpEff database.

The script keeps only the seven curated MVA-associated genes from the
Ensembl release 116 GTF and combines the corresponding chromosome FASTAs.
It never opens a network connection and never reads the patient VCF.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESOURCES = ROOT / "resources"
GENOME = "mva_grch38_116"
OUT = RESOURCES / "snpeff" / GENOME
TARGETS = {"BUB1B", "CEP57", "TRIP13", "CENATAC", "SLF2", "SMC5", "MAD1L1"}
CHROMS = ("5", "7", "9", "10", "11", "15")


def attribute(text: str, key: str) -> str | None:
    match = re.search(rf'{re.escape(key)} "([^"]+)"', text)
    return match.group(1) if match else None


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gtf_source = RESOURCES / "Homo_sapiens.GRCh38.116.gtf.gz"

    gene_ids: dict[str, str] = {}
    coordinates: list[tuple[str, str, int, int, str, str]] = []
    with gzip.open(gtf_source, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            symbol = attribute(fields[8], "gene_name")
            gene_id = attribute(fields[8], "gene_id")
            if symbol in TARGETS and gene_id:
                gene_ids[gene_id] = symbol
                coordinates.append(
                    (symbol, fields[0], int(fields[3]), int(fields[4]), fields[6], gene_id)
                )

    missing = TARGETS - set(gene_ids.values())
    if missing:
        raise RuntimeError(f"Genes missing from Ensembl GTF: {sorted(missing)}")

    with gzip.open(gtf_source, "rt", encoding="utf-8") as source, (OUT / "genes.gtf").open(
        "w", encoding="utf-8", newline="\n"
    ) as target:
        target.write("#!genome-build GRCh38\n#!genome-version Ensembl_release_116\n")
        for line in source:
            if line.startswith("#"):
                continue
            gene_id = attribute(line.rsplit("\t", 1)[-1], "gene_id")
            if gene_id in gene_ids:
                target.write(line)

    with (OUT / "sequences.fa").open("wb") as target:
        for chrom in CHROMS:
            with gzip.open(RESOURCES / f"chr{chrom}.fa.gz", "rb") as source:
                while block := source.read(1024 * 1024):
                    target.write(block)

    with (RESOURCES / "mva_gene_regions.tsv").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("gene\tchrom\tstart\tend\tstrand\tensembl_gene_id\n")
        for row in sorted(coordinates, key=lambda item: (int(item[1]), item[2])):
            handle.write("\t".join(map(str, row)) + "\n")

    print(f"Prepared {len(gene_ids)} genes in {OUT}")


if __name__ == "__main__":
    main()
