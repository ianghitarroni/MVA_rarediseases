"""Create a transparent CSV of protein-altering variants in MVA genes.

This is research prioritization, not an ACMG/AMP clinical classification.
Only locally available annotations are used.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "work" / "mva_annotated.vcf.gz"
OUTPUT = ROOT / "outputs" / "mva_suspected_variants.csv"
GNOMAD = ROOT / "resources" / "gnomad_bub1b_candidates.json"

CORE = {"BUB1B", "CEP57", "TRIP13"}
EXPANDED = {"CENATAC", "SLF2", "SMC5", "MAD1L1"}
PREFERRED_TRANSCRIPTS = {
    "BUB1B": "ENST00000287598",
    "CENATAC": "ENST00000334418",
    "MAD1L1": "ENST00000265854",
    "SLF2": "ENST00000238961",
}
IMPACT_ORDER = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}
CONSEQUENCE_ORDER = {
    "stop_gained": 10,
    "frameshift_variant": 9,
    "splice_acceptor_variant": 8,
    "splice_donor_variant": 8,
    "start_lost": 7,
    "missense_variant": 6,
    "splice_region_variant": 5,
}


def parse_info(text: str) -> dict[str, str | bool]:
    result: dict[str, str | bool] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = True
    return result


def parse_ann(text: str) -> list[dict[str, str]]:
    annotations = []
    for raw in text.split(",") if text and text != "." else []:
        fields = raw.split("|") + [""] * 16
        annotations.append(
            {
                "allele": fields[0],
                "consequence": fields[1],
                "impact": fields[2],
                "gene": fields[3],
                "gene_id": fields[4],
                "transcript": fields[6],
                "biotype": fields[7],
                "rank": fields[8],
                "hgvs_c": fields[9],
                "hgvs_p": fields[10],
                "warnings": fields[15],
            }
        )
    return annotations


def ann_rank(ann: dict[str, str]) -> tuple[int, int, int]:
    return (
        IMPACT_ORDER.get(ann["impact"], 0),
        max((CONSEQUENCE_ORDER.get(x, 0) for x in ann["consequence"].split("&")), default=0),
        int(ann["biotype"] == "protein_coding"),
    )


def clinvar_bucket(value: str) -> str:
    normalized = value.lower()
    if "pathogenic" in normalized and "conflicting" not in normalized:
        return "pathogenic"
    if "benign" in normalized and "conflicting" not in normalized:
        return "benign"
    if "uncertain" in normalized:
        return "vus"
    return "none"


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    gnomad = json.loads(GNOMAD.read_text(encoding="utf-8"))["variants"] if GNOMAD.exists() else {}
    records: list[dict[str, object]] = []
    samples: list[str] = []
    with gzip.open(INPUT, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            chrom, pos, identifier, ref, alt, qual, filt, info_text = fields[:8]
            info = parse_info(info_text)
            anns = [a for a in parse_ann(str(info.get("ANN", ""))) if a["gene"] in CORE | EXPANDED]
            qualifying = [a for a in anns if a["impact"] in {"HIGH", "MODERATE"}]
            if not qualifying:
                continue
            representative = max(qualifying, key=ann_rank)
            gene = representative["gene"]
            preferred_base = PREFERRED_TRANSCRIPTS.get(gene)
            preferred = next(
                (a for a in anns if preferred_base and a["transcript"].split(".")[0] == preferred_base),
                None,
            )

            fmt_keys = fields[8].split(":") if len(fields) > 8 else []
            sample_values = fields[9].split(":") if len(fields) > 9 else []
            sample = dict(zip(fmt_keys, sample_values))
            ad = sample.get("AD", ".").split(",")
            ad_ref = int(ad[0]) if ad and ad[0].isdigit() else None
            ad_alt = int(ad[1]) if len(ad) > 1 and ad[1].isdigit() else None
            allele_balance = (
                round(ad_alt / (ad_ref + ad_alt), 4)
                if ad_ref is not None and ad_alt is not None and ad_ref + ad_alt > 0
                else None
            )
            variant_key = f"{chrom}-{pos}-{ref}-{alt}"
            population = gnomad.get(variant_key, {})
            records.append(
                {
                    "sample": samples[0] if samples else "sample_1",
                    "gene": gene,
                    "gene_evidence_tier": "core" if gene in CORE else "expanded",
                    "chrom": chrom,
                    "pos_grch38": int(pos),
                    "ref": ref,
                    "alt": alt,
                    "variant_key_grch38": variant_key,
                    "identifier": "" if identifier == "." else identifier,
                    "genotype": sample.get("GT", "."),
                    "phase_status": "unphased" if "/" in sample.get("GT", "") else "phased_or_unknown",
                    "depth": int(sample["DP"]) if sample.get("DP", "").isdigit() else None,
                    "genotype_quality": int(sample["GQ"]) if sample.get("GQ", "").isdigit() else None,
                    "allelic_depth_ref": ad_ref,
                    "allelic_depth_alt": ad_alt,
                    "alt_allele_balance": allele_balance,
                    "site_quality": float(qual) if qual not in {"", "."} else None,
                    "filter": filt,
                    "worst_consequence": representative["consequence"],
                    "worst_impact": representative["impact"],
                    "representative_transcript": representative["transcript"],
                    "hgvs_c": representative["hgvs_c"],
                    "hgvs_p": representative["hgvs_p"],
                    "preferred_transcript": preferred["transcript"] if preferred else "",
                    "preferred_transcript_consequence": preferred["consequence"] if preferred else "not_assessed",
                    "preferred_transcript_hgvs_c": preferred["hgvs_c"] if preferred else "",
                    "preferred_transcript_hgvs_p": preferred["hgvs_p"] if preferred else "",
                    "clinvar_significance": str(info.get("CLNSIG", "")).replace("_", " "),
                    "clinvar_review_status": str(info.get("CLNREVSTAT", "")).replace("_", " "),
                    "clinvar_condition": str(info.get("CLNDN", "")).replace("_", " "),
                    "clinvar_hgvs": str(info.get("CLNHGVS", "")),
                    "gnomad_v4_exome_ac": population.get("exome_ac"),
                    "gnomad_v4_exome_an": population.get("exome_an"),
                    "gnomad_v4_exome_af": population.get("exome_af"),
                    "gnomad_v4_genome_ac": population.get("genome_ac"),
                    "gnomad_v4_genome_an": population.get("genome_an"),
                    "gnomad_v4_genome_af": population.get("genome_af"),
                    "gnomad_v4_homozygotes": population.get("homozygote_count"),
                    "cadd": population.get("cadd"),
                    "revel_max": population.get("revel_max"),
                    "spliceai_ds_max": population.get("spliceai_ds_max"),
                    "phylop": population.get("phylop"),
                    "sift_max": population.get("sift_max"),
                    "polyphen_max": population.get("polyphen_max"),
                    "protein_context": population.get("protein_context", ""),
                    "population_frequency_warning": population.get("frequency_warning", "Population frequency not yet added locally for this lower-priority variant."),
                    "inheritance_model": "autosomal_recessive_biallelic_reported",
                    "annotation_warning": representative["warnings"],
                    "clinvar_bucket": clinvar_bucket(str(info.get("CLNSIG", ""))),
                }
            )

    qualifying_per_gene = Counter(str(row["gene"]) for row in records)
    for row in records:
        score = 50 if row["gene_evidence_tier"] == "core" else 25
        preferred_consequence = str(row["preferred_transcript_consequence"])
        if preferred_consequence in {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost"}:
            score += 40
        elif "missense_variant" in preferred_consequence:
            score += 20
        elif row["worst_impact"] == "HIGH":
            score += 20
        else:
            score += 10
        bucket = str(row.pop("clinvar_bucket"))
        score += {"pathogenic": 60, "benign": -60, "vus": 5, "none": 0}[bucket]
        if qualifying_per_gene[str(row["gene"])] >= 2:
            score += 30
        if row["filter"] == "PASS" and (row["depth"] or 0) >= 10 and (row["genotype_quality"] or 0) >= 20:
            score += 5
        row["priority_score"] = score
        row["priority_tier"] = (
            "Tier 1 - strongest candidate"
            if score >= 140
            else "Tier 2 - plausible second allele"
            if score >= 90
            else "Tier 3 - review"
            if score >= 50
            else "Tier 4 - low priority"
        )
        if bucket == "pathogenic":
            summary = "ClinVar pathogenic/likely pathogenic assertion; verify review status, phenotype fit, inheritance, and primary evidence."
        elif bucket == "benign":
            summary = "ClinVar benign/likely benign; retained as a transparent negative comparator."
        elif "missense_variant" not in preferred_consequence:
            summary = "Protein-altering only on an alternative transcript; preferred transcript is non-coding/intronic at this position."
        else:
            summary = "Single heterozygous coding variant in an expanded MVA gene; no second qualifying allele identified in this VCF pass."
        row["interpretation_summary"] = summary
        clinvar_id = str(row["identifier"])
        row["evidence_url"] = (
            f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{clinvar_id}/"
            if row["clinvar_significance"] and clinvar_id.isdigit()
            else "https://www.ncbi.nlm.nih.gov/gtr/conditions/C4551972/"
        )
        row["limitations"] = "Research prioritization only; phase/segregation, formal ACMG/AMP review, and orthogonal confirmation required."

    records.sort(key=lambda row: (-int(row["priority_score"]), str(row["gene"]), int(row["pos_grch38"])))
    if not records:
        raise RuntimeError("No HIGH/MODERATE MVA-gene variants were found")

    columns = [
        "priority_tier", "priority_score", "interpretation_summary", "gene", "gene_evidence_tier",
        "variant_key_grch38", "chrom", "pos_grch38", "ref", "alt", "identifier", "genotype",
        "phase_status", "depth", "genotype_quality", "allelic_depth_ref", "allelic_depth_alt",
        "alt_allele_balance", "site_quality", "filter", "worst_consequence", "worst_impact",
        "representative_transcript", "hgvs_c", "hgvs_p", "preferred_transcript",
        "preferred_transcript_consequence", "preferred_transcript_hgvs_c", "preferred_transcript_hgvs_p",
        "clinvar_significance", "clinvar_review_status", "clinvar_condition", "clinvar_hgvs",
        "gnomad_v4_exome_ac", "gnomad_v4_exome_an", "gnomad_v4_exome_af", "gnomad_v4_genome_ac",
        "gnomad_v4_genome_an", "gnomad_v4_genome_af", "gnomad_v4_homozygotes", "cadd", "revel_max",
        "spliceai_ds_max", "phylop", "sift_max", "polyphen_max", "protein_context",
        "population_frequency_warning", "inheritance_model", "annotation_warning", "evidence_url", "limitations", "sample",
    ]
    with OUTPUT.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    print(f"Wrote {len(records)} candidate rows to {OUTPUT}")


if __name__ == "__main__":
    main()
