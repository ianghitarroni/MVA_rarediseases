"""Convert the original VCF to a query-friendly local Parquet dataset."""

from __future__ import annotations

import gzip
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "outputs" / "all_variants.parquet"
CHUNK_SIZE = 100_000
MVA_REGIONS = {
    "5": ((892849, 919357, "TRIP13"),),
    "7": ((1815787, 2233243, "MAD1L1"),),
    "9": ((70258270, 70354874, "SMC5"),),
    "10": ((100912963, 100965134, "SLF2"),),
    "11": ((95789965, 95837070, "CEP57"), (118998051, 119015811, "CENATAC")),
    "15": ((40160984, 40221137, "BUB1B"),),
}
SCHEMA = pa.schema(
    [
        ("chrom", pa.string()), ("pos", pa.int64()), ("id", pa.string()), ("ref", pa.string()),
        ("alt", pa.string()), ("qual", pa.float64()), ("filter", pa.string()), ("variant_type", pa.string()),
        ("genotype", pa.string()), ("depth", pa.int32()), ("genotype_quality", pa.int32()),
        ("allelic_depth_ref", pa.int32()), ("allelic_depth_alt_total", pa.int32()),
        ("alt_allele_balance", pa.float64()), ("site_depth", pa.int32()), ("mapping_quality", pa.float64()),
        ("quality_by_depth", pa.float64()), ("fisher_strand", pa.float64()), ("strand_odds_ratio", pa.float64()),
        ("mq_rank_sum", pa.float64()), ("read_pos_rank_sum", pa.float64()), ("base_q_rank_sum", pa.float64()),
        ("allele_count", pa.string()), ("site_allele_frequency", pa.string()), ("dbsnp_membership", pa.bool_()),
        ("mva_gene", pa.string()), ("variant_key", pa.string()),
    ]
)


def info_dict(text: str) -> dict[str, str | bool]:
    result: dict[str, str | bool] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = True
    return result


def as_int(value: str | None) -> int | None:
    return int(value) if value and value not in {"."} and value.lstrip("-").isdigit() else None


def as_float(value: str | None) -> float | None:
    try:
        return float(value) if value and value != "." else None
    except ValueError:
        return None


def mva_gene(chrom: str, pos: int) -> str:
    for start, end, gene in MVA_REGIONS.get(chrom, ()):
        if start <= pos <= end:
            return gene
    return ""


def variant_type(ref: str, alt: str) -> str:
    alleles = alt.split(",")
    if all(len(ref) == 1 and len(a) == 1 for a in alleles):
        return "SNV"
    if any(a.startswith("<") or "[" in a or "]" in a for a in alleles):
        return "SV/symbolic"
    return "indel/complex"


def fresh_columns() -> dict[str, list[object]]:
    return {field.name: [] for field in SCHEMA}


def write_chunk(writer: pq.ParquetWriter, columns: dict[str, list[object]]) -> int:
    size = len(columns["chrom"])
    if size:
        writer.write_table(pa.Table.from_pydict(columns, schema=SCHEMA))
    return size


def main() -> None:
    vcfs = sorted((ROOT / "data").glob("*.vcf.gz"))
    if len(vcfs) != 1:
        raise RuntimeError(f"Expected exactly one *.vcf.gz in {ROOT / 'data'}, found {len(vcfs)}")
    input_vcf = vcfs[0]
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    columns = fresh_columns()
    total = 0
    with pq.ParquetWriter(OUTPUT, SCHEMA, compression="zstd", compression_level=6) as writer:
        with gzip.open(input_vcf, "rt", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                chrom, pos_text, identifier, ref, alt, qual, filt, info_text = fields[:8]
                pos = int(pos_text)
                info = info_dict(info_text)
                fmt = dict(zip(fields[8].split(":"), fields[9].split(":"))) if len(fields) > 9 else {}
                ad = fmt.get("AD", "").split(",")
                ad_ref = as_int(ad[0]) if ad else None
                alt_depths = [as_int(x) for x in ad[1:]]
                ad_alt = sum(x for x in alt_depths if x is not None) if any(x is not None for x in alt_depths) else None
                balance = ad_alt / (ad_ref + ad_alt) if ad_ref is not None and ad_alt is not None and ad_ref + ad_alt else None
                row = {
                    "chrom": chrom, "pos": pos, "id": "" if identifier == "." else identifier,
                    "ref": ref, "alt": alt, "qual": as_float(qual), "filter": filt,
                    "variant_type": variant_type(ref, alt), "genotype": fmt.get("GT", "."),
                    "depth": as_int(fmt.get("DP")), "genotype_quality": as_int(fmt.get("GQ")),
                    "allelic_depth_ref": ad_ref, "allelic_depth_alt_total": ad_alt,
                    "alt_allele_balance": balance, "site_depth": as_int(str(info.get("DP", ""))),
                    "mapping_quality": as_float(str(info.get("MQ", ""))),
                    "quality_by_depth": as_float(str(info.get("QD", ""))),
                    "fisher_strand": as_float(str(info.get("FS", ""))),
                    "strand_odds_ratio": as_float(str(info.get("SOR", ""))),
                    "mq_rank_sum": as_float(str(info.get("MQRankSum", ""))),
                    "read_pos_rank_sum": as_float(str(info.get("ReadPosRankSum", ""))),
                    "base_q_rank_sum": as_float(str(info.get("BaseQRankSum", ""))),
                    "allele_count": str(info.get("AC", "")), "site_allele_frequency": str(info.get("AF", "")),
                    "dbsnp_membership": bool(info.get("DB", False)), "mva_gene": mva_gene(chrom, pos),
                    "variant_key": f"{chrom}-{pos}-{ref}-{alt}",
                }
                for key, value in row.items():
                    columns[key].append(value)
                if len(columns["chrom"]) >= CHUNK_SIZE:
                    total += write_chunk(writer, columns)
                    print(f"Processed {total:,} records", flush=True)
                    columns = fresh_columns()
        total += write_chunk(writer, columns)
    print(f"Wrote {total:,} records to {OUTPUT}")


if __name__ == "__main__":
    main()
