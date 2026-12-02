#!/usr/bin/env python3
"""Create haplotypes that will be used to simulate sequence data. Converts variant
TSV to a bgzipped VCF and makes the two haplotype FASTA files."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

def write_vcf(path: Path, gt_field: str, snps: list, hdr: list) -> Path:
    body = [
        f"{r['chrom']}\t{r['pos']}\t{r['scenario_id']}\t{r['ref']}\t{r['alt']}"
        f"\t60\tPASS\tSID={r['scenario_id']}\tGT\t{r[gt_field]}"
        for r in snps
    ]
    path.write_text("\n".join([*hdr, *body]) + "\n")
    gz = path.with_suffix(path.suffix + ".gz")
    with gz.open("wb") as out:
        subprocess.run(["bgzip", "-c", str(path)], stdout=out, check=True)
    subprocess.run(["bcftools", "index", "-t", str(gz)], check=True)
    path.unlink()
    return gz

def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "-g",
        "--genome",
        type=Path,
    )
    p.add_argument("-c", "--chrom", default="chr1")
    p.add_argument(
        "-t",
        "--tsv",
        type=Path,
    )
    p.add_argument("-o", "--outdir", default="outdir")

    args = p.parse_args()

    with args.tsv.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    rows.sort(key=lambda r: (r["chrom"], int(r["pos"])))

    fai = Path(f"{args.genome}.fai")
    contigs = [
        f"##contig=<ID={f[0]},length={f[1]}>"
        for f in (l.split("\t") for l in fai.read_text().splitlines() if l.strip())
    ]
    header = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##INFO=<ID=SID,Number=1,Type=String,Description="Scenario ID">',
        *contigs,
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    ]

    outdir = Path(args.outdir)
    _ = write_vcf(outdir / "curated.vcf", "gt", rows, header)
    truth_vcf = write_vcf(outdir / "curated.truth.vcf", "truth_gt", rows, header)

    # Make haplotypes
    for i in (1, 2):
        hap = outdir / f"haplotype_{i}.fa"
        cmd_1 = ["samtools", "faidx", str(args.genome), args.chrom]
        cmd_2 = [
            "bcftools",
            "consensus",
            "-H",
            str(i),
            "-o",
            str(hap),
            str(truth_vcf),
        ]

        p1 = subprocess.Popen(cmd_1, stdout=subprocess.PIPE)
        if p1.stdout is None:
            raise RuntimeError("samtools faidx stdout was not piped")

        p2 = subprocess.Popen(cmd_2, stdin=p1.stdout)

        p1.stdout.close()
        p2.communicate()

        if p1.wait() != 0 or p2.returncode != 0:
            raise RuntimeError("samtools faidx | bcftools consensus failed")

    # Index CpG positions
    for hap in [
        f"{args.outdir}/haplotype_1.fa",
        f"{args.outdir}/haplotype_2.fa",
    ]:
        subprocess.run(["methylfix", "index", "-r", str(hap)], check=True)


if __name__ == "__main__":
    main()
