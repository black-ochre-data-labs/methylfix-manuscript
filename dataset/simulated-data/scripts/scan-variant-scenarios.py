#!/usr/bin/env python3
"""
Pick real sites that can be mutated into methylfix scenarios.
Made with significant assistance of Cursor.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from pyfaidx import Fasta

FIELDS = [
    "scenario_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gt",
    "truth_gt",
    "expected_snp_class",
    "notes",
]
ACGT = set("ACGT")
UNPHASED_TEMPLATES = (
    ("CA", "T", "G"),
    ("CT", "A", "G"),
    ("AG", "C", "T"),
    ("TG", "C", "A"),
    ("AA", "C", "G"),
    ("GG", "C", "A"),
    ("TA", "C", "G"),
    ("GA", "C", "G"),
)
UNPHASED_BY_AB = {ab: (alt_a, alt_b) for ab, alt_a, alt_b in UNPHASED_TEMPLATES}
IGNORE_FLAVOURS = [f"{r}>{a}" for r in "ACGT" for a in "ACGT" if r != a]
CAP_PER_WINDOW = 64

CELL_FLAVOURS = {
    "hom_destroy": ["CtoT", "CtoA", "CtoG", "GtoA", "GtoT", "GtoC"],
    "hom_both": ["CtoG", "GtoC"],
    "hom_create": ["TG_TtoC", "AG_AtoC", "GG_GtoC", "CpH_HtoG"],
    "het_existing_nc": ["CtoA", "CtoG_not_offset"],
    "het_existing_cf": ["CtoT", "GtoA", "GtoT", "GtoC_not_offset"],
    "het_offset": ["CtoG_fiveC", "GtoC_threeG"],
    "het_denovo_nc": ["ApG", "GpG"],
    "het_denovo_cf": ["TpG", "CpH"],
    "het_ignore": IGNORE_FLAVOURS,
    "consec_unphased": [ab for ab, _, _ in UNPHASED_TEMPLATES],
    "consec_phased": ["nc_opposite", "confound_flank", "stagger"],
}


def load_cpg_starts(bed: Path, chrom: str) -> set[int]:
    starts: set[int] = set()
    with bed.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            c, start, _ = line.split("\t")[:3]
            if c == chrom:
                starts.add(int(start))
    return starts


def ok(seq: str, i: int) -> bool:
    return 0 < i < len(seq) - 1 and all(seq[j] in ACGT for j in (i - 1, i, i + 1))


def in_cpg(i: int, cpg: set[int]) -> bool:
    return i in cpg or (i - 1) in cpg


def far(pos1: list[int], occupied: list[int], gap: int) -> bool:
    return all(abs(p - q) >= gap for p in pos1 for q in occupied)


def snp(chrom, pos0, ref, alt, gt, sid, cls, notes, truth_gt=None):
    return {
        "scenario_id": sid,
        "chrom": chrom,
        "pos": pos0 + 1,
        "ref": ref,
        "alt": alt,
        "gt": gt,
        "truth_gt": truth_gt or gt,
        "expected_snp_class": cls,
        "notes": notes,
    }


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-f", "--fasta", type=Path, required=True)
    p.add_argument("-b", "--cpg-bed", type=Path, required=True)
    p.add_argument("-c", "--chrom", default="chr20")
    p.add_argument("-n", "--n", type=int, default=50)
    p.add_argument("--min-gap", type=int, default=1000)
    p.add_argument("-o", "--out", type=Path, required=True)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    chrom, n, gap = args.chrom, args.n, args.min_gap
    fa = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True)
    if chrom not in fa:
        raise SystemExit(f"{chrom} not in FASTA")
    seq = str(fa[chrom])
    cpg = load_cpg_starts(args.cpg_bed, chrom)
    seq_len = len(seq)
    width = max(1, seq_len // n)
    occupied: list[int] = []

    buckets: dict[str, dict[str, list[int]]] = {
        cell: {fl: [] for fl in flavours}
        for cell, flavours in CELL_FLAVOURS.items()
    }
    last_kept: dict[tuple[str, str, int], int] = {}

    def add(cell: str, flavour: str, pos0: int) -> None:
        w = min(n - 1, max(0, (pos0 - 1) // width))
        key = (cell, flavour, w)
        stride = max(gap, width // CAP_PER_WINDOW)
        last = last_kept.get(key)
        if last is not None and pos0 - last < stride:
            return
        last_kept[key] = pos0
        buckets[cell][flavour].append(pos0)

    for i in range(1, seq_len - 1):
        if not ok(seq, i):
            continue
        five, ref, three = seq[i - 1], seq[i], seq[i + 1]
        ic = in_cpg(i, cpg)

        if ic:
            if i in cpg and ref == "C":
                add("hom_destroy", "CtoT", i)
                add("hom_destroy", "CtoA", i)
                if five != "C":
                    add("hom_destroy", "CtoG", i)
                else:
                    add("hom_both", "CtoG", i)
                add("het_existing_nc", "CtoA", i)
                if five != "C":
                    add("het_existing_nc", "CtoG_not_offset", i)
                add("het_existing_cf", "CtoT", i)
                if five == "C":
                    add("het_offset", "CtoG_fiveC", i)
            if (i - 1) in cpg and ref == "G":
                add("hom_destroy", "GtoA", i)
                add("hom_destroy", "GtoT", i)
                if three != "G":
                    add("hom_destroy", "GtoC", i)
                else:
                    add("hom_both", "GtoC", i)
                add("het_existing_cf", "GtoA", i)
                add("het_existing_cf", "GtoT", i)
                if three != "G":
                    add("het_existing_cf", "GtoC_not_offset", i)
                else:
                    add("het_offset", "GtoC_threeG", i)
        else:
            if ref == "T" and three == "G":
                add("hom_create", "TG_TtoC", i)
                add("het_denovo_cf", "TpG", i)
            if ref == "A" and three == "G":
                add("hom_create", "AG_AtoC", i)
                add("het_denovo_nc", "ApG", i)
            if ref == "G" and three == "G" and five != "C":
                add("hom_create", "GG_GtoC", i)
                add("het_denovo_nc", "GpG", i)
            if five == "C" and ref != "G":
                add("hom_create", "CpH_HtoG", i)
                add("het_denovo_cf", "CpH", i)
            for alt in "ACGT":
                if alt == ref:
                    continue
                if alt == "C" and three == "G":
                    continue
                if alt == "G" and five == "C":
                    continue
                add("het_ignore", f"{ref}>{alt}", i)

        if ok(seq, i + 1):
            a, b = ref, seq[i + 1]
            ab = a + b
            if (
                ab != "CG"
                and ab in UNPHASED_BY_AB
                and not in_cpg(i, cpg)
                and not in_cpg(i + 1, cpg)
            ):
                alt_a, alt_b = UNPHASED_BY_AB[ab]
                if (
                    alt_a != a
                    and alt_b != b
                    and "C" in (a, alt_a)
                    and "G" in (b, alt_b)
                ):
                    add("consec_unphased", ab, i)
            three_pair = seq[i + 2]
            # 8a owns C[!G]; CC with 3′ G is 8c (same C>T + C>G, but stagger)
            if a == "C" and b != "G" and not (b == "C" and three_pair == "G"):
                add("consec_phased", "nc_opposite", i)
            if a == "A" and b == "T" and three_pair == "G":
                add("consec_phased", "confound_flank", i)
            if a == "C" and b == "C" and three_pair == "G":
                add("consec_phased", "stagger", i)

    def emit(cell: str, flavour: str, pos0: int, k: int) -> list[dict]:
        ref = seq[pos0]
        if cell in {"hom_destroy", "hom_both"}:
            alt = {
                "CtoT": "T",
                "CtoA": "A",
                "CtoG": "G",
                "GtoA": "A",
                "GtoT": "T",
                "GtoC": "C",
            }[flavour]
            five, three = seq[pos0 - 1], seq[pos0 + 1]
            creates = (
                (ref == "C" and alt == "G" and five == "C")
                or (ref == "G" and alt == "C" and three == "G")
            )
            notes = (
                f"hom {ref}>{alt} destroys CpG and creates neighbour"
                if creates
                else f"hom {ref}>{alt} destroys CpG"
            )
            return [snp(chrom, pos0, ref, alt, "1|1", "", "hom_sub", notes)]
        if cell == "hom_create":
            if flavour == "CpH_HtoG":
                return [snp(chrom, pos0, ref, "G", "1|1", "", "hom_sub",
                            f"hom {ref}>G with 5'C creates CpG")]
            notes = {
                "TG_TtoC": "hom T>C at TG creates CpG",
                "AG_AtoC": "hom A>C at AG creates CpG",
                "GG_GtoC": "hom G>C at GG creates CpG",
            }[flavour]
            return [snp(chrom, pos0, ref, "C", "1|1", "", "hom_sub", notes)]
        if cell == "het_existing_nc":
            if flavour == "CtoA":
                return [snp(chrom, pos0, "C", "A", "0|1", "", "non-confounding",
                            "het C>A at CpG")]
            return [snp(chrom, pos0, "C", "G", "0|1", "", "non-confounding",
                        "het C>G at CpG (not offset)")]
        if cell == "het_existing_cf":
            alt = {"CtoT": "T", "GtoA": "A", "GtoT": "T", "GtoC_not_offset": "C"}[flavour]
            return [snp(chrom, pos0, ref, alt, "0|1", "", "confounding",
                        f"het {ref}>{alt} at CpG")]
        if cell == "het_offset":
            if flavour == "CtoG_fiveC":
                return [snp(chrom, pos0, "C", "G", "0|1", "", "confounding",
                            "het C>G offset (5'=C)")]
            return [snp(chrom, pos0, "G", "C", "0|1", "", "confounding",
                        "het G>C offset (3'=G)")]
        if cell == "het_denovo_nc":
            if flavour == "ApG":
                return [snp(chrom, pos0, "A", "C", "0|1", "", "non-confounding",
                            "het A>C ApG de novo")]
            return [snp(chrom, pos0, "G", "C", "0|1", "", "non-confounding",
                        "het G>C GpG de novo")]
        if cell == "het_denovo_cf":
            if flavour == "TpG":
                return [snp(chrom, pos0, "T", "C", "0|1", "", "confounding",
                            "het T>C TpG de novo")]
            return [snp(chrom, pos0, ref, "G", "0|1", "", "confounding",
                        f"het {ref}>G CpH de novo")]
        if cell == "het_ignore":
            alt = flavour.split(">")[1]
            return [snp(chrom, pos0, ref, alt, "0|1", "", "ignore",
                        f"het {ref}>{alt} no CpG")]
        if cell == "consec_unphased":
            a, b = seq[pos0], seq[pos0 + 1]
            alt_a, alt_b = UNPHASED_BY_AB[flavour]
            notes = f"unphased {a}{b} {a}>{alt_a} + {b}>{alt_b}"
            # The CG exists only in trans: hap1 must carry the C at pos0 and
            # the G at pos0+1. The VCF stays 0/1 so methylfix sees no phase.
            truth_a = "0|1" if a == "C" else "1|0"
            truth_b = "0|1" if b == "G" else "1|0"
            return [
                snp(chrom, pos0, a, alt_a, "0/1", "", "ambiguous", notes, truth_a),
                snp(chrom, pos0 + 1, b, alt_b, "0/1", "", "ambiguous", notes, truth_b),
            ]
        a, b = seq[pos0], seq[pos0 + 1]
        if flavour == "nc_opposite":
            notes = f"phased hap1=CG hap2=T{b}"
            return [
                snp(chrom, pos0, a, "T", "0|1", "", "phased_group", notes),
                snp(chrom, pos0 + 1, b, "G", "1|0", "", "phased_group", notes),
            ]
        if flavour == "confound_flank":
            notes = (
                f"phased hap1=AT hap2=TC "
                f"(CpG=C{pos0 + 2}G flank; opposite=TG)"
            )
            return [
                snp(chrom, pos0, "A", "T", "0|1", "", "phased_group", notes),
                snp(chrom, pos0 + 1, "T", "C", "0|1", "", "phased_group", notes),
            ]
        notes = f"phased stagger hap1=CG@{pos0 + 1} hap2=CG@{pos0 + 2}"
        return [
            snp(chrom, pos0, "C", "T", "0|1", "", "phased_group", notes),
            snp(chrom, pos0 + 1, "C", "G", "1|0", "", "phased_group", notes),
        ]

    def take(pos_list: list[int], cell: str, flavour: str, k: int,
             lo: int | None, hi: int | None) -> list[dict] | None:
        for j, pos0 in enumerate(pos_list):
            if lo is not None and not (lo <= pos0 < hi):
                continue
            rows = emit(cell, flavour, pos0, k)
            if far([r["pos"] for r in rows], occupied, gap):
                del pos_list[j]
                return rows
        return None

    def place(cell: str, prefix: str, extra: int = 0, pair: bool = False) -> list[dict]:
        flavours = CELL_FLAVOURS[cell]
        n_fl = len(flavours)
        out: list[dict] = []
        for k in range(n):
            lo = 1 + k * width
            hi = seq_len - 1 if k == n - 1 else min(seq_len - 1, lo + width)
            order = [flavours[(k + j) % n_fl] for j in range(n_fl)]
            rows = take(buckets[cell][order[0]], cell, order[0], k, lo, hi)
            if rows is None:
                rows = take(buckets[cell][order[0]], cell, order[0], k, None, None)
            if rows is None:
                for fl in order[1:]:
                    rows = take(buckets[cell][fl], cell, fl, k, lo, hi)
                    if rows is not None:
                        break
            if rows is None:
                for fl in order[1:]:
                    rows = take(buckets[cell][fl], cell, fl, k, None, None)
                    if rows is not None:
                        break
            if rows is None:
                raise SystemExit(f"{cell}: could not place site {k + 1}/{n}")
            num = k + 1 + extra
            base = f"{prefix}_{num:02d}"
            ids = [f"{base}_1", f"{base}_2"] if pair else [base]
            for r, sid in zip(rows, ids):
                r["scenario_id"] = sid
            occupied.extend(r["pos"] for r in rows)
            out.extend(rows)
        return out

    rows: list[dict] = []
    for cell, prefix, extra, pair in [
        ("consec_phased", "consec_phased", 0, True),
        ("consec_unphased", "consec_unphased", 0, True),
        ("hom_destroy", "hom_destroy", 0, False),
        ("hom_both", "hom_both", 0, False),
        ("hom_create", "hom_create", 0, False),
        ("het_existing_nc", "het_existing", 0, False),
        ("het_existing_cf", "het_existing", n, False),
        ("het_offset", "het_offset", 0, False),
        ("het_denovo_nc", "het_denovo", 0, False),
        ("het_denovo_cf", "het_denovo", n, False),
        ("het_ignore", "het_ignore", 0, False),
    ]:
        placed = place(cell, prefix, extra, pair)
        if cell == "hom_destroy":
            if not any(
                r["ref"] == "C" and r["alt"] == "T" and r["gt"] == "1|1"
                for r in placed
            ):
                raise SystemExit("hom_destroy: no homozygous C>T planted")
        n_sites = len(placed) // (2 if pair else 1)
        rows.extend(placed)
        print(f"{cell}: {n_sites} sites", flush=True)

    rows.sort(key=lambda r: (r["chrom"], r["pos"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} rows -> {args.out}")


if __name__ == "__main__":
    main()
