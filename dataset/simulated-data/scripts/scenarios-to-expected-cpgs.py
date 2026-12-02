#!/usr/bin/env python3
"""Convert a variant-scenarios TSV to a planted-CpG scoring table.

Purpose
-------
SNP-centric scenarios.tsv becomes CpG-centric expected table for A.1 (presence /
absence in MethylDackel extracts).

The TSV is SNP-centric (VCF 1-based pos, REF/ALT/GT). The CSV is CpG-centric
(0-based C start, end = start+2), except ignore rows with no touching CpG,
which use the SNP interval (has_cpg=False).

Inputs / outputs
----------------
-t  variant-scenarios TSV
-g  reference FASTA used to place those SNPs
-o  output CSV path
Does not read haplotype FASTAs, 1kGP VCFs, or methylfix .cpg.bed. Presence is
reconstructed from REF + curated SNPs only.

Grouping
--------
- phased_group and ambiguous IDs ending _1/_2 are collapsed
  (consec_phased_02_1 + _2 → consec_phased_02).
- Other IDs are one SNP = one scenario.
- Offset, stagger, and hom destroy+create emit two CSV rows with the same scenario_id.

Coordinate / haplotype reconstruction
-------------------------------------
- SNP pos0 = VCF pos - 1.
- Window: [min(pos0)-1, max(pos0)+3).
- Phased GT: 0|1 → hap1=REF hap2=ALT; 1|0 swapped; 1|1 both ALT.
- Unphased GT (ambiguous): do not invent phase; present_hap1/2 = NA;
  should_quantify = no.
- Abort on REF mismatch with the FASTA.
- Candidate CG starts = union of CGs on ref, hap1, hap2 (phased) in that
  window. Keep a start only if the SNP sits on the C or the G.
- ignore with no touching CG: one row at the SNP, has_cpg=False,
  should_quantify=no.

should_quantify / flavour
-------------------------
- ignore / ambiguous → no
- non-confounding → yes
- confounding → no (includes standalone offset; flavour=offset if >1 CpG)
- hom_sub → yes if either hap has the CpG, else no.
  flavour: hom_create / hom_destroy; if the SNP both destroys and creates,
  hom_both_create / hom_both_destroy (do not group those rows with pure
  destroy or pure create)
- phased_group:
    - >1 kept CpG start → stagger → no
    - one CpG, opposite-hap dyad in {TG, CC, CT, CA} → confound_flank → no
    - one CpG, other opposite → nc_opposite → yes

Scoring
-------
Left-join FROM this table TO MethylDackel (do not inner-join on CpG start).
record_type=cpg: match chrom + 0-based C start; expect presence iff
should_quantify=yes (given coverage).
record_type=snp: no touching CpG; expect no extract overlapping [start, end).
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

from pyfaidx import Fasta

FIELDS = [
    "scenario_id",
    "chrom",
    "start",
    "end",
    "present_hap1",
    "present_hap2",
    "should_quantify",
    "expected_snp_class",
    "flavour",
    "has_cpg",
    "record_type",
]
PAIR_CLASSES = frozenset({"phased_group", "ambiguous"})
# Scanner pair IDs are {prefix}_{NN}_{1|2}, e.g. consec_phased_03_1.
PAIR_RE = re.compile(r"^(.+_\d{2})_([12])$")
CONFOUNDING_DYADS = frozenset({"TG", "CC", "CT", "CA"})


def _flag(v: bool | str) -> str:
    if v == "NA":
        return "NA"
    if isinstance(v, str):
        raise TypeError(f"unexpected present_hap value {v!r}")
    return "true" if v else "false"


def hap_allele(ref: str, alt: str, gt: str, hap: int) -> str:
    if len(ref) != 1 or len(alt) != 1:
        raise SystemExit(f"REF/ALT must be 1 bp, got {ref!r}/{alt!r}")
    gt = gt.strip()
    if "/" in gt:
        raise SystemExit(f"unphased GT {gt!r}; will not invent phase")
    alleles = gt.split("|")
    if len(alleles) != 2 or alleles[0] not in "01" or alleles[1] not in "01":
        raise SystemExit(f"expected phased 0|1-style GT, got {gt!r}")
    return ref if alleles[hap - 1] == "0" else alt


def group_id(sid: str, cls: str) -> str:
    if cls in PAIR_CLASSES:
        m = PAIR_RE.match(sid)
        if m:
            return m.group(1)
    return sid


def find_cgs(seq: str, lo: int) -> set[int]:
    return {lo + i for i in range(len(seq) - 1) if seq[i : i + 2] == "CG"}


def _opposite_dyad(
    start: int, p1: bool, p2: bool, hap_seqs: list[str], lo: int
) -> str | None:
    i = start - lo
    if p1 and not p2:
        return hap_seqs[1][i : i + 2]
    if p2 and not p1:
        return hap_seqs[0][i : i + 2]
    return None


def should_quantify(
    cls: str,
    start: int,
    p1: bool,
    p2: bool,
    starts: dict[int, list[bool]],
    hap_seqs: list[str],
    lo: int,
) -> str:
    if cls in {"ignore", "ambiguous"}:
        return "no"
    if not (p1 or p2):
        return "no"
    if cls == "phased_group" and len(starts) > 1:
        return "no"
    if cls == "confounding" and len(starts) > 1:
        return "no"
    if cls == "non-confounding":
        return "yes"
    if cls == "confounding":
        return "no"
    if cls == "hom_sub":
        return "yes"
    if cls != "phased_group":
        return "no"
    opp = _opposite_dyad(start, p1, p2, hap_seqs, lo)
    if opp is None:
        return "yes"
    return "no" if opp in CONFOUNDING_DYADS else "yes"


def flavour(
    cls: str,
    start: int,
    p1: bool,
    p2: bool,
    starts: dict[int, list[bool]],
    hap_seqs: list[str],
    lo: int,
) -> str:
    if cls == "ignore":
        return "ignore"
    if cls == "ambiguous":
        return "ambiguous"
    if cls == "hom_sub":
        both = len(starts) > 1
        if p1 or p2:
            return "hom_both_create" if both else "hom_create"
        return "hom_both_destroy" if both else "hom_destroy"
    if cls == "confounding":
        return "offset" if len(starts) > 1 else "confounding"
    if cls != "phased_group":
        return cls
    if len(starts) > 1:
        return "stagger"
    opp = _opposite_dyad(start, p1, p2, hap_seqs, lo)
    if opp is None:
        return "nc_opposite"
    return "confound_flank" if opp in CONFOUNDING_DYADS else "nc_opposite"


def unphased_cpg_starts(
    snps: list[tuple[int, str, str, str]], ref_seq: list[str], lo: int
) -> set[int]:
    """Possible CpG C-starts under some phase. Does not assign haplotypes."""
    starts: set[int] = set()
    ordered = sorted(snps, key=lambda x: x[0])
    for a, b in zip(ordered, ordered[1:]):
        pos_a, ref_a, alt_a, _ = a
        pos_b, ref_b, alt_b, _ = b
        if pos_b != pos_a + 1:
            continue
        if "C" in {ref_a, alt_a} and "G" in {ref_b, alt_b}:
            starts.add(pos_a)
    snp_pos = {pos0 for pos0, _, _, _ in snps}
    ref_cgs = find_cgs("".join(ref_seq), lo)
    starts |= {s for s in ref_cgs if s in snp_pos or s + 1 in snp_pos}
    return starts


def emit_row(
    sid: str,
    chrom: str,
    start: int,
    end: int,
    p1: bool | str,
    p2: bool | str,
    q: str,
    cls: str,
    flav: str,
    has_cpg: bool,
) -> dict:
    return {
        "scenario_id": sid,
        "chrom": chrom,
        "start": start,
        "end": end,
        "present_hap1": _flag(p1),
        "present_hap2": _flag(p2),
        "should_quantify": q,
        "expected_snp_class": cls,
        "flavour": flav,
        "has_cpg": "true" if has_cpg else "false",
        "record_type": "cpg" if has_cpg else "snp",
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-t", "--tsv", type=Path, required=True)
    p.add_argument("-g", "--fasta", type=Path, required=True)
    p.add_argument("-o", "--out", type=Path, required=True)
    args = p.parse_args()

    fa = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True)
    with args.tsv.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    groups: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        groups[group_id(r["scenario_id"], r["expected_snp_class"])].append(r)

    out: list[dict] = []
    for sid, members in groups.items():
        cls = members[0]["expected_snp_class"]
        if cls in PAIR_CLASSES and len(members) != 2:
            ids = [m["scenario_id"] for m in members]
            raise SystemExit(
                f"{sid}: expected 2 SNPs for {cls}, got {len(members)} ({ids})"
            )
        chrom = members[0]["chrom"]
        snps = [
            (int(m["pos"]) - 1, m["ref"].upper(), m["alt"].upper(), m["gt"])
            for m in members
        ]
        snp_pos = {pos0 for pos0, _, _, _ in snps}
        lo = min(snp_pos) - 1
        hi = max(snp_pos) + 3
        ref_seq = list(str(fa[chrom][lo:hi]))

        for pos0, ref, _, _ in snps:
            if ref_seq[pos0 - lo] != ref:
                raise SystemExit(f"{sid}: REF mismatch at {pos0 + 1}")

        if cls == "ambiguous":
            kept = unphased_cpg_starts(snps, ref_seq, lo)
            if not kept:
                pos0 = min(snp_pos)
                out.append(
                    emit_row(
                        sid, chrom, pos0, pos0 + 1, "NA", "NA", "no", cls,
                        "ambiguous", False,
                    )
                )
                continue
            for start in sorted(kept):
                out.append(
                    emit_row(
                        sid, chrom, start, start + 2, "NA", "NA", "no", cls,
                        "ambiguous", True,
                    )
                )
            continue

        hap_seqs: list[str] = []
        for hap in (1, 2):
            seq = ref_seq.copy()
            for pos0, ref, alt, gt in snps:
                seq[pos0 - lo] = hap_allele(ref, alt, gt, hap)
            hap_seqs.append("".join(seq))

        hap_cgs = [find_cgs(s, lo) for s in hap_seqs]
        candidates = find_cgs("".join(ref_seq), lo) | hap_cgs[0] | hap_cgs[1]
        kept = {s for s in candidates if s in snp_pos or s + 1 in snp_pos}

        if not kept:
            if cls != "ignore":
                raise SystemExit(f"{sid}: no CpG touches curated SNP(s)")
            pos0 = min(snp_pos)
            out.append(
                emit_row(
                    sid, chrom, pos0, pos0 + 1, False, False, "no", cls,
                    "ignore", False,
                )
            )
            continue

        starts = {s: [s in hap_cgs[0], s in hap_cgs[1]] for s in sorted(kept)}
        for start, (p1, p2) in starts.items():
            q = should_quantify(cls, start, p1, p2, starts, hap_seqs, lo)
            flav = flavour(cls, start, p1, p2, starts, hap_seqs, lo)
            out.append(
                emit_row(
                    sid, chrom, start, start + 2, p1, p2, q, cls, flav, True,
                )
            )

    out.sort(key=lambda r: (r["chrom"], r["start"]))
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(out)
    print(f"wrote {len(out)} rows -> {args.out}")


if __name__ == "__main__":
    main()