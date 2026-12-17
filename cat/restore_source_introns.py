"""Re-open source introns that ``transMapPslToGenePred`` gap-filled.

``transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50`` closes
short target gaps to absorb alignment indels. It does not look at the source
annotation, so a real short intron (e.g. 79 bp in CHD3-2xx) whose mapped gap
is under the cap is fused into one exon. In human haplotypes that fuses ~5k
transcripts per genome, almost all with 75–80 bp introns.

A target gap is put back as an intron when:

* the query is contiguous across it (qGap == 0), so the mRNA has no bases there;
* the query position is an exon junction of the source transcript;
* the target gap is at least ``--min-intron`` bases (default 30), so a 1–20 bp
  indel that happens to sit on a junction stays filled.

Everything else in the genePred is unchanged. Split exons keep the original
frame on the 5' (transcription-order) part; the 3' part gets the frame shifted
by the coding bases before it.

Usage::

    python -m cat.restore_source_introns --src-psl ref.psl --mapped-psl tm.psl \
        --gp tm.gp [--out tm.fixed.gp]   # default: rewrite --gp in place
"""
from __future__ import annotations

import argparse
import logging
import os
import re
import tempfile
from collections import defaultdict

logger = logging.getLogger(__name__)

_SUFFIX = re.compile(r"-\d+$")


def _ints(field: str) -> list[int]:
    return [int(v) for v in field.strip(",").split(",") if v != ""]


def _psl_rows(path):
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 21 or not f[0].isdigit():
                continue
            yield f


def _junctions(f) -> tuple[list[tuple[int, int, int]], set[int]]:
    """Return ([(tGapStart, tGapEnd, q_fwd)], set(q_fwd junctions)) for a PSL row.

    Only gaps where the query is contiguous are reported. Query positions are
    converted to the forward mRNA strand so source and mapped rows compare
    regardless of whether the mapping flipped orientation.
    """
    strand = f[8]
    q_size = int(f[10])
    sizes = _ints(f[18])
    q_starts = _ints(f[19])
    t_starts = _ints(f[20])
    t_size = int(f[14])
    gaps = []
    qset = set()
    for i in range(len(sizes) - 1):
        q_end = q_starts[i] + sizes[i]
        if q_starts[i + 1] != q_end:
            continue
        t_end = t_starts[i] + sizes[i]
        t_next = t_starts[i + 1]
        if t_next <= t_end:
            continue
        q_fwd = q_size - q_end if strand.startswith("-") else q_end
        if len(strand) > 1 and strand[1] == "-":
            # Target-reverse blocks (two-character strand): flip to forward.
            a, b = t_size - t_next, t_size - t_end
        else:
            a, b = t_end, t_next
        gaps.append((a, b, q_fwd))
        qset.add(q_fwd)
    return gaps, qset


def load_source_junctions(src_psl: str) -> dict[str, set[int]]:
    out: dict[str, set[int]] = {}
    for f in _psl_rows(src_psl):
        _, qset = _junctions(f)
        out[f[9]] = qset
    return out


def load_mapped_gaps(mapped_psl: str, min_intron: int):
    """(name, chrom, tStart, tEnd) -> [(gapStart, gapEnd, q_fwd)] for candidate gaps."""
    out: dict[tuple, list] = {}
    for f in _psl_rows(mapped_psl):
        gaps, _ = _junctions(f)
        gaps = [g for g in gaps if g[1] - g[0] >= min_intron]
        if gaps:
            out[(f[9], f[13], int(f[15]), int(f[16]))] = gaps
    return out


def _split_exons(fields: list[str], gaps: list[tuple[int, int]]) -> list[str] | None:
    """Return a new genePredExt row with ``gaps`` cut out of exons, or None."""
    strand = fields[2]
    cds_s, cds_e = int(fields[5]), int(fields[6])
    starts = _ints(fields[8])
    ends = _ints(fields[9])
    has_ext = len(fields) >= 15
    frames = _ints(fields[14]) if has_ext else [-1] * len(starts)
    exons = [[s, e, fr] for s, e, fr in zip(starts, ends, frames)]
    changed = False
    for gs, ge in sorted(gaps):
        for k, (s, e, fr) in enumerate(exons):
            if s < gs and ge < e:
                left = [s, gs, fr]
                right = [ge, e, fr]
                if fr >= 0:
                    # Frame of the downstream (transcription-order) piece.
                    if strand == "+":
                        upstream, down = left, right
                    else:
                        upstream, down = right, left
                    cs = max(upstream[0], cds_s)
                    ce = min(upstream[1], cds_e)
                    coding = max(0, ce - cs)
                    if max(down[0], cds_s) < min(down[1], cds_e):
                        down[2] = (fr + coding) % 3 if coding else fr
                    else:
                        down[2] = -1
                    if coding == 0:
                        upstream[2] = -1
                exons[k : k + 1] = [left, right]
                changed = True
                break
    if not changed:
        return None
    out = list(fields)
    out[7] = str(len(exons))
    out[8] = ",".join(str(x[0]) for x in exons) + ","
    out[9] = ",".join(str(x[1]) for x in exons) + ","
    if has_ext:
        out[14] = ",".join(str(x[2]) for x in exons) + ","
    return out


def restore(src_psl: str, mapped_psl: str, gp: str, out: str | None, min_intron: int = 30) -> dict:
    src = load_source_junctions(src_psl)
    mapped = load_mapped_gaps(mapped_psl, min_intron)
    stats = defaultdict(int)
    dest = out or gp
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(os.path.abspath(dest)) or ".", suffix=".gp")
    with os.fdopen(fd, "w") as w, open(gp) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            stats["transcripts"] += 1
            name = f[0]
            key = (name, f[1], int(f[3]), int(f[4]))
            gaps = mapped.get(key)
            if not gaps:
                w.write(line)
                continue
            jset = src.get(name) or src.get(_SUFFIX.sub("", name)) or set()
            keep = [(a, b) for a, b, q in gaps if q in jset]
            new = _split_exons(f, keep) if keep else None
            if new is None:
                w.write(line)
                continue
            stats["transcripts_fixed"] += 1
            stats["introns_restored"] += int(new[7]) - int(f[7])
            w.write("\t".join(new) + "\n")
    os.replace(tmp, dest)
    logger.info(
        "restore_source_introns: %s transcripts, %s fixed, %s introns re-opened (min %s bp) -> %s",
        stats["transcripts"], stats["transcripts_fixed"], stats["introns_restored"], min_intron, dest,
    )
    return dict(stats)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--src-psl", required=True, help="Reference annotation as PSL (genePredToPsl).")
    ap.add_argument("--mapped-psl", required=True, help="transMap PSL the genePred was built from.")
    ap.add_argument("--gp", required=True, help="genePred from transMapPslToGenePred.")
    ap.add_argument("--out", default=None, help="Output genePred (default: rewrite --gp in place).")
    ap.add_argument("--min-intron", type=int, default=30)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
    restore(args.src_psl, args.mapped_psl, args.gp, args.out, args.min_intron)


if __name__ == "__main__":
    main()
