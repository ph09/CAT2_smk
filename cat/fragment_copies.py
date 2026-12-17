"""Drop fragmentary extra copies of a source transcript.

Copy selection keeps several loci per source transcript (CNV / multi-locus).
transMap_pairwise also feeds the unfiltered GP, so a 1-exon, 100 bp piece of
a 22-exon transcript can be kept as an "extra copy" next to the full model.
In human haplotypes that is ~600 transcripts per genome, mostly lncRNA.

A copy is dropped only when **all** hold:

* the same source transcript has another kept copy (any locus) whose mRNA is
  at least ``full_ratio`` of the reference mRNA length;
* this copy's mRNA is below ``frag_ratio`` of the reference mRNA length;
* this copy is not de novo (augPB / StringTie / novel) — those have no source;
* it lies inside a longer kept copy of the same transcript (same strand), **or**
  it is non-coding or single-exon. A multi-exon coding partial copy at its own
  locus (AMY2B, NBPF, NAIP segmental duplications) is kept as a possible
  partial duplicate.

A transcript's only copy is never dropped, however short.
"""
from __future__ import annotations

import logging
from collections import defaultdict

logger = logging.getLogger(__name__)

_DENOVO_MODES = {"augPB", "strg", "augCGP"}


def load_ref_mrna_lengths(ref_gp: str | None) -> dict[str, int]:
    out: dict[str, int] = {}
    if not ref_gp:
        return out
    try:
        with open(ref_gp) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 10:
                    continue
                st = [int(x) for x in f[8].strip(",").split(",") if x]
                en = [int(x) for x in f[9].strip(",").split(",") if x]
                n = sum(b - a for a, b in zip(st, en))
                out[f[0]] = n
                out.setdefault(f[0].split(".")[0], n)
    except OSError:
        return {}
    return out


def _mrna_len(tx_obj) -> int:
    ivs = getattr(tx_obj, "exon_intervals", None)
    if ivs:
        return sum(iv.stop - iv.start for iv in ivs)
    return int(getattr(tx_obj, "length", 0) or 0)


def _overlaps(a, b) -> bool:
    return (a.chromosome == b.chromosome and a.strand == b.strand
            and a.start < b.stop and b.start < a.stop)


def _source_id(attrs: dict) -> str:
    v = str(attrs.get("source_transcript") or "").strip()
    return "" if v in {"", "N/A", "NA", "None", "nan", "."} else v


def drop_fragment_copies(final_consensus, tx_dict, ref_lengths: dict[str, int],
                         frag_ratio: float = 0.5, full_ratio: float = 0.8):
    """Return ``(kept, n_dropped)``. ``final_consensus`` is ``[(tx_name, attrs)]``."""
    if not ref_lengths or frag_ratio <= 0:
        return list(final_consensus), 0
    ratio: dict[int, float] = {}
    by_src: dict[str, list[int]] = defaultdict(list)
    for i, (tx, attrs) in enumerate(final_consensus):
        if str(attrs.get("alignment_mode") or "") in _DENOVO_MODES:
            continue
        if str(attrs.get("transcript_class") or "").startswith("putative_novel"):
            continue
        src = _source_id(attrs)
        tx_obj = tx_dict.get(tx)
        if not src or tx_obj is None:
            continue
        ref_len = ref_lengths.get(src) or ref_lengths.get(src.split(".")[0])
        if not ref_len:
            continue
        ratio[i] = _mrna_len(tx_obj) / ref_len
        by_src[src].append(i)
    drop = set()
    for src, idx in by_src.items():
        if len(idx) < 2 or max(ratio[i] for i in idx) < full_ratio:
            continue
        for i in idx:
            if ratio[i] >= frag_ratio:
                continue
            t = tx_dict[final_consensus[i][0]]
            inside = any(
                j != i and ratio[j] > ratio[i] and _overlaps(t, tx_dict[final_consensus[j][0]])
                for j in idx
            )
            n_exons = len(getattr(t, "exon_intervals", ()) or ())
            coding = getattr(t, "cds_size", 0) > 0
            if inside or not coding or n_exons <= 1:
                drop.add(i)
    kept = [x for i, x in enumerate(final_consensus) if i not in drop]
    if drop:
        logger.info(
            "  dropped %s fragmentary extra copies (< %.0f%% of reference mRNA while a "
            "≥ %.0f%% copy of the same transcript is kept)",
            len(drop), frag_ratio * 100, full_ratio * 100,
        )
    return kept, len(drop)


def _true(v) -> bool:
    return str(v).strip().lower() in {"true", "1", "yes"}


def collapse_same_locus_copies(final_consensus, tx_dict, ref_lengths: dict[str, int]):
    """Keep one model per source transcript per locus.

    Copy selection groups by (transcript, mode, chromosome), so the transMap,
    transMap_pairwise and txTM picks for one transcript at one locus are all
    kept as separate transcripts (~5k per human haplotype, usually with
    different exon chains). Overlapping same-strand copies of one source
    transcript are collapsed to the copy that is, in order:

    1. coding with ``proper_orf`` True (coding transcripts only);
    2. closest in mRNA length to the reference transcript;
    3. highest ``transcript_score``.

    Rule 2 picked the copy most similar to the reference mRNA in 98.6% of
    2,213 differing clusters on HG00097 hap1 (transcript_score: 54%).
    De novo models are left alone. Returns ``(kept, n_dropped)``.
    """
    by_key: dict[tuple, list[int]] = defaultdict(list)
    for i, (tx, attrs) in enumerate(final_consensus):
        if str(attrs.get("alignment_mode") or "") in _DENOVO_MODES:
            continue
        if str(attrs.get("transcript_class") or "").startswith("putative_novel"):
            continue
        src = _source_id(attrs)
        t = tx_dict.get(tx)
        if not src or t is None:
            continue
        by_key[(src, t.chromosome, t.strand)].append(i)
    drop = set()
    for (src, _, _), idx in by_key.items():
        if len(idx) < 2:
            continue
        ref_len = ref_lengths.get(src) or ref_lengths.get(src.split(".")[0]) or 0
        idx.sort(key=lambda i: tx_dict[final_consensus[i][0]].start)
        clusters, cur, end = [], [idx[0]], tx_dict[final_consensus[idx[0]][0]].stop
        for i in idx[1:]:
            t = tx_dict[final_consensus[i][0]]
            if t.start < end:
                cur.append(i)
                end = max(end, t.stop)
            else:
                clusters.append(cur)
                cur, end = [i], t.stop
        clusters.append(cur)
        for cl in clusters:
            if len(cl) < 2:
                continue

            def key(i):
                tx, attrs = final_consensus[i]
                t = tx_dict[tx]
                coding = getattr(t, "cds_size", 0) > 0
                orf_ok = (not coding) or _true(attrs.get("proper_orf"))
                try:
                    score = float(attrs.get("transcript_score") or 0)
                except (TypeError, ValueError):
                    score = 0.0
                return (orf_ok, -abs(_mrna_len(t) - ref_len) if ref_len else 0, score, -i)

            best = max(cl, key=key)
            drop.update(i for i in cl if i != best)
    kept = [x for i, x in enumerate(final_consensus) if i not in drop]
    if drop:
        logger.info("  collapsed %s same-locus duplicate copies of one source transcript", len(drop))
    return kept, len(drop)

