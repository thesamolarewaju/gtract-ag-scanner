"""
repag_scan.py — REPAG splice-acceptor scanner (core module)

Scans a nucleotide sequence (or a genomic region) for every AG dinucleotide,
extracts the 23-nt MaxEntScan 3'-splice-site frame around each, computes:
  * MaxEntScan score3  (Yeo & Burge 2004, vendored maxentpy)
  * RNAfold minimum-free-energy dG of the same 23-nt window (ViennaRNA)
  * a G-tract call (run of >= min_run G's within positions -3..-15)
and assigns a tiered spliceability verdict.

Frame convention (23 nt):
    index  0 ... 17 | 18 19 | 20 21 22
    role   18 intronic | A  G  | 3 exonic
    pos    -18..-3    | -2 -1 | +1 +2 +3
So the exon first base is +1 (index 20); the AG dinucleotide is at indices
18-19. The G-tract window -3..-15 maps to frame indices 5..17 (frame[5:18]).

No dependency on the Claude Science host: genomic sequence is fetched directly
from the Ensembl REST API.
"""
from __future__ import annotations
import os, re, sys
from dataclasses import dataclass, asdict
from typing import Optional

# --- vendored MaxEntScan -----------------------------------------------------
_HERE = os.path.dirname(os.path.abspath(__file__))
_MAXENT_DIR = os.path.join(_HERE, "maxent_model")
if _MAXENT_DIR not in sys.path:
    sys.path.insert(0, _MAXENT_DIR)
import maxent as _maxent  # noqa: E402

_M3 = _maxent.load_matrix3()

# --- ViennaRNA ---------------------------------------------------------------
import RNA  # noqa: E402

# --- constants ---------------------------------------------------------------
FRAME_LEN = 23
AG_A_IDX = 18            # frame index of the A in AG
GTRACT_LO, GTRACT_HI = 5, 18   # frame[5:18] == positions -3..-15
DEFAULT_MIN_RUN = 3     # "G>3" == run of >=3 consecutive G
DEFAULT_MAXENT_THRESHOLD = 3.0
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def frame_index_to_position(idx: int) -> int:
    """Map a frame index (0..22) to splice position (+1 = exon first base).

    Exon bases (idx >= 20): idx - 19  -> idx20=+1, idx21=+2, idx22=+3
    Intron bases (idx < 20): idx - 20 -> idx19=-1(G), idx18=-2(A), idx17=-3 ... idx5=-15
    """
    return idx - 19 if idx >= 20 else idx - 20


def maxentscan3(frame: str) -> float:
    return float(_maxent.score3(frame, matrix=_M3))


def rnafold_dg(frame: str) -> float:
    return float(RNA.fold_compound(frame.upper().replace("T", "U")).mfe()[1])


@dataclass
class AGHit:
    seq_index: int              # 0-based index of the A within the scanned seq
    genomic_pos: Optional[int]  # genomic coordinate of the A (region scans only)
    strand: Optional[str]
    frame_23nt: str
    is_AG_acceptor: bool
    maxentscan_score3: float
    rnafold_dG_kcalmol: float
    gtract_len: int
    gtract_5p_pos: Optional[int]   # most-upstream (most negative) position of run
    gtract_3p_pos: Optional[int]
    n_gtract_runs: int
    is_REPAG: bool
    spliceability: str          # tier label
    spliceability_reason: str

    def as_dict(self):
        return asdict(self)


def _call_gtract(frame: str, min_run: int):
    """Return (len_of_longest_run, 5p_pos, 3p_pos, n_runs) within -3..-15."""
    window = frame[GTRACT_LO:GTRACT_HI]           # frame indices 5..17
    runs = [m for m in re.finditer(r"G{%d,}" % min_run, window)]
    if not runs:
        return 0, None, None, 0
    longest = max(runs, key=lambda m: m.end() - m.start())
    a = GTRACT_LO + longest.start()               # frame index of run start (5')
    b = GTRACT_LO + longest.end() - 1             # frame index of run end (3')
    p5 = frame_index_to_position(a)               # more negative (upstream)
    p3 = frame_index_to_position(b)
    return (longest.end() - longest.start()), p5, p3, len(runs)


def _classify(is_ag: bool, is_repag: bool, maxent: float, threshold: float):
    """Tiered spliceability verdict.

    Order matters: a G-tract acceptor that also scores strongly is still a
    strong site; a G-tract acceptor that scores weakly is the REPAG case the
    naive MaxEnt-only rule would wrongly discard.
    """
    if not is_ag:
        return "not-an-AG-acceptor", "no AG dinucleotide at the acceptor position"
    if maxent >= threshold:
        if is_repag:
            return ("spliceable: canonical + G-tract",
                    f"MaxEntScan {maxent:.2f} >= {threshold:g} and a G-tract is present (REPAG)")
        return ("spliceable: canonical-strong",
                f"MaxEntScan {maxent:.2f} >= {threshold:g}")
    if is_repag:
        return ("spliceable: REPAG-candidate",
                f"G-tract present though MaxEntScan {maxent:.2f} < {threshold:g}; "
                f"G-tract acceptors score low by the canonical model (cf. PRMT5)")
    if maxent >= 0:
        return ("weak / uncertain",
                f"MaxEntScan {maxent:.2f} in [0,{threshold:g}) and no G-tract")
    return ("unlikely",
            f"MaxEntScan {maxent:.2f} < 0 and no G-tract")


def scan_sequence(seq: str,
                  maxent_threshold: float = DEFAULT_MAXENT_THRESHOLD,
                  min_run: int = DEFAULT_MIN_RUN,
                  genomic_start: Optional[int] = None,
                  strand: Optional[str] = None):
    """Scan a plain nucleotide sequence for every AG and score each 23-nt frame.

    If genomic_start is given, seq[0] is assumed to map to that genomic
    coordinate on the given strand, and genomic_pos is filled for each hit.
    """
    seq = re.sub(r"\s", "", seq.upper()).replace("U", "T")
    if not re.fullmatch(r"[ACGTN]*", seq):
        raise ValueError("sequence contains non-nucleotide characters")
    hits = []
    for i in range(len(seq) - 1):
        if seq[i] == "A" and seq[i + 1] == "G":
            fs, fe = i - AG_A_IDX, i - AG_A_IDX + FRAME_LEN
            if fs < 0 or fe > len(seq):
                continue                      # not enough flank for a 23-nt frame
            frame = seq[fs:fe]
            if "N" in frame:
                continue
            is_ag = frame[18:20] == "AG"
            me = maxentscan3(frame)
            dg = rnafold_dg(frame)
            glen, p5, p3, nruns = _call_gtract(frame, min_run)
            is_repag = bool(is_ag and glen >= min_run)
            tier, reason = _classify(is_ag, is_repag, me, maxent_threshold)
            gpos = None
            if genomic_start is not None:
                gpos = (genomic_start + i if strand != "-"
                        else genomic_start - i)
            hits.append(AGHit(i, gpos, strand, frame, is_ag, round(me, 4),
                              round(dg, 2), glen, p5, p3, nruns, is_repag,
                              tier, reason))
    return hits


def _fetch_ensembl_region(chrom: str, start: int, end: int, strand: str,
                          species: str = "human", pad: int = 22):
    """Fetch a genomic region (transcript-oriented) from Ensembl REST.

    Returns (sequence, seq0_genomic_coord, ret_strand). Pads by `pad` on both
    genomic ends so AGs at the requested boundaries still have a full 23-nt frame.
    """
    import requests
    chrom = chrom.replace("chr", "")
    s = strand.strip()
    strand_num = "-1" if s in ("-", "-1", "minus") else "1"
    g_lo, g_hi = start - pad, end + pad
    region = f"{chrom}:{g_lo}..{g_hi}:{strand_num}"
    url = f"https://rest.ensembl.org/sequence/region/{species}/{region}"
    r = requests.get(url, headers={"Content-Type": "text/plain"}, timeout=30)
    r.raise_for_status()
    seq = r.text.strip()
    # seq[0] genomic coordinate in transcript orientation:
    #   + strand : g_lo ; - strand : g_hi (sequence is reverse-complemented)
    seq0 = g_lo if strand_num == "1" else g_hi
    ret_strand = "+" if strand_num == "1" else "-"
    return seq, seq0, ret_strand


def resolve_genes(chrom: str, start: int, end: int, species: str = "human"):
    """Return genes overlapping a genomic region via Ensembl REST overlap.

    Each entry: {gene_id, name, biotype, strand, description, ensembl_url}.
    Returns [] on no overlap; raises on network/HTTP failure (caller may ignore).
    """
    import requests
    c = chrom.replace("chr", "")
    url = (f"https://rest.ensembl.org/overlap/region/{species}/"
           f"{c}:{start}-{end}?feature=gene")
    r = requests.get(url, headers={"Content-Type": "application/json"},
                     timeout=30)
    r.raise_for_status()
    out = []
    # species path segment for the browser link: "human" -> "Homo_sapiens"
    sp_url = {"human": "Homo_sapiens"}.get(species, species.capitalize())
    for g in r.json():
        gid = g.get("gene_id") or g.get("id")
        if not gid:
            continue
        out.append({
            "gene_id": gid,
            "name": g.get("external_name") or g.get("name") or gid,
            "biotype": g.get("biotype"),
            "strand": "+" if g.get("strand", 1) == 1 else "-",
            "description": (g.get("description") or "").split(" [")[0],
            "ensembl_url": (f"https://www.ensembl.org/{sp_url}/Gene/Summary?"
                            f"g={gid}"),
        })
    return out


def scan_region(chrom: str, start: int, end: int, strand: str = "+",
                maxent_threshold: float = DEFAULT_MAXENT_THRESHOLD,
                min_run: int = DEFAULT_MIN_RUN, species: str = "human"):
    """Fetch a genomic region from Ensembl and scan it for REPAG acceptors."""
    seq, seq0, ret_strand = _fetch_ensembl_region(chrom, start, end, strand,
                                                  species=species)
    return scan_sequence(seq, maxent_threshold=maxent_threshold, min_run=min_run,
                         genomic_start=seq0, strand=ret_strand)


def summarize(hits):
    """Return summary counts across a list of AGHit."""
    return {
        "n_ag": len(hits),
        "n_repag": sum(h.is_REPAG for h in hits),
        "n_spliceable": sum(h.spliceability.startswith("spliceable") for h in hits),
    }


if __name__ == "__main__":
    # self-test against the validated PRMT5 exon-3 frame
    prmt5 = "TCTTGGGTGGGGGAGTGCAGACT"
    hits = scan_sequence(prmt5)
    acc = [h for h in hits if h.seq_index == 18]   # canonical acceptor AG
    assert acc, "PRMT5 acceptor AG not found"
    h = acc[0]
    print("PRMT5 exon 3 self-test")
    print(f"  frame        : {h.frame_23nt}")
    print(f"  MaxEntScan   : {h.maxentscan_score3:.2f}  (expect -6.01)")
    print(f"  RNAfold dG   : {h.rnafold_dG_kcalmol:.2f}  (expect -1.00)")
    print(f"  G-tract len  : {h.gtract_len}  span {h.gtract_5p_pos}..{h.gtract_3p_pos}")
    print(f"  is_REPAG     : {h.is_REPAG}  (expect True)")
    print(f"  spliceability: {h.spliceability}")
    assert abs(h.maxentscan_score3 - (-6.01)) < 0.05
    assert abs(h.rnafold_dG_kcalmol - (-1.00)) < 0.05
    assert h.is_REPAG
    print("  PASS")
