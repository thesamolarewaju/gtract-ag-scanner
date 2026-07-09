---
title: REPAG Splice-Acceptor Scanner
emoji: 🧬
colorFrom: blue
colorTo: red
sdk: docker
app_port: 7860
pinned: false
license: mit
---

# REPAG splice-acceptor scanner

A small web platform that scans a nucleotide sequence or a genomic region for
**3′ splice acceptors (AG)**, extracts the 23-nt MaxEntScan frame around each,
computes **MaxEntScan** and **RNAfold ΔG**, calls the **G-tract**, and assigns a
tiered **spliceability** verdict — flagging **REPAG** sites (AG acceptors with an
upstream G-tract) that a naive MaxEntScan-only rule would wrongly discard.

REPAG = an AG acceptor carrying a run of ≥3 G's in the −3..−15 window, where a
canonical acceptor would have its polypyrimidine tract (as in *PRMT5* exon 3).

---

## What it computes, per AG

| Field | Meaning |
|---|---|
| `frame_23nt` | 23-nt MaxEntScan 3′SS frame: 18 intronic + **AG** + 3 exonic |
| `maxentscan_score3` | MaxEntScan 3′SS score, bits (Yeo & Burge 2004) |
| `rnafold_dG_kcalmol` | Minimum-free-energy ΔG of the 23-nt window (ViennaRNA) |
| `gtract_len`, `gtract_5p_pos`, `gtract_3p_pos` | Longest G-run in −3..−15 and its span |
| `is_REPAG` | AG **and** a G-tract (≥ `min_run`) present |
| `spliceability` | tiered verdict (below) |

### Spliceability tiers

The verdict deliberately does **not** reduce to "MaxEnt > cutoff", because real
G-tract acceptors score low — even negative — by the canonical model (*PRMT5*
exon 3 scores −6.01). Tiers:

| Tier | Rule |
|---|---|
| `spliceable: canonical-strong` | MaxEnt ≥ threshold, no G-tract |
| `spliceable: canonical + G-tract` | MaxEnt ≥ threshold **and** G-tract (REPAG) |
| `spliceable: REPAG-candidate` | G-tract present though MaxEnt < threshold |
| `weak / uncertain` | 0 ≤ MaxEnt < threshold, no G-tract |
| `unlikely` | MaxEnt < 0, no G-tract |
| `not-an-AG-acceptor` | no AG at the acceptor position |

Threshold (default **3.0**) and minimum G-run (default **3**) are adjustable in
the UI and per request.

---

## Install & run

```bash
# from the repag_scanner/ directory
pip install -r requirements.txt      # fastapi, uvicorn, viennarna, requests
uvicorn app:app --port 8000
# open http://127.0.0.1:8000
```

MaxEntScan is **vendored** in `maxent_model/` (no separate install). ViennaRNA
provides the `RNA` Python module (`pip install viennarna`).

The frontend has a one-click **PRMT5 example** and a threshold slider. Genomic
region input queries the Ensembl REST API (GRCh38) for the reference sequence.

---

## API

### `POST /scan`

```jsonc
// sequence input
{ "input_type": "sequence",
  "value": "GTGAGT...GCAGACT",
  "maxent_threshold": 3.0,
  "min_run": 3 }

// genomic region input (GRCh38 via Ensembl REST)
{ "input_type": "region",
  "value": "chr14:22928126-22928211",
  "strand": "-",
  "maxent_threshold": 3.0,
  "min_run": 3 }
```

Response:

```jsonc
{ "meta": {...}, "threshold": 3.0, "min_run": 3,
  "summary": { "n_ag": 9, "n_repag": 2, "n_spliceable": 2 },
  "hits": [ { "frame_23nt": "...", "maxentscan_score3": -6.01,
              "rnafold_dG_kcalmol": -1.0, "is_REPAG": true,
              "spliceability": "spliceable: REPAG-candidate", ... } ] }
```

Example:

```bash
curl -s http://127.0.0.1:8000/scan \
  -H 'Content-Type: application/json' \
  -d '{"input_type":"region","value":"chr14:22928126-22928211","strand":"-"}' | python -m json.tool
```

### Other routes

- `GET /` — single-page frontend
- `GET /health` — liveness probe (returns the PRMT5 MaxEnt check)
- `GET /example` — the validated PRMT5 exon-3 result

---

## Programmatic use (no server)

```python
import repag_scan
hits = repag_scan.scan_sequence("GTGAGT...GCAGACT")          # local
hits = repag_scan.scan_region("chr14", 22928126, 22928211, strand="-")  # Ensembl
for h in hits:
    print(h.frame_23nt, h.maxentscan_score3, h.is_REPAG, h.spliceability)
```

`python repag_scan.py` runs a self-test against the PRMT5 frame
(MaxEnt −6.01, ΔG −1.00, G-tract −12..−8, REPAG).

---

## Validation

- MaxEntScan reproduces the three Yeo & Burge `score3` reference values exactly
  (2.89, 8.19, −0.08).
- The core reproduces the analysis pipeline on 299 catalog frames with **0.0**
  maximum error on MaxEntScan and ΔG and **0** REPAG-flag mismatches.
- `scan_region` on the *PRMT5* exon-3 coordinates recovers the canonical
  acceptor exactly (MaxEnt −6.01, ΔG −1.00, G-tract −12..−8).

## Caveats

- MaxEntScan is trained on canonical pyrimidine-rich acceptors and is **not
  calibrated for G-tract acceptors**; read REPAG scores as relative, not as a
  canonical-strength estimate. This is exactly why the verdict is tiered.
- RNAfold uses only the local 23-nt window — not full intron/exon context or
  co-transcriptional folding.
- Region scans depend on the Ensembl REST API being reachable; the reference is
  GRCh38.
- The scanner reports every AG with a full 23-nt frame; it does not itself know
  which AGs are annotated acceptors.

## Files

```
repag_scanner/
  app.py               FastAPI backend (/scan, /health, /example, /)
  repag_scan.py        core scanner (scan_sequence, scan_region, tiering)
  maxent_model/        vendored MaxEntScan (maxent.py + score matrices)
  templates/index.html single-page frontend (no external CDN)
  requirements.txt
  README.md
```
