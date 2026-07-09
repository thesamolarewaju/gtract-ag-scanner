"""
app.py — FastAPI backend for the REPAG splice-acceptor scanner.

Endpoints
    GET  /           -> single-page HTML frontend
    GET  /health     -> liveness probe
    GET  /example    -> the validated PRMT5 exon-3 case
    POST /scan       -> scan a sequence or genomic region

Run:
    uvicorn app:app --reload --port 8000
"""
from __future__ import annotations
import os
from typing import Optional, Literal

from fastapi import FastAPI, HTTPException
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

import repag_scan

_HERE = os.path.dirname(os.path.abspath(__file__))
MAX_SEQ_LEN = 50_000          # cap sequence-input length
MAX_REGION_SPAN = 50_000      # cap genomic span

app = FastAPI(title="G-tract-AG scanner", version="1.1")

_static_dir = os.path.join(_HERE, "static")
if os.path.isdir(_static_dir):
    app.mount("/static", StaticFiles(directory=_static_dir), name="static")

PRMT5_SEQ = ("GTGAGTACCAGCTTTCTCCTCTGTCCCCACAG"          # padded intronic context
             "GGCACTTCCTCTTGGGTGGGGGAGTGCAGACT")


class ScanRequest(BaseModel):
    input_type: Literal["sequence", "region"]
    value: str = Field(..., description="nucleotide sequence, or chrom:start-end")
    strand: str = Field("+", description="'+' or '-' (region input)")
    maxent_threshold: float = Field(repag_scan.DEFAULT_MAXENT_THRESHOLD)
    min_run: int = Field(repag_scan.DEFAULT_MIN_RUN, ge=1, le=12)
    species: str = Field("human")


def _parse_region(value: str):
    """Parse 'chr14:22928126-22928211' (or with commas / .. ) -> (chrom,start,end)."""
    v = value.strip().replace(",", "").replace("..", "-")
    if ":" not in v or "-" not in v:
        raise ValueError("region must look like chr14:22928126-22928211")
    chrom, rng = v.split(":", 1)
    a, b = rng.split("-", 1)
    start, end = int(a), int(b)
    if end < start:
        start, end = end, start
    return chrom.strip(), start, end


@app.get("/health")
def health():
    return {"status": "ok", "maxent_ok": True,
            "prmt5_check": round(repag_scan.maxentscan3(
                "TCTTGGGTGGGGGAGTGCAGACT"), 2)}


@app.get("/example")
def example():
    return run_scan(ScanRequest(input_type="sequence", value=PRMT5_SEQ))


@app.post("/scan")
def scan(req: ScanRequest):
    return run_scan(req)


def run_scan(req: ScanRequest):
    try:
        if req.input_type == "sequence":
            seq = req.value.strip()
            if len(seq.replace("\n", "").replace(" ", "")) > MAX_SEQ_LEN:
                raise ValueError(f"sequence exceeds {MAX_SEQ_LEN} nt cap")
            hits = repag_scan.scan_sequence(
                seq, maxent_threshold=req.maxent_threshold, min_run=req.min_run)
            meta = {"input_type": "sequence", "length": len(
                repag_scan.re.sub(r"\s", "", seq))}
        else:
            chrom, start, end = _parse_region(req.value)
            if end - start > MAX_REGION_SPAN:
                raise ValueError(f"region span exceeds {MAX_REGION_SPAN} nt cap")
            hits = repag_scan.scan_region(
                chrom, start, end, strand=req.strand,
                maxent_threshold=req.maxent_threshold, min_run=req.min_run,
                species=req.species)
            meta = {"input_type": "region", "chrom": chrom, "start": start,
                    "end": end, "strand": req.strand}
            try:
                meta["genes"] = repag_scan.resolve_genes(
                    chrom, start, end, species=req.species)
            except Exception:
                meta["genes"] = []      # gene annotation is best-effort
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:                       # upstream / Ensembl failure
        raise HTTPException(status_code=502, detail=f"scan failed: {e}")

    rows = [h.as_dict() for h in hits]
    summary = repag_scan.summarize(hits)
    return {"meta": meta, "threshold": req.maxent_threshold,
            "min_run": req.min_run, "summary": summary, "hits": rows}


@app.get("/", response_class=HTMLResponse)
def index():
    path = os.path.join(_HERE, "templates", "index.html")
    with open(path, encoding="utf-8") as fh:
        return fh.read()
