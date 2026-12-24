import os
from pathlib import Path

CANDS = ["FSHB", "IL10", "LIF", "PDLIM5", "EFEMP1", "BMP6", "FES", "TGFB1", "PARP1", "SDCCAG8", "ERP29", "UBE2L6"]
CONTROLS = ("FSHB", "IL10")
CAND_OIDS = {
    "FSHB": "OID30233", "IL10": "OID20431", "LIF": "OID20824", "PDLIM5": "OID31063",
    "EFEMP1": "OID20414", "BMP6": "OID20111", "FES": "OID21207", "TGFB1": "OID20621",
    "PARP1": "OID20500", "SDCCAG8": "OID31423", "ERP29": "OID30578", "UBE2L6": "OID30321",
}

PKG = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("HG_DATA_DIR", str(PKG / "data")))
ANALYSIS_ROOT = Path(os.environ.get("HG_ANALYSIS_ROOT", str(PKG / "analysis")))
OUT_DIR = ANALYSIS_ROOT / "out"
SUSIE_DIR = ANALYSIS_ROOT / "susie"

R12_RELEASE = Path(os.environ["HG_FINNGEN_R12_RELEASE"]) if os.environ.get("HG_FINNGEN_R12_RELEASE") else None
R12_URL_BASE = os.environ.get("HG_FINNGEN_R12_URL", "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/")
R13_RELEASE = Path(os.environ["HG_FINNGEN_R13_RELEASE"]) if os.environ.get("HG_FINNGEN_R13_RELEASE") else None
R13_URL_BASE = os.environ.get("HG_FINNGEN_R13_URL", "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/")
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
