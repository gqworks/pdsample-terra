"""GBA1-PD Browser lookup for Gauchian and VEP GBA1 SNVs.

Source: Parlar et al. Mov Disord. 2023 (GBA1-PD Browser). Used as triage
annotation and a score bump on GBA1 alleles matched by c. HGVS.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import pandas as pd

from .callsets import gba_c_dot
from .config import PROJECT_ROOT, resolve
from .scoring import assign_tier

ANNOTATION_COLUMNS = (
    "gba1_pd_class",
    "gba1_gd_acmg",
    "gba1_pd_variant_name",
    "gba1_pd_rsid",
    "gba1_pd_matched_cdna",
)

CLASS_REASON = {
    "severe": "gba1_pd_severe",
    "mild": "gba1_pd_mild",
    "risk": "gba1_pd_risk",
}

_AA1_TO_3 = {
    "A": "Ala",
    "C": "Cys",
    "D": "Asp",
    "E": "Glu",
    "F": "Phe",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "K": "Lys",
    "L": "Leu",
    "M": "Met",
    "N": "Asn",
    "P": "Pro",
    "Q": "Gln",
    "R": "Arg",
    "S": "Ser",
    "T": "Thr",
    "V": "Val",
    "W": "Trp",
    "Y": "Tyr",
    "*": "Ter",
}
_GAUCHIAN_PROTEIN_TOKEN = re.compile(r"^([A-Z\*])(\d+)([A-Z\*])$")


def is_gauchian_protein_token(text: object) -> bool:
    """True for Gauchian short protein codes such as ``L483P`` (not ``RecNciI``)."""
    token = str(text or "").strip().rstrip("/")
    return bool(_GAUCHIAN_PROTEIN_TOKEN.fullmatch(token))


def is_gauchian_named_recombinant(text: object) -> bool:
    """True for Gauchian gene↔GBAP1 recombinant labels such as ``RecNciI`` / ``RecTL``."""
    token = str(text or "").strip().rstrip("/")
    if not token or is_gauchian_protein_token(token):
        return False
    return token.upper().startswith("REC")


def resolve_gauchian_protein_token(token: str, browser: pd.DataFrame) -> tuple[str, str] | None:
    """Map a Gauchian ``GBAP1_like`` / haplotype token to browser ``(cdna, protein)``."""
    token = str(token or "").strip().rstrip("/")
    match = _GAUCHIAN_PROTEIN_TOKEN.fullmatch(token)
    if match is None or browser.empty:
        return None
    ref1, pos, alt1 = match.groups()
    ref3 = _AA1_TO_3.get(ref1)
    alt3 = _AA1_TO_3.get(alt1)
    if not ref3 or not alt3:
        return None
    needle = f"({ref3}{pos}{alt3})"
    proteins = browser.get("protein", pd.Series("", index=browser.index)).astype(str)
    hits = browser[proteins.str.contains(re.escape(needle), regex=True, na=False)]
    if hits.empty:
        return None
    row = hits.iloc[0]
    hgvsc = str(row.get("cdna") or "").strip()
    if not hgvsc:
        return None
    protein = str(row.get("protein") or "").strip()
    if protein.startswith("p.(") and protein.endswith(")"):
        hgvsp = f"p.{protein[3:-1]}"
    else:
        hgvsp = protein
        paren = re.search(r"\((p\.[^)]+)\)", protein)
        if paren:
            hgvsp = paren.group(1)
    return hgvsc, hgvsp


def default_browser_path(cfg: dict | None = None) -> Path | None:
    """Resolve the shipped browser TSV from config or the repo default."""
    cfg = cfg or {}
    env = (os.environ.get("GBA1_PD_BROWSER") or "").strip()
    if env:
        path = Path(env)
        if path.is_file():
            return path
    configured = (
        (cfg.get("inputs") or {}).get("gba1_pd_browser")
        or (cfg.get("paths") or {}).get("gba1_pd_browser")
    )
    candidates: list[Path] = []
    if configured:
        raw = Path(str(configured))
        if raw.is_absolute():
            candidates.append(raw)
        else:
            root = Path(str(cfg.get("_root") or PROJECT_ROOT))
            candidates.extend([root / raw, resolve(raw), Path.cwd() / raw])
    candidates.append(PROJECT_ROOT / "resources" / "gba1" / "gba1_pd_browser.tsv")
    for path in candidates:
        if path.is_file():
            return path
    return None


def load_browser(path: str | Path | None) -> pd.DataFrame:
    """Load and index the cleaned browser table by normalized c. HGVS."""
    if path is None:
        return pd.DataFrame()
    path = Path(path)
    if not path.is_file():
        return pd.DataFrame()
    table = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if table.empty or "cdna" not in table.columns:
        return pd.DataFrame()
    table = table.copy()
    table["cdna_key"] = table["cdna"].map(gba_c_dot)
    table = table[table["cdna_key"].astype(bool)]
    table["pd_class"] = (
        table.get("pd_class", pd.Series("", index=table.index))
        .astype(str)
        .str.strip()
        .str.lower()
    )
    return table.drop_duplicates(subset=["cdna_key"], keep="first")


def annotate_gauchian(df: pd.DataFrame, browser: pd.DataFrame | None) -> pd.DataFrame:
    """Left-join browser fields onto GBA1 SNVs (Gauchian and VEP) matched by c. HGVS."""
    df = df.copy()
    for column in ANNOTATION_COLUMNS:
        if column not in df.columns:
            df[column] = pd.NA
    if df.empty or browser is None or browser.empty:
        return df
    if "gene" not in df.columns:
        return df
    gene = df["gene"].astype(str).str.upper()
    hit = df["hit_source"].fillna("").astype(str) if "hit_source" in df.columns else pd.Series("", index=df.index)
    targets = gene.eq("GBA1") & hit.isin(["gauchian", "gba1_paralog", "small_variant", ""])
    if not targets.any():
        return df
    hgvsc = df["hgvsc"] if "hgvsc" in df.columns else pd.Series("", index=df.index)
    keys = hgvsc.map(gba_c_dot)
    lookup = browser.set_index("cdna_key", drop=False)
    for idx in df.index[targets]:
        key = keys.at[idx]
        if not key or key not in lookup.index:
            continue
        row = lookup.loc[key]
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]
        df.at[idx, "gba1_pd_class"] = str(row.get("pd_class") or "") or pd.NA
        df.at[idx, "gba1_gd_acmg"] = str(row.get("gd_acmg") or "") or pd.NA
        df.at[idx, "gba1_pd_variant_name"] = str(row.get("variant_name") or "") or pd.NA
        df.at[idx, "gba1_pd_rsid"] = str(row.get("rsid") or "") or pd.NA
        df.at[idx, "gba1_pd_matched_cdna"] = str(row.get("cdna") or key) or pd.NA
    return df


def apply_evidence(df: pd.DataFrame, scfg: dict) -> pd.DataFrame:
    """Add configured score bumps for GBA1 rows with a browser PD class."""
    if df.empty or "evidence_score" not in df.columns:
        return df
    if "gba1_pd_class" not in df.columns:
        return df
    df = df.copy()
    points = scfg.get("points") or {}
    gene = df["gene"].astype(str).str.upper() if "gene" in df.columns else pd.Series("", index=df.index)
    classes = df["gba1_pd_class"].fillna("").astype(str).str.strip().str.lower()
    reasons = df["evidence_reasons"].fillna("").astype(str)
    for pd_class, reason in CLASS_REASON.items():
        pts = int(points.get(reason) or 0)
        if not pts:
            continue
        mask = gene.eq("GBA1") & classes.eq(pd_class) & ~reasons.str.contains(reason, regex=False)
        if not mask.any():
            continue
        df.loc[mask, "evidence_score"] = df.loc[mask, "evidence_score"] + pts
        df.loc[mask, "evidence_reasons"] = (reasons.loc[mask] + f";{reason}").str.strip(";")
        reasons = df["evidence_reasons"].fillna("").astype(str)
    if "tiers" in scfg:
        df["tier"] = assign_tier(df["evidence_score"], scfg["tiers"])
    return df


def annotate_and_score(
    df: pd.DataFrame,
    cfg: dict | None = None,
    *,
    browser_path: str | Path | None = None,
) -> pd.DataFrame:
    """Resolve the browser table, annotate GBA1 rows, and apply score bumps."""
    cfg = cfg or {}
    path = Path(browser_path) if browser_path else default_browser_path(cfg)
    browser = load_browser(path)
    scored = annotate_gauchian(df, browser)
    return apply_evidence(scored, cfg.get("scoring") or {})
