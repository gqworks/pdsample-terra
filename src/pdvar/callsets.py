"""Ingest one sample's ExpansionHunter, Gauchian, and mtDNA outputs.

STR size flags require a citation plus a floor: ``pathogenic_min_repeats``
for ``str_expanded``, and ``intermediate_min_repeats`` for the second-tier
``str_intermediate`` tag (alleles below the pathogenic floor).
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import pandas as pd

# Fractional distance from the benign-range roof toward pathogenic_min used to
# raise STRchive intermediate floors for triage (see ``triage_intermediate_min``).
INTERMEDIATE_TRIAGE_GAP_FRACTION = 0.25


def triage_intermediate_min(
    strchive_intermediate_min: int,
    pathogenic_min: int,
    *,
    fraction: float = INTERMEDIATE_TRIAGE_GAP_FRACTION,
) -> int:
    """Raise a STRchive intermediate floor by distance from the benign roof.

    Benign roof ``R`` is ``strchive_intermediate_min - 1`` (STRchive intermediate
    bands abut the normal/benign range). The triage floor is one fixed fraction
    of the gap ``(pathogenic_min - R)`` above that roof, never below the STRchive
    minimum and never at/above the pathogenic floor:

    ``min(pathogenic_min - 1, max(strchive_min, ceil(R + fraction * (pathogenic_min - R))))``

    Near-reference STRchive bands (e.g. ATXN10 33–850, RFC1 11–200, NOP56 15–649)
    rise substantially; classical gray zones stay at or near STRchive.
    """
    strchive_min = int(strchive_intermediate_min)
    path_min = int(pathogenic_min)
    if path_min <= 1:
        return strchive_min
    benign_roof = strchive_min - 1
    raised = int(math.ceil(benign_roof + float(fraction) * (path_min - benign_roof)))
    return min(path_min - 1, max(strchive_min, raised))

from .normalize import derive_zygosity, normalize_clinvar
from .vcf_stream import chrom_bare, iter_vcf, read_samples

# Gauchian 1.0.2 ``other_variants`` entries look like ``c.681T>G(p.Asn227Lys)``.
_OTHER_VARIANT = re.compile(r"(c\.[^(,\s]+)(?:\((p\.[^)]+)\))?")
_GBA1_LOCUS_POS = 155235000

MODULES = {
    "expansionhunter": {
        "not_assessed": "STR not assessed",
        "carrier": "STR carrier",
        "absent": "no STR",
    },
    "gauchian": {
        "not_assessed": "GBA1 not assessed",
        "carrier": "GBA1 carrier",
        "absent": "no GBA1 variant",
    },
    "gba1_paralog": {
        "not_assessed": "GBA1 paralog hotspots not assessed",
        "carrier": "GBA1 paralog hotspot carrier",
        "absent": "no GBA1 paralog hotspot",
    },
    "mtdna": {
        "not_assessed": "mtDNA not assessed",
        "carrier": "mtDNA carrier",
        "absent": "no mtDNA variant",
    },
}

VARIANT_COLUMNS = [
    "sample_id", "family_id", "chrom", "pos", "end", "ref", "alt", "variant_id",
    "gene", "consequence", "genotype", "zygosity", "gq", "allele_balance", "depth",
    "cohort_af", "gnomad_af", "gnomad_popmax_af", "gnomad_af_het", "cadd", "revel",
    "sift", "sift_pred", "polyphen", "polyphen_pred", "eigen",
    "muttaster", "muttaster_pred", "fathmm", "fathmm_pred",
    "clinvar", "clinvar_class", "variant_class", "hit_source", "heteroplasmy",
    "mitomap_status", "mitomap_clinical_info", "mitomap_gb_freq", "apogee2_class", "apogee2_score", "mitotip_score", "mitotip_quartile",
    "mlc_score", "mitimpact_hgvs", "repeat_count", "str_locus", "str_expanded", "str_intermediate",
    "str_citation", "str_n_expanded_alleles", "str_motif", "str_motif_pathogenic", "str_moi",
    "str_repcn", "str_repeat_ci", "copy_number",
    "dosage_mechanism", "dosage_event", "scored_dosage",
]


def empty_variant_table() -> pd.DataFrame:
    return pd.DataFrame(columns=VARIANT_COLUMNS)


def _blank_row(**values: object) -> dict:
    row = {column: pd.NA for column in VARIANT_COLUMNS}
    row.update(values)
    return row


def _float_or_none(value: object) -> float | None:
    if value is None or value is True or value in {"", "."}:
        return None
    try:
        return float(str(value).split(",")[0])
    except ValueError:
        return None


def _rep_counts(value: object) -> list[float]:
    if value is None or value is True or value in {"", "."}:
        return []
    counts = []
    for part in str(value).replace("|", "/").split("/"):
        try:
            counts.append(float(part))
        except ValueError:
            continue
    return counts


def _carrier_gt(gt: str) -> bool:
    alleles = [part for part in gt.replace("|", "/").split("/") if part not in {"", "."}]
    return any(part not in {"0"} for part in alleles)


DEFAULT_STR_AR = ("RFC1", "CSTB", "FXN")
DEFAULT_STR_XL = ("FMR1", "AR")
DEFAULT_STR_MOTIFS = {"RFC1": ("AAGGG",)}


def str_moi_for(locus: str, cfg: dict | None = None) -> str:
    """AD / AR / XL for an ExpansionHunter locus id."""
    cfg = cfg or {}
    meta = (cfg.get("str_loci") or {}).get(locus) or {}
    tagged = str(meta.get("moi") or "").strip().upper()
    if tagged in {"AD", "AR", "XL"}:
        return tagged
    ar = {str(item).upper() for item in (cfg.get("str_ar_loci") or DEFAULT_STR_AR)}
    xl = {str(item).upper() for item in (cfg.get("str_xl_loci") or DEFAULT_STR_XL)}
    key = str(locus or "").upper()
    if key in ar:
        return "AR"
    if key in xl:
        return "XL"
    return "AD"


def _pathogenic_motifs(locus: str, cfg: dict) -> set[str]:
    meta = (cfg.get("str_loci") or {}).get(locus) or {}
    raw = meta.get("pathogenic_motif") or meta.get("pathogenic_motifs")
    if raw:
        values = raw if isinstance(raw, (list, tuple, set)) else [raw]
        return {str(item).strip().upper() for item in values if str(item).strip()}
    table = cfg.get("str_pathogenic_motifs") or DEFAULT_STR_MOTIFS
    values = table.get(locus) or table.get(str(locus).upper()) or ()
    if isinstance(values, str):
        values = [values]
    return {str(item).strip().upper() for item in values if str(item).strip()}


def _normalize_motif(value: object) -> str:
    text = str(value or "").strip().upper()
    if not text or text in {".", "NAN", "NONE", "TRUE"}:
        return ""
    text = text.split(",")[0].split(";")[0].strip()
    text = text.replace("(", "").replace(")", "").replace("*", "").replace("+", "")
    return text


def _observed_motif(info: dict, fmt: dict, alt: str) -> str:
    """Best-effort observed / catalog motif. Standard EH 5 VCFs often only have INFO/RU."""
    for source in (fmt.get("RU"), fmt.get("MOTIF"), info.get("RU"), info.get("MOTIF")):
        motif = _normalize_motif(source)
        if motif:
            return motif
    alt_text = str(alt or "")
    if alt_text.startswith("<") or alt_text in {".", ""}:
        return ""
    return _normalize_motif(alt_text)


def _motif_is_pathogenic(motif: str, expected: set[str]) -> object:
    if not expected:
        return pd.NA
    if not motif:
        return pd.NA
    compact = motif.replace(" ", "")
    for item in expected:
        if compact == item or item in compact or compact in item:
            return True
    return False


def _expanded(locus: str, counts: list[float], cfg: dict) -> tuple[object, object, str, object]:
    """Return ``(str_expanded, str_intermediate, citation, n_pathogenic_alleles)``.

    Pathogenic wins: an allele set that meets ``pathogenic_min_repeats`` is
    ``str_expanded`` only. ``str_intermediate`` is true when any allele meets
    ``intermediate_min_repeats`` and none meet the pathogenic floor. Both
    floors require a non-empty ``citation``.
    """
    meta = (cfg.get("str_loci") or {}).get(locus) or {}
    path_cut = meta.get("pathogenic_min_repeats")
    inter_cut = meta.get("intermediate_min_repeats")
    citation = meta.get("citation")
    if not citation or not counts:
        return pd.NA, pd.NA, "", pd.NA
    n_path = sum(1 for value in counts if path_cut is not None and value >= float(path_cut))
    n_inter = sum(1 for value in counts if inter_cut is not None and value >= float(inter_cut))
    if path_cut is None and inter_cut is None:
        return pd.NA, pd.NA, "", pd.NA
    expanded: object = bool(n_path > 0) if path_cut is not None else pd.NA
    if inter_cut is None:
        intermediate: object = pd.NA
    elif path_cut is not None and n_path > 0:
        intermediate = False
    else:
        intermediate = bool(n_inter > 0)
    cite = str(citation) if (path_cut is not None or inter_cut is not None) else ""
    n_hit: object = int(n_path) if path_cut is not None else pd.NA
    return expanded, intermediate, cite, n_hit


def _format_str_count(value: float) -> str:
    """Render a repeat count for ``<STRn>`` alleles (prefer integer when exact)."""
    if float(value).is_integer():
        return str(int(value))
    return str(value)


def _str_alt_from_counts(counts: list[float], record_alt: str) -> str:
    """Both-allele ExpansionHunter ALT, e.g. ``<STR8>,<STR90>`` from REPCN.

    Falls back to the full VCF ALT string when repeat counts are unavailable
    (no longer truncating to the first ``,``-separated allele).
    """
    if counts:
        return ",".join(f"<STR{_format_str_count(value)}>" for value in counts)
    text = str(record_alt or "").strip()
    if text and text not in {".", ""}:
        return text
    return "<STR>"


def _str_field(fmt: dict, *names: str) -> str:
    """First non-empty FORMAT field among ``names`` (e.g. REPCN / REPCI)."""
    for name in names:
        value = fmt.get(name)
        text = str(value or "").strip()
        if text and text.lower() not in {".", "nan", "none", "true"}:
            return text
    return ""


def _locus_id(info: dict, record_id: str, cfg: dict) -> str:
    """Prefer VARID when it is a configured locus; skip auxiliary tracts (FXN_A, BEAN1_TAAAA)."""
    loci = cfg.get("str_loci") or {}
    varid = str(info.get("VARID") or "").strip()
    repid = str(info.get("REPID") or "").strip()
    rec_id = str(record_id or "").strip()
    if varid and varid in loci:
        return varid
    if varid and varid not in {".", ""} and varid != repid and varid not in loci:
        return ""
    if repid and repid not in {".", ""}:
        return repid
    if rec_id and rec_id not in {".", ""}:
        return rec_id
    return "STR"


def _gene_for_locus(locus: str, cfg: dict) -> str:
    meta = (cfg.get("str_loci") or {}).get(locus) or {}
    return str(meta.get("gene") or locus or "STR")


def _assessment_rows(
    module: str,
    universe: list[str],
    carriers: set[str],
    seen: set[str],
    configured: bool,
) -> list[dict]:
    meta = MODULES[module]
    rows = []
    for sample in universe:
        if not configured:
            status, detail = "not_assessed", meta["not_assessed"]
        elif sample not in seen:
            status, detail = "not_assessed", meta["not_assessed"]
        elif sample in carriers:
            status, detail = "carrier", meta["carrier"]
        else:
            status, detail = "no_variant", meta["absent"]
        rows.append({"sample_id": sample, "module": module, "callset_status": detail, "state": status})
    return rows


def _prefix(samples: dict[str, dict], prefix: str | None) -> dict[str, dict]:
    if not prefix:
        return samples
    return {sample: fmt for sample, fmt in samples.items() if str(sample).startswith(prefix)}


def parse_expansionhunter(path: str | Path, cfg: dict | None = None, sample_prefix: str | None = None) -> tuple[pd.DataFrame, set[str], set[str]]:
    """Return variant rows, header samples, and carrier samples."""
    cfg = cfg or {}
    path = Path(path)
    header = [sample for sample in read_samples(path) if not sample_prefix or sample.startswith(sample_prefix)]
    rows: list[dict] = []
    carriers: set[str] = set()
    for record in iter_vcf(path):
        info = record["info"]
        locus = _locus_id(info, record["id"], cfg)
        if not locus:
            continue
        gene = _gene_for_locus(locus, cfg)
        ref_repeats = _float_or_none(info.get("REF"))
        expected_motifs = _pathogenic_motifs(locus, cfg)
        moi = str_moi_for(locus, cfg)
        for sample, fmt in _prefix(record["samples"], sample_prefix).items():
            gt = str(fmt.get("GT") or "./.")
            counts = _rep_counts(fmt.get("REPCN") or info.get("REPCN"))
            if not _carrier_gt(gt):
                continue
            carriers.add(str(sample))
            expanded, intermediate, citation, n_hit = _expanded(locus, counts, cfg)
            repeat_count = max(counts) if counts else pd.NA
            alt = _str_alt_from_counts(counts, record["alt"])
            repcn = _str_field(fmt, "REPCN") or ("/".join(_format_str_count(v) for v in counts) if counts else "")
            # REPCI is ExpansionHunter's per-allele repeat-count CI (e.g. 8-8/71-119).
            repeat_ci = _str_field(fmt, "REPCI")
            motif = _observed_motif(info, fmt, alt)
            chrom = chrom_bare(record["chrom"])
            rows.append(
                _blank_row(
                    sample_id=str(sample),
                    family_id=str(sample),
                    chrom=chrom,
                    pos=record["pos"],
                    end=_float_or_none(info.get("END")) or record["pos"],
                    ref=record["ref"],
                    alt=alt,
                    variant_id=f"{chrom}-{record['pos']}-{record['ref']}-{alt}-{locus}",
                    gene=gene,
                    consequence="short_tandem_repeat_variant",
                    genotype=gt,
                    gq=_float_or_none(fmt.get("GQ")),
                    depth=_float_or_none(fmt.get("DP")),
                    clinvar="",
                    clinvar_class="none",
                    variant_class="STR",
                    hit_source="expansionhunter",
                    repeat_count=repeat_count if repeat_count is not pd.NA else (ref_repeats if ref_repeats is not None else pd.NA),
                    str_locus=locus,
                    str_expanded=expanded,
                    str_intermediate=intermediate,
                    str_citation=citation,
                    str_n_expanded_alleles=n_hit if n_hit is not pd.NA else pd.NA,
                    str_motif=motif or pd.NA,
                    str_motif_pathogenic=_motif_is_pathogenic(motif, expected_motifs),
                    str_moi=moi,
                    str_repcn=repcn or pd.NA,
                    str_repeat_ci=repeat_ci or pd.NA,
                    scored_dosage=False,
                )
            )
    table = pd.DataFrame(rows) if rows else empty_variant_table()
    if not table.empty:
        table = derive_zygosity(table)
    return table, set(header), carriers


def _column(df: pd.DataFrame, names: list[str]) -> pd.Series | None:
    lookup = {str(column).lower(): column for column in df.columns}
    for name in names:
        if name.lower() in lookup:
            return df[lookup[name.lower()]]
    return None


def _as_bool(value: object) -> bool:
    text = str(value).strip().lower()
    return text in {"1", "true", "yes", "y", "pathogenic", "p", "p/lp", "likely_pathogenic", "likely pathogenic"}


def _empty_gauchian_text(value: object) -> bool:
    text = str(value or "").strip().lower()
    return text in {"", "nan", "none", ".", "false", "0"}


def _normalize_gauchian_payload(payload: object, path: Path) -> list[dict]:
    """Accept list rows, a flat sample object, or native ``{sample_id: metrics}`` JSON."""
    if isinstance(payload, list):
        rows = []
        for item in payload:
            if isinstance(item, dict):
                rows.append(item)
            else:
                raise ValueError(f"{path} list entries must be objects")
        return rows
    if not isinstance(payload, dict):
        raise ValueError(f"{path} is not a Gauchian JSON object or list")
    if isinstance(payload.get("samples"), list):
        return [item for item in payload["samples"] if isinstance(item, dict)]
    # Native Gauchian 1.0.2: {"SAMPLE": {"deletion_CN": 2, "other_variants": "...", ...}}
    flat_keys = {"sample_id", "sample", "gba_copy_number", "deletion_cn", "copy_number", "other_variants"}
    lowered = {str(key).lower() for key in payload}
    if payload and all(isinstance(value, dict) for value in payload.values()) and not (lowered & flat_keys):
        rows = []
        for sample_id, metrics in payload.items():
            if not isinstance(metrics, dict):
                continue
            row = dict(metrics)
            row.setdefault("sample_id", sample_id)
            rows.append(row)
        return rows
    return [payload]


def read_gauchian_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix.lower() == ".json":
        with path.open(encoding="utf-8") as handle:
            payload = json.load(handle)
        rows = _normalize_gauchian_payload(payload, path)
        return pd.DataFrame(rows) if rows else pd.DataFrame()
    from .io import read_table

    return read_table(path)


def gba_c_dot(value: object) -> str:
    """Normalize HGVS c. notation for GBA1 dedup (``ENST...:c.681T>G`` / ``c.681T>G(p.*)``)."""
    text = str(value or "").strip()
    if "c." not in text:
        return ""
    body = text.split("c.", 1)[1]
    body = body.split("(", 1)[0].split(" ", 1)[0].strip()
    return f"c.{body}" if body else ""


def _gauchian_protein_tokens(rec_text: str, raw_row: dict) -> list[str]:
    """Collect short protein alleles from ``GBAP1_like`` and haplotype JSON."""
    from .gba1_pd import is_gauchian_protein_token

    tokens: list[str] = []

    def add(value: object) -> None:
        text = str(value or "").strip().rstrip("/")
        if is_gauchian_protein_token(text) and text not in tokens:
            tokens.append(text)

    if rec_text:
        add(rec_text)
    haplotypes = raw_row.get("haplotypes")
    if isinstance(haplotypes, dict):
        for key in ("variants_allele1", "variants_allele2"):
            alleles = haplotypes.get(key)
            if isinstance(alleles, list):
                for allele in alleles:
                    add(allele)
    return tokens


def parse_other_variants(text: object) -> list[tuple[str, str]]:
    """Split Gauchian ``other_variants`` into ``(hgvsc, hgvsp)`` pairs."""
    if _empty_gauchian_text(text):
        return []
    out: list[tuple[str, str]] = []
    for chunk in str(text).split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        match = _OTHER_VARIANT.fullmatch(chunk) or _OTHER_VARIANT.search(chunk)
        if not match:
            continue
        hgvsc = match.group(1).strip()
        hgvsp = (match.group(2) or "").strip()
        if hgvsc:
            out.append((hgvsc, hgvsp))
    return out


def _consequence_from_protein(hgvsp: str) -> str:
    text = (hgvsp or "").lower()
    if "ter" in text or "*" in text:
        return "stop_gained"
    if "fs" in text:
        return "frameshift_variant"
    if text.startswith("p."):
        return "missense_variant"
    return "sequence_variant"


def _variant_raw_depth_ab(raw_counts: object, hgvsc: str, hgvsp: str) -> tuple[float | None, float | None]:
    """Gauchian ``variant_raw_count`` values are ``alt,ref`` supporting counts."""
    if not isinstance(raw_counts, dict):
        return None, None
    keys = [f"{hgvsc}({hgvsp})" if hgvsp else hgvsc, hgvsc]
    for key in keys:
        value = raw_counts.get(key)
        if value is None:
            continue
        parts = str(value).split(",")
        if len(parts) < 2:
            continue
        try:
            alt = float(parts[0])
            ref = float(parts[1])
        except ValueError:
            continue
        depth = alt + ref
        if depth <= 0:
            continue
        return depth, alt / depth
    return None, None


def drop_redundant_gauchian_snvs(df: pd.DataFrame) -> pd.DataFrame:
    """Prefer VEP/small-variant GBA1 alleles when Gauchian/paralog report the same c. HGVS.

    Copy GBA1-PD Browser class (and related annotation) onto the surviving VEP
    row so a ClinVar-benign risk allele such as E365K is not lost with the
    Gauchian duplicate. Also drops ``gba1_paralog`` rows that duplicate
    ``gauchian`` catalog SNVs (prefer Gauchian).
    """
    if df.empty or "hit_source" not in df.columns or "gene" not in df.columns:
        return df
    gene = df["gene"].astype(str).str.upper()
    hit = df["hit_source"].fillna("").astype(str)
    event = df["dosage_event"].fillna("").astype(str) if "dosage_event" in df.columns else pd.Series("", index=df.index)
    hgvsc = df["hgvsc"] if "hgvsc" in df.columns else pd.Series("", index=df.index)
    small = gene.eq("GBA1") & hit.eq("small_variant")
    specialty = gene.eq("GBA1") & (
        (hit.eq("gauchian") & event.eq("other_variant")) | hit.eq("gba1_paralog")
    )
    drop = pd.Series(False, index=df.index)
    copy_cols = [
        col
        for col in (
            "gba1_pd_class",
            "gba1_gd_acmg",
            "gba1_pd_variant_name",
            "gba1_pd_rsid",
            "gba1_pd_matched_cdna",
        )
        if col in df.columns
    ]
    if small.any() and specialty.any():
        seen = {gba_c_dot(value) for value in hgvsc[small] if gba_c_dot(value)}
        if seen:
            drop = drop | (specialty & hgvsc.map(lambda value: gba_c_dot(value) in seen))
    # Prefer Gauchian over paralog force-call for the same c. HGVS.
    gauchian_keys = {
        gba_c_dot(value)
        for value in hgvsc[gene.eq("GBA1") & hit.eq("gauchian") & event.eq("other_variant")]
        if gba_c_dot(value)
    }
    if gauchian_keys:
        drop = drop | (
            gene.eq("GBA1")
            & hit.eq("gba1_paralog")
            & hgvsc.map(lambda value: gba_c_dot(value) in gauchian_keys)
        )
    if not drop.any():
        return df
    if copy_cols and small.any():
        by_key: dict[str, dict] = {}
        for idx in df.index[drop & specialty]:
            key = gba_c_dot(hgvsc.at[idx] if "hgvsc" in df.columns else "")
            if not key:
                continue
            by_key[key] = {col: df.at[idx, col] for col in copy_cols}
        for idx in df.index[small]:
            key = gba_c_dot(hgvsc.at[idx])
            src = by_key.get(key)
            if not src:
                continue
            for col, value in src.items():
                current = df.at[idx, col]
                if current is None or (isinstance(current, float) and pd.isna(current)) or str(current).strip() in {"", "nan", "<NA>"}:
                    df.at[idx, col] = value
    return df.loc[~drop].reset_index(drop=True)


def parse_gba1_paralog(
    path: str | Path,
    sample_prefix: str | None = None,
    default_sample: str | None = None,
) -> tuple[pd.DataFrame, set[str], set[str]]:
    """Ingest paralog-aware GBA1 hotspot VCF (``PDVAR_GBA1_PARALOG`` carriers only)."""
    path = Path(path)
    header = [sample for sample in read_samples(path) if not sample_prefix or sample.startswith(sample_prefix)]
    if not header and default_sample:
        header = [default_sample]
    rows: list[dict] = []
    carriers: set[str] = set()
    seen: set[str] = set(header)
    for record in iter_vcf(path):
        info = record["info"]
        if not info.get("PDVAR_GBA1_PARALOG"):
            continue
        samples = record.get("samples") or {}
        if not samples and default_sample:
            samples = {default_sample: {"GT": "0/1"}}
        for sample, fmt in samples.items():
            sample = str(sample)
            if sample_prefix and not sample.startswith(sample_prefix):
                continue
            seen.add(sample)
            gt = str(fmt.get("GT") or "./.")
            if not _carrier_gt(gt):
                continue
            hgvsc = str(info.get("HGVSC") or "").strip()
            hgvsp = str(info.get("HGVSP") or "").strip()
            token = str(info.get("TOKEN") or "").strip()
            if not hgvsc and token:
                hgvsc = token
            chrom = chrom_bare(record["chrom"])
            alt = record["alt"].split(",")[0]
            depth = _float_or_none(fmt.get("DP"))
            ad = str(fmt.get("AD") or "")
            allele_balance = None
            if "," in ad:
                try:
                    ad_ref, ad_alt = [float(part) for part in ad.split(",")[:2]]
                    total = ad_ref + ad_alt
                    if total > 0:
                        allele_balance = ad_alt / total
                        if depth is None:
                            depth = total
                except ValueError:
                    allele_balance = None
            consequence = _consequence_from_protein(hgvsp) if hgvsp else "missense_variant"
            carriers.add(sample)
            rows.append(
                _blank_row(
                    sample_id=sample,
                    family_id=sample,
                    chrom=chrom,
                    pos=record["pos"],
                    end=record["pos"],
                    ref=record["ref"],
                    alt=alt,
                    variant_id=f"GBA1-paralog-{hgvsc or token or record['pos']}-{sample}",
                    gene="GBA1",
                    consequence=consequence,
                    hgvsc=hgvsc or pd.NA,
                    hgvsp=hgvsp or pd.NA,
                    genotype=gt if "/" in gt or "|" in gt else "0/1",
                    zygosity="hom" if gt.replace("|", "/") in {"1/1", "1|1"} else "het",
                    depth=depth if depth is not None else pd.NA,
                    allele_balance=allele_balance if allele_balance is not None else pd.NA,
                    clinvar="Pathogenic",
                    clinvar_class="P/LP",
                    variant_class="SNV",
                    hit_source="gba1_paralog",
                    dosage_mechanism="paralog_hotspot",
                    dosage_event="paralog_hotspot",
                    scored_dosage=False,
                )
            )
    table = pd.DataFrame(rows) if rows else empty_variant_table()
    if not table.empty:
        table = derive_zygosity(table)
    return table, seen, carriers


def parse_gauchian(
    path: str | Path,
    sample_prefix: str | None = None,
    default_sample: str | None = None,
    *,
    gba1_pd_browser: str | Path | None = None,
    cfg: dict | None = None,
) -> tuple[pd.DataFrame, set[str], set[str]]:
    """Map Gauchian CN loss, recombinants, and catalog ``other_variants`` into GBA1 rows.

    Copy number 0 / explicit deletion becomes homozygous ``transcript_ablation``.
    A recombinant allele stays ``structural_variant`` unless the file itself marks
    it pathogenic. Pathogenic SNVs in ``other_variants`` (Gauchian 1.0.2) become
    missense/null rows with ``hit_source=gauchian`` so they are not missed when
    HaplotypeCaller fails in the GBAP1 homology region.
    """
    raw = read_gauchian_table(path)
    if raw.empty:
        return empty_variant_table(), set(), set()
    samples = _column(raw, ["sample_id", "sample", "Sample"])
    if samples is None:
        if default_sample is None:
            raise ValueError(f"{path} has no sample_id column")
        samples = pd.Series([default_sample] * len(raw))
    copy_number = _column(raw, ["gba_copy_number", "copy_number", "cn", "gba_cn", "deletion_CN", "deletion_cn"])
    recombinant = _column(
        raw,
        [
            "recombinant_allele",
            "recombinant",
            "call",
            "variant",
            "GBAP1_like_variant_exon9_11",
            "gbap1_like_variant_exon9_11",
        ],
    )
    deletion = _column(raw, ["deletion", "deletion_breakpoint", "is_deletion"])
    pathogenic = _column(raw, ["pathogenic", "classification", "clinical_significance"])
    other_variants = _column(raw, ["other_variants", "Other_variants"])
    raw_counts_col = _column(raw, ["variant_raw_count", "variant_raw_counts"])
    from .gba1_pd import default_browser_path, load_browser, resolve_gauchian_protein_token

    browser_path = gba1_pd_browser
    if browser_path is None:
        browser_path = default_browser_path(cfg)
    browser = load_browser(browser_path)
    rows = []
    seen: set[str] = set()
    carriers: set[str] = set()
    for index in range(len(raw)):
        sample = str(samples.iloc[index])
        if sample_prefix and not sample.startswith(sample_prefix):
            continue
        seen.add(sample)
        cn = _float_or_none(copy_number.iloc[index]) if copy_number is not None else None
        rec = "" if recombinant is None else str(recombinant.iloc[index] or "")
        dele = "" if deletion is None else str(deletion.iloc[index] or "")
        path_flag = False if pathogenic is None else _as_bool(pathogenic.iloc[index])
        rec_text = rec.strip()
        if _empty_gauchian_text(rec_text):
            rec_text = ""
        deletion_text = dele.strip()
        explicit_deletion = bool(deletion_text) and not _empty_gauchian_text(deletion_text)
        copy_loss = cn is not None and cn < 2
        if "del" in rec_text.lower():
            explicit_deletion = True
        other_text = "" if other_variants is None else other_variants.iloc[index]
        parsed_other = parse_other_variants(other_text)
        raw_counts = raw_counts_col.iloc[index] if raw_counts_col is not None else None
        raw_row = raw.iloc[index].to_dict() if hasattr(raw.iloc[index], "to_dict") else {}
        protein_tokens = _gauchian_protein_tokens(rec_text, raw_row)
        resolved_protein: list[tuple[str, str]] = []
        seen_cdna: set[str] = set()
        for token in protein_tokens:
            pair = resolve_gauchian_protein_token(token, browser)
            if pair is None:
                continue
            hgvsc, hgvsp = pair
            key = gba_c_dot(hgvsc)
            if key and key not in seen_cdna:
                seen_cdna.add(key)
                resolved_protein.append((hgvsc, hgvsp))
        unresolved_protein = bool(protein_tokens) and not resolved_protein
        structural = explicit_deletion or copy_loss or (
            bool(rec_text) and (not protein_tokens or unresolved_protein)
        ) or (path_flag and not protein_tokens and not resolved_protein)
        if not structural and not parsed_other and not resolved_protein:
            continue
        carriers.add(sample)
        if structural:
            if explicit_deletion or (cn is not None and cn == 0) or (copy_loss and not rec_text):
                consequence = "transcript_ablation"
                mechanism = "lof"
                event = "deletion"
                scored = True
                variant_class = "SV"
                alt = "<DEL>"
            else:
                consequence = "structural_variant"
                mechanism = "recombinant"
                event = "recombinant"
                scored = False
                variant_class = "SV"
                alt = rec_text or "<RECOMBINANT>"
            zyg = "hom" if cn == 0 else "het"
            genotype = "1/1" if zyg == "hom" else "0/1"
            clinvar_class = "P/LP" if path_flag else "none"
            from .gba1_pd import is_gauchian_named_recombinant

            # Named Rec* alleles (RecNciI, RecTL, …) are severe PD-risk recombinants;
            # seed gba1_pd_class so inheritance/scoring treat them like browser severe.
            named_rec = event == "recombinant" and is_gauchian_named_recombinant(alt)
            row = _blank_row(
                sample_id=sample,
                family_id=sample,
                chrom="1",
                pos=_GBA1_LOCUS_POS,
                end=_GBA1_LOCUS_POS,
                ref="N",
                alt=alt,
                variant_id=f"1-{_GBA1_LOCUS_POS}-N-{alt}-{sample}",
                gene="GBA1",
                consequence=consequence,
                genotype=genotype,
                zygosity=zyg,
                clinvar="" if not path_flag else "Pathogenic",
                clinvar_class=clinvar_class,
                variant_class=variant_class,
                hit_source="gauchian",
                copy_number=cn if cn is not None else pd.NA,
                dosage_mechanism=mechanism,
                dosage_event=event,
                scored_dosage=scored,
            )
            if named_rec:
                row["gba1_pd_class"] = "severe"
                row["gba1_pd_variant_name"] = str(alt).strip().rstrip("/")
            rows.append(row)
        catalog_variants = list(parsed_other)
        for hgvsc, hgvsp in resolved_protein:
            if gba_c_dot(hgvsc) not in {gba_c_dot(c) for c, _ in catalog_variants}:
                catalog_variants.append((hgvsc, hgvsp))
        for offset, (hgvsc, hgvsp) in enumerate(catalog_variants):
            depth, allele_balance = _variant_raw_depth_ab(raw_counts, hgvsc, hgvsp)
            consequence = _consequence_from_protein(hgvsp)
            # Gauchian catalogs pathogenic GBA1 alleles; mark P/LP so scoring/ranking keep them.
            rows.append(
                _blank_row(
                    sample_id=sample,
                    family_id=sample,
                    chrom="1",
                    pos=_GBA1_LOCUS_POS + 1 + offset,
                    end=_GBA1_LOCUS_POS + 1 + offset,
                    ref="N",
                    alt=hgvsc,
                    variant_id=f"GBA1-{hgvsc}-{sample}",
                    gene="GBA1",
                    consequence=consequence,
                    hgvsc=hgvsc,
                    hgvsp=hgvsp,
                    genotype="0/1",
                    zygosity="het",
                    depth=depth if depth is not None else pd.NA,
                    allele_balance=allele_balance if allele_balance is not None else pd.NA,
                    clinvar="Pathogenic",
                    clinvar_class="P/LP",
                    variant_class="SNV",
                    hit_source="gauchian",
                    copy_number=cn if cn is not None else pd.NA,
                    dosage_mechanism="other_variant",
                    dosage_event="other_variant",
                    scored_dosage=False,
                )
            )
    table = pd.DataFrame(rows) if rows else empty_variant_table()
    if not table.empty:
        table = derive_zygosity(table)
    return table, seen, carriers


_BLANK_ANNOT = {"", ".", "na", "nan", "none"}


def _has_mitomap_entry(value: object) -> bool:
    """True when MitImpact wrote a MITOMAP disease GenBank frequency."""
    return str(value or "").strip().lower() not in _BLANK_ANNOT


def _mtdna_rules(cfg: dict | None) -> dict:
    block = (cfg or {}).get("mtdna") or {}
    return {
        "min_heteroplasmy": float(block.get("min_heteroplasmy", 0.01)),
        "require_mitomap_entry": bool(block.get("require_mitomap_entry", True)),
    }


def parse_mtdna(
    path: str | Path,
    sample_prefix: str | None = None,
    cfg: dict | None = None,
) -> tuple[pd.DataFrame, set[str], set[str]]:
    path = Path(path)
    rules = _mtdna_rules(cfg)
    header = [sample for sample in read_samples(path) if not sample_prefix or sample.startswith(sample_prefix)]
    rows: list[dict] = []
    carriers: set[str] = set()
    for record in iter_vcf(path):
        info = record["info"]
        gene = str(
            info.get("MI_gene")
            or info.get("GENE")
            or info.get("SYMBOL")
            or info.get("gene")
            or "MT"
        )
        clinvar = str(info.get("MI_ClinVar_CLNSIG") or "")
        gnomad_hom = _float_or_none(info.get("MI_gnomAD_AF_hom"))
        gnomad_het = _float_or_none(info.get("MI_gnomAD_AF_het"))
        apogee_score = _float_or_none(info.get("MI_APOGEE2_score"))
        mitotip_score = _float_or_none(info.get("MI_MitoTIP"))
        mlc_score = _float_or_none(info.get("MI_MLC_score"))
        mitomap_gb = str(info.get("MI_MITOMAP_GB_freq") or "").strip()
        if rules["require_mitomap_entry"] and not _has_mitomap_entry(mitomap_gb):
            continue
        for sample, fmt in _prefix(record["samples"], sample_prefix).items():
            gt = str(fmt.get("GT") or "./.")
            heteroplasmy = _float_or_none(fmt.get("AF") or info.get("AF"))
            if heteroplasmy is None or heteroplasmy < rules["min_heteroplasmy"]:
                continue
            carriers.add(str(sample))
            alt = record["alt"].split(",")[0]
            chrom = chrom_bare(record["chrom"])
            rows.append(
                _blank_row(
                    sample_id=str(sample),
                    family_id=str(sample),
                    chrom=chrom,
                    pos=record["pos"],
                    end=record["pos"],
                    ref=record["ref"],
                    alt=alt,
                    variant_id=f"{chrom}-{record['pos']}-{record['ref']}-{alt}",
                    gene=gene,
                    consequence="mitochondrial_variant",
                    genotype=gt if _carrier_gt(gt) else "0/1",
                    gq=_float_or_none(fmt.get("GQ")),
                    depth=_float_or_none(fmt.get("DP")),
                    gnomad_af=gnomad_hom if gnomad_hom is not None else pd.NA,
                    gnomad_af_het=gnomad_het if gnomad_het is not None else pd.NA,
                    clinvar=clinvar,
                    clinvar_class="none",
                    variant_class="MT",
                    hit_source="mtdna",
                    heteroplasmy=heteroplasmy if heteroplasmy is not None else pd.NA,
                    mitomap_status=str(info.get("MI_MITOMAP_status") or ""),
                    mitomap_clinical_info=str(info.get("MI_MITOMAP_clinical") or "").replace("_", " "),
                    mitomap_gb_freq=mitomap_gb,
                    mlc_score=mlc_score if mlc_score is not None else pd.NA,
                    apogee2_class=str(info.get("MI_APOGEE2") or ""),
                    apogee2_score=apogee_score if apogee_score is not None else pd.NA,
                    mitotip_score=mitotip_score if mitotip_score is not None else pd.NA,
                    mitotip_quartile=str(info.get("MI_MitoTIP_quartile") or ""),
                    mitimpact_hgvs=str(info.get("MI_HGVS") or ""),
                    scored_dosage=False,
                )
            )
    table = pd.DataFrame(rows) if rows else empty_variant_table()
    if not table.empty:
        table = derive_zygosity(table)
        table["clinvar_class"] = normalize_clinvar(table["clinvar"])
    return table, set(header), carriers


def _concat(frames: list[pd.DataFrame]) -> pd.DataFrame:
    frames = [frame for frame in frames if frame is not None and not frame.empty]
    if not frames:
        return empty_variant_table()
    return pd.concat(frames, ignore_index=True)



def _restrict(table: pd.DataFrame, sample_id: str, seen: set[str]) -> tuple[pd.DataFrame, bool, bool]:
    """Keep rows for one sample. A single foreign sample id is relabelled."""
    sample_id = str(sample_id)
    seen = {str(item) for item in seen}
    if table is None or table.empty:
        return empty_variant_table() if table is None or table.empty else table, sample_id in seen, False
    ids = set(table["sample_id"].astype(str))
    if sample_id in ids:
        kept = table[table["sample_id"].astype(str) == sample_id].copy()
        return kept, True, not kept.empty
    # A one-sample file whose header name differs from sample_id is this sample.
    # A multi-sample file that merely has one carrier row is not relabelled.
    if len(seen) == 1:
        kept = table.copy()
        kept["sample_id"] = sample_id
        if "family_id" in kept.columns:
            kept["family_id"] = sample_id
        return kept, True, not kept.empty
    return table.iloc[0:0].copy(), sample_id in seen, False


def ingest_sample_callsets(
    sample_id: str,
    *,
    expansionhunter: Path | None = None,
    gauchian: Path | None = None,
    gba1_paralog: Path | None = None,
    mtdna: Path | None = None,
    cfg: dict | None = None,
    gba1_pd_browser: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Ingest per-sample callsets. A missing file stays not assessed."""
    cfg = cfg or {}
    sample_id = str(sample_id)
    frames: list[pd.DataFrame] = []
    assessments: list[dict] = []

    def add(module: str, path: Path | None, parser) -> None:
        if path is None or not Path(path).exists():
            assessments.extend(_assessment_rows(module, [sample_id], set(), set(), False))
            return
        parsed = parser(Path(path))
        table, seen, carriers = parsed
        table, present, carrier = _restrict(table, sample_id, seen)
        frames.append(table)
        assessments.extend(
            _assessment_rows(
                module,
                [sample_id],
                {sample_id} if carrier else set(),
                {sample_id} if present else set(),
                True,
            )
        )

    add("expansionhunter", expansionhunter, lambda path: parse_expansionhunter(path, cfg))
    browser = gba1_pd_browser
    if browser is None:
        from .gba1_pd import default_browser_path as _gba1_default

        browser = _gba1_default(cfg)
    add(
        "gauchian",
        gauchian,
        lambda path: parse_gauchian(
            path,
            default_sample=sample_id,
            gba1_pd_browser=browser,
            cfg=cfg,
        ),
    )
    add(
        "gba1_paralog",
        gba1_paralog,
        lambda path: parse_gba1_paralog(path, default_sample=sample_id),
    )
    add("mtdna", mtdna, lambda path: parse_mtdna(path, cfg=cfg))
    return _concat(frames), pd.DataFrame(assessments)
