"""Shipped liability thresholds stay null; STR cutoffs are cited when known."""

import csv
from pathlib import Path

from pdvar.callsets import triage_intermediate_min
from pdvar.config import load_config


def test_shipped_config_has_null_penetrance():
    cfg = load_config()
    liability = cfg["liability"]
    assert liability["penetrance"] in ({}, None)
    assert "prs_beta" not in liability
    assert "prs_beta_citation" not in liability
    assert "expression" not in cfg
    assert "cohort_size" not in cfg
    assert "lookup_max_gnomad_af" not in cfg["splicing"]
    assert "lookup_min_score" not in cfg["splicing"]


def test_str_loci_pd_panel_has_cited_cutoffs():
    cfg = load_config()
    loci = cfg["str_loci"]
    # Core EH-catalog PD differentials must carry a numeric floor and a citation.
    required = [
        "ATXN1", "ATXN2", "ATXN3", "CACNA1A", "ATXN7", "ATXN8OS", "ATXN10",
        "PPP2R2B", "TBP", "FMR1", "C9ORF72", "RFC1", "HTT", "AR", "ATN1",
        "NOP56", "JPH3", "GIPC1", "CSTB", "NOTCH2NLC", "FGF14", "FXN",
        "BEAN1", "LRP12",
    ]
    for key in required:
        assert key in loci, key
        assert loci[key]["pathogenic_min_repeats"] is not None, key
        assert loci[key]["citation"], key
        assert "not in vendored EH catalog" not in str(loci[key]["citation"])


def test_triage_intermediate_min_raises_near_ref_bands():
    """Benign-roof + 0.25·gap raises ATXN10/RFC1/NOP56; tight gray zones hold."""
    # ATXN10: STRchive 33, benign roof 32, pathogenic 800 → ceil(32 + 0.25*768) = 224.
    assert triage_intermediate_min(33, 800) == 224
    assert triage_intermediate_min(11, 400) == 108  # RFC1
    assert triage_intermediate_min(15, 650) == 173  # NOP56
    assert triage_intermediate_min(36, 39) == 36  # ATXN1 classical gray zone
    assert triage_intermediate_min(19, 21) == 19  # CACNA1A
    assert triage_intermediate_min(36, 38) == 36  # AR
    # Never reach pathogenic.
    assert triage_intermediate_min(33, 800) < 800


def test_str_loci_intermediate_floors_follow_triage_rule():
    """Config intermediate_min_repeats matches triage_intermediate_min(STRchive, path)."""
    cfg = load_config()
    tsv = Path(__file__).resolve().parents[1] / "workflow" / "assets" / "expansionhunter_catalog_sources.tsv"
    with tsv.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        locus = row["locus_id"]
        raw = (row.get("intermediate_range") or "").strip()
        meta = cfg["str_loci"].get(locus) or {}
        if not raw:
            assert meta.get("intermediate_min_repeats") is None, locus
            continue
        strchive_lo = int(raw.split("-", 1)[0])
        path = int(meta["pathogenic_min_repeats"])
        expected = triage_intermediate_min(strchive_lo, path)
        assert meta.get("intermediate_min_repeats") == expected, (
            locus,
            meta.get("intermediate_min_repeats"),
            expected,
            strchive_lo,
            path,
        )


def test_expansionhunter_catalog_has_twenty_four_loci():
    import json
    from pathlib import Path

    catalog = json.loads(
        (Path(__file__).resolve().parents[1] / "workflow" / "assets" / "expansionhunter_pd.hg38.json").read_text(
            encoding="utf-8"
        )
    )
    ids = [entry["LocusId"] for entry in catalog]
    assert len(ids) == 24
    for locus in ("FGF14", "NOTCH2NLC", "BEAN1", "LRP12", "FXN"):
        assert locus in ids
