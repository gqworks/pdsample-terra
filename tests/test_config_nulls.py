"""Shipped liability thresholds stay null; STR cutoffs are cited when known."""

from pathlib import Path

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


# STRchive intermediate bands that start near reference and are not triage-useful
# as size-only str_intermediate (pathogenic floor still applies).
STR_INTERMEDIATE_OMITTED = frozenset({"RFC1", "NOP56", "ATXN10"})


def test_str_loci_intermediate_floors_match_catalog_tsv():
    """intermediate_min_repeats mirrors TSV intermediate_range lower bounds."""
    import csv

    cfg = load_config()
    tsv = Path(__file__).resolve().parents[1] / "workflow" / "assets" / "expansionhunter_catalog_sources.tsv"
    with tsv.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        locus = row["locus_id"]
        raw = (row.get("intermediate_range") or "").strip()
        meta = cfg["str_loci"].get(locus) or {}
        if locus in STR_INTERMEDIATE_OMITTED or not raw:
            assert meta.get("intermediate_min_repeats") is None, locus
            continue
        low = int(raw.split("-", 1)[0])
        assert meta.get("intermediate_min_repeats") == low, locus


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
