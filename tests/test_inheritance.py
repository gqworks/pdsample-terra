import pandas as pd

from pdvar import inheritance


def _run(cfg, rows):
    df = pd.DataFrame(rows, columns=["sample_id", "gene", "moi", "zygosity", "tier", "introme_class", "evidence_reasons"])
    return inheritance.evaluate_inheritance(df, cfg["inheritance"])


def test_ad_candidate(cfg):
    out = _run(cfg, [("S1", "LRRK2", "AD", "het", 1, "none", "clinvar_plp")])
    assert out.loc[0, "inheritance_status"] == "AD_candidate"


def test_ar_homozygous(cfg):
    out = _run(cfg, [("S1", "PRKN", "AR", "hom", 1, "none", "null_variant")])
    assert out.loc[0, "inheritance_status"] == "AR_hom"


def test_ar_single_het(cfg):
    out = _run(cfg, [("S1", "PINK1", "AR", "het", 2, "none", "cadd_high")])
    assert out.loc[0, "inheritance_status"] == "AR_single_het"


def test_ar_comphet(cfg):
    out = _run(cfg, [
        ("S1", "PRKN", "AR", "het", 1, "none", "null_variant"),
        ("S1", "PRKN", "AR", "het", 2, "none", "cadd_high;revel_high"),
    ])
    assert set(out["inheritance_status"]) == {"AR_comphet_candidate"}
    assert (out["ar_hit_count"] == 2).all()


def test_ar_hom_does_not_bury_coding_partners(cfg):
    """Introme AR_hom intron must not leave frameshift/missense as not_qualifying."""
    out = _run(cfg, [
        ("S1", "PRKN", "AR", "het", 1, "none", "null_variant"),
        ("S1", "PRKN", "AR", "het", 2, "none", "cadd_high"),
        ("S1", "PRKN", "AR", "hom", 2, "high", "absent_gnomad;introme_high"),
    ])
    by_reason = out.set_index("evidence_reasons")["inheritance_status"]
    assert by_reason["null_variant"] == "AR_comphet_candidate"
    assert by_reason["cadd_high"] == "AR_comphet_candidate"
    assert by_reason["absent_gnomad;introme_high"] == "AR_hom"
    assert (out["ar_hit_count"] == 3).all()


def test_ar_hom_does_not_inflate_single_coding_to_comphet(cfg):
    """A lone coding het plus intron AR_hom is AR_single_het, not a false comp-het."""
    out = _run(cfg, [
        ("S1", "PRKN", "AR", "het", 1, "none", "null_variant"),
        ("S1", "PRKN", "AR", "hom", 2, "high", "absent_gnomad;introme_high"),
    ])
    by_reason = out.set_index("evidence_reasons")["inheritance_status"]
    assert by_reason["null_variant"] == "AR_single_het"
    assert by_reason["absent_gnomad;introme_high"] == "AR_hom"


def test_ar_second_hit_from_introme(cfg):
    out = _run(cfg, [
        ("S1", "PRKN", "AR", "het", 1, "none", "null_variant"),
        ("S1", "PRKN", "AR", "het", 4, "high", ""),
    ])
    assert out["inheritance_status"].tolist() == ["AR_comphet_candidate", "AR_second_hit_splice"]


def test_unknown_moi_candidate(cfg):
    out = _run(cfg, [("S1", "DNAJC13", "UNKNOWN", "het", 2, "none", "cadd_high")])
    assert out.loc[0, "inheritance_status"] == "MOI_unknown_candidate"


def test_not_in_panel_never_qualifies(cfg):
    out = _run(cfg, [("S1", "BRCA2", "NOT_IN_PANEL", "het", 1, "none", "null_variant")])
    assert out.loc[0, "inheritance_status"] == "not_qualifying"


def test_risk_gene_biallelic(cfg):
    out = _run(cfg, [
        ("S1", "GBA1", "RISK", "het", 1, "none", "clinvar_plp"),
        ("S1", "GBA1", "RISK", "het", 2, "none", "cadd_high;revel_high"),
        ("S2", "GBA1", "RISK", "het", 1, "none", "clinvar_plp"),
    ])
    assert out["inheritance_status"].tolist() == ["risk_biallelic", "risk_biallelic", "risk_carrier"]


def test_annotate_moi_from_panel():
    panel = pd.DataFrame({"gene": ["GBA1"], "moi": ["RISK"], "confidence": ["high"], "risk_allele_exception": [True]})
    out = inheritance.annotate_moi(pd.DataFrame({"gene": ["GBA1", "BRCA2"]}), panel)
    assert out["moi"].tolist() == ["RISK", "NOT_IN_PANEL"]
    assert out.loc[0, "panel_confidence"] == "high"


def test_annotate_moi_mechanism():
    panel = pd.DataFrame(
        {
            "gene": ["LRRK2", "GRN"],
            "moi": ["AD", "AD"],
            "mechanism": ["GOF", "lof"],
            "mechanism_notes": ["kinase", "HI"],
        }
    )
    out = inheritance.annotate_moi(pd.DataFrame({"gene": ["LRRK2", "GRN"]}), panel)
    assert out["mechanism"].tolist() == ["gof", "lof"]
    assert out.loc[0, "mechanism_notes"] == "kinase"


def test_gof_ad_intronic_demoted(cfg):
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "LRRK2",
                "moi": "AD",
                "mechanism": "gof",
                "zygosity": "het",
                "tier": 2,
                "introme_class": "high",
                "evidence_reasons": "introme_high",
                "consequence": "intron_variant",
                "clinvar_class": "none",
            },
            {
                "sample_id": "S1",
                "gene": "LRRK2",
                "moi": "AD",
                "mechanism": "gof",
                "zygosity": "het",
                "tier": 1,
                "introme_class": "none",
                "evidence_reasons": "clinvar_plp",
                "consequence": "missense_variant",
                "clinvar_class": "P/LP",
            },
            {
                "sample_id": "S1",
                "gene": "GRN",
                "moi": "AD",
                "mechanism": "lof",
                "zygosity": "het",
                "tier": 2,
                "introme_class": "high",
                "evidence_reasons": "introme_high",
                "consequence": "intron_variant",
                "clinvar_class": "none",
            },
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    by_id = out.set_index(out["gene"] + ":" + out["consequence"])["inheritance_status"]
    assert by_id["LRRK2:intron_variant"] == "AD_gof_intronic"
    assert by_id["LRRK2:missense_variant"] == "AD_candidate"
    assert by_id["GRN:intron_variant"] == "AD_candidate"


def test_dn_ad_intronic_demoted(cfg):
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "VPS35",
                "moi": "AD",
                "mechanism": "dn",
                "zygosity": "het",
                "tier": 2,
                "introme_class": "high",
                "evidence_reasons": "introme_high",
                "consequence": "intron_variant",
                "clinvar_class": "none",
            }
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    assert out.loc[0, "inheritance_status"] == "AD_gof_intronic"


def test_mapt_splice_gof_skips_intron_demotion(cfg):
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "MAPT",
                "moi": "AD",
                "mechanism": "splice_gof",
                "zygosity": "het",
                "tier": 2,
                "introme_class": "high",
                "evidence_reasons": "introme_high",
                "consequence": "splice_region_variant",
                "clinvar_class": "none",
            }
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    assert out.loc[0, "inheritance_status"] == "AD_candidate"


def test_gof_demotion_can_be_disabled(cfg):
    icfg = {**cfg["inheritance"], "demote_gof_ad_intronic": False}
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "SNCA",
                "moi": "AD",
                "mechanism": "gof",
                "zygosity": "het",
                "tier": 2,
                "introme_class": "high",
                "evidence_reasons": "introme_high",
                "consequence": "intron_variant",
                "clinvar_class": "none",
            }
        ]
    )
    out = inheritance.evaluate_inheritance(rows, icfg)
    assert out.loc[0, "inheritance_status"] == "AD_candidate"


def test_gene_alias_mapping():
    from pdvar.normalize import apply_gene_aliases
    assert apply_gene_aliases(pd.Series(["gba", "PRKN"]), {"GBA": "GBA1"}).tolist() == ["GBA1", "PRKN"]


def test_hets_in_different_samples_not_comphet(cfg):
    out = _run(cfg, [
        ("S1", "PRKN", "AR", "het", 1, "none", "null_variant"),
        ("S2", "PRKN", "AR", "het", 1, "none", "null_variant"),
    ])
    assert set(out["inheritance_status"]) == {"AR_single_het"}


def test_gba1_pd_class_qualifies_clinvar_blb(cfg):
    """Browser risk/severe/mild GBA1 alleles qualify even with ClinVar B/LB."""
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "GBA1",
                "moi": "RISK",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "clinvar_blb",
                "consequence": "missense_variant",
                "clinvar_class": "B/LB",
                "gba1_pd_class": "risk",
            }
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    assert out.loc[0, "inheritance_status"] == "risk_carrier"


def test_gauchian_named_recombinant_qualifies_as_risk_carrier(cfg):
    """RecNciI / RecTL structural rows qualify even without browser c. HGVS."""
    rows = pd.DataFrame(
        [
            {
                "sample_id": "APGS_012381",
                "gene": "GBA1",
                "moi": "RISK",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "",
                "consequence": "structural_variant",
                "clinvar_class": "none",
                "hit_source": "gauchian",
                "dosage_event": "recombinant",
                "alt": "RecNciI/",
            },
            {
                "sample_id": "S2",
                "gene": "GBA1",
                "moi": "RISK",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "",
                "consequence": "structural_variant",
                "clinvar_class": "none",
                "hit_source": "gauchian",
                "dosage_event": "recombinant",
                "alt": "RecTL",
            },
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    assert out["inheritance_status"].tolist() == ["risk_carrier", "risk_carrier"]


def test_clinvar_vus_ad_missense_qualifies_below_tier(cfg):
    """XPR1-style AD missense VUS at tier 4 becomes AD_candidate (het or hom)."""
    for zyg in ("het", "hom"):
        rows = pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "XPR1",
                    "moi": "AD",
                    "mechanism": "lof",
                    "zygosity": zyg,
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                }
            ]
        )
        out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
        assert out.loc[0, "inheritance_status"] == "AD_candidate", zyg


def test_clinvar_vus_ad_intron_qualifies_or_demotes(cfg):
    """Non-coding AD VUS qualifies; GoF genes still demote weak intron hits."""
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "XPR1",
                "moi": "AD",
                "mechanism": "lof",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "",
                "consequence": "intron_variant",
                "clinvar_class": "VUS",
            },
            {
                "sample_id": "S1",
                "gene": "LRRK2",
                "moi": "AD",
                "mechanism": "gof",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "",
                "consequence": "intron_variant",
                "clinvar_class": "VUS",
            },
        ]
    )
    out = inheritance.evaluate_inheritance(rows, cfg["inheritance"])
    by_gene = out.set_index("gene")["inheritance_status"]
    assert by_gene["XPR1"] == "AD_candidate"
    assert by_gene["LRRK2"] == "AD_gof_intronic"


def test_clinvar_vus_ar_patterns(cfg):
    """AR single VUS, two VUS hets, VUS hom, and VUS + Introme second hit."""
    single = inheritance.evaluate_inheritance(
        pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                }
            ]
        ),
        cfg["inheritance"],
    )
    assert single.loc[0, "inheritance_status"] == "AR_single_het"

    two = inheritance.evaluate_inheritance(
        pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "clinvar_vus",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                },
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "clinvar_vus",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                },
            ]
        ),
        cfg["inheritance"],
    )
    assert set(two["inheritance_status"]) == {"AR_comphet_candidate"}

    hom = inheritance.evaluate_inheritance(
        pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "hom",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                }
            ]
        ),
        cfg["inheritance"],
    )
    assert hom.loc[0, "inheritance_status"] == "AR_hom"

    mixed = inheritance.evaluate_inheritance(
        pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "clinvar_vus",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                },
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "high",
                    "evidence_reasons": "introme_high",
                    "consequence": "intron_variant",
                    "clinvar_class": "none",
                },
            ]
        ),
        cfg["inheritance"],
    )
    assert mixed["inheritance_status"].tolist() == ["AR_comphet_candidate", "AR_second_hit_splice"]


def test_clinvar_vus_plus_lof_sv_comphet(cfg):
    """Coding VUS + LoF SV both qualify → AR_comphet_candidate."""
    out = inheritance.evaluate_inheritance(
        pd.DataFrame(
            [
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 1,
                    "introme_class": "none",
                    "evidence_reasons": "null_variant;sv_dosage_lof",
                    "consequence": "transcript_ablation",
                    "clinvar_class": "none",
                    "hit_source": "sv",
                    "variant_class": "SV",
                    "svtype": "DEL",
                    "dosage_mechanism": "lof",
                },
                {
                    "sample_id": "S1",
                    "gene": "PRKN",
                    "moi": "AR",
                    "zygosity": "het",
                    "tier": 4,
                    "introme_class": "none",
                    "evidence_reasons": "clinvar_vus",
                    "consequence": "missense_variant",
                    "clinvar_class": "VUS",
                    "hit_source": "small_variant",
                    "variant_class": "SNV",
                },
            ]
        ),
        cfg["inheritance"],
    )
    assert set(out["inheritance_status"]) == {"AR_comphet_candidate"}


def test_qualify_clinvar_vus_can_be_disabled(cfg):
    icfg = {**cfg["inheritance"], "qualify_clinvar_vus": False}
    rows = pd.DataFrame(
        [
            {
                "sample_id": "S1",
                "gene": "XPR1",
                "moi": "AD",
                "mechanism": "lof",
                "zygosity": "het",
                "tier": 4,
                "introme_class": "none",
                "evidence_reasons": "",
                "consequence": "missense_variant",
                "clinvar_class": "VUS",
            }
        ]
    )
    out = inheritance.evaluate_inheritance(rows, icfg)
    assert out.loc[0, "inheritance_status"] == "not_qualifying"
