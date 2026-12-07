"""Per-sample ExpansionHunter, Gauchian, and mtDNA ingest."""

import json
from pathlib import Path

import pandas as pd

from pdvar import callsets, filters


def _eh(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##INFO=<ID=REF,Number=1,Type=Integer,Description=Reference repeats>",
                "##INFO=<ID=RU,Number=1,Type=String,Description=Repeat unit>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A\tSAMPLE_B",
                "chr4\t39348425\t.\tA\t<STR>\t.\tPASS\tEND=39348479;REPID=RFC1;REF=11;RU=AAAAG\t"
                "GT:REPCN:REPCI\t0/1:11/80:11-11/70-95\t0/0:11/11:11-11/11-11",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def _mt(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=GENE,Number=1,Type=String,Description=Gene>",
                "##INFO=<ID=MI_gene,Number=1,Type=String,Description=MitImpact gene>",
                "##INFO=<ID=MI_ClinVar_CLNSIG,Number=1,Type=String,Description=ClinVar>",
                "##INFO=<ID=MI_MITOMAP_status,Number=1,Type=String,Description=MITOMAP>",
                "##INFO=<ID=MI_MITOMAP_GB_freq,Number=1,Type=String,Description=MITOMAP GenBank freq>",
                "##INFO=<ID=MI_MITOMAP_clinical,Number=1,Type=String,Description=MITOMAP clinical>",
                "##INFO=<ID=MI_MLC_score,Number=1,Type=Float,Description=MLC>",
                "##INFO=<ID=MI_gnomAD_AF_hom,Number=1,Type=Float,Description=gnomAD AF hom>",
                "##INFO=<ID=MI_gnomAD_AF_het,Number=1,Type=Float,Description=gnomAD AF het>",
                "##INFO=<ID=MI_APOGEE2,Number=1,Type=String,Description=APOGEE2>",
                "##INFO=<ID=MI_APOGEE2_score,Number=1,Type=Float,Description=APOGEE2 score>",
                "##INFO=<ID=MI_MitoTIP,Number=1,Type=Float,Description=MitoTIP>",
                "##INFO=<ID=MI_MitoTIP_quartile,Number=1,Type=String,Description=MitoTIP Q>",
                "##INFO=<ID=MI_HGVS,Number=1,Type=String,Description=HGVS>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=AF,Number=A,Type=Float,Description=Heteroplasmy>",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=DP>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chrM\t11778\t.\tG\tA\t.\tPASS\t"
                "GENE=MT-ND4;MI_gene=MT-ND4;MI_ClinVar_CLNSIG=Pathogenic;MI_MITOMAP_status=Cfrm-[P];"
                "MI_MITOMAP_GB_freq=0.00012;MI_MITOMAP_clinical=LHON_/_Progressive_Dystonia;MI_MLC_score=0.72;"
                "MI_gnomAD_AF_hom=0.0002;MI_gnomAD_AF_het=0.0002;MI_APOGEE2=Pathogenic;"
                "MI_APOGEE2_score=0.926;MI_HGVS=NC_012920.1:m.11778G>A\t"
                "GT:AF:DP\t0/1:0.42:800",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def test_sample_callsets_ingested_and_kept(tmp_path, cfg):
    eh = tmp_path / "eh.vcf"
    gba = tmp_path / "gba.json"
    mt = tmp_path / "mt.vcf"
    _eh(eh)
    gba.write_text(
        '[{"sample_id": "SAMPLE_A", "GBA_copy_number": 0, "recombinant_allele": ""},'
        '{"sample_id": "SAMPLE_B", "GBA_copy_number": 2, "recombinant_allele": "RecNciI", "pathogenic": false}]',
        encoding="utf-8",
    )
    _mt(mt)
    table, assessment = callsets.ingest_sample_callsets(
        "SAMPLE_A", expansionhunter=eh, gauchian=gba, mtdna=mt, cfg=cfg
    )
    assert set(table["hit_source"]) == {"expansionhunter", "gauchian", "mtdna"}
    rfc1 = table[table["str_locus"] == "RFC1"].iloc[0]
    assert rfc1["sample_id"] == "SAMPLE_A"
    assert rfc1["gene"] == "RFC1"
    assert rfc1["alt"] == "<STR11>,<STR80>"
    assert rfc1["str_repcn"] == "11/80"
    assert rfc1["str_repeat_ci"] == "11-11/70-95"
    assert rfc1["str_motif"] == "AAAAG"
    assert rfc1["variant_id"] == "4-39348425-A-<STR11>,<STR80>-RFC1"
    # Fixture allele 11/80 is below pathogenic (400) and below triage intermediate (108).
    assert bool(rfc1["str_expanded"]) is False
    assert bool(rfc1["str_intermediate"]) is False
    deletion = table[table["hit_source"] == "gauchian"].iloc[0]
    assert deletion["consequence"] == "transcript_ablation"
    assert deletion["zygosity"] == "hom"
    mito = table[table["hit_source"] == "mtdna"].iloc[0]
    assert mito["gene"] == "MT-ND4"
    assert mito["heteroplasmy"] == 0.42
    assert mito["clinvar_class"] == "P/LP"
    assert mito["mitomap_status"] == "Cfrm-[P]"
    assert mito["apogee2_class"] == "Pathogenic"
    assert float(mito["gnomad_af"]) == 0.0002
    assert float(mito["gnomad_af_het"]) == 0.0002
    assert mito["mitimpact_hgvs"] == "NC_012920.1:m.11778G>A"
    assert mito["mitomap_gb_freq"] == "0.00012"
    assert mito["mitomap_clinical_info"] == "LHON / Progressive Dystonia"
    assert float(mito["mlc_score"]) == 0.72
    status = assessment.set_index("module")["callset_status"]
    assert status["expansionhunter"] == "STR carrier"

    other, other_status = callsets.ingest_sample_callsets("SAMPLE_B", expansionhunter=eh, gauchian=gba, cfg=cfg)
    recombinant = other[other["hit_source"] == "gauchian"].iloc[0]
    assert recombinant["consequence"] == "structural_variant"
    assert recombinant["clinvar_class"] == "none"
    assert recombinant["dosage_event"] == "recombinant"
    assert recombinant["gba1_pd_class"] == "severe"
    assert recombinant["gba1_pd_variant_name"] == "RecNciI"
    by_module = other_status.set_index("module")["callset_status"]
    assert by_module["expansionhunter"] == "no STR"
    assert by_module["mtdna"] == "mtDNA not assessed"

    panel = pd.DataFrame({"gene": ["PRKN"], "risk_allele_exception": [False]})
    kept = filters.apply_filters(table, panel, cfg["filters"])
    assert set(kept["hit_source"]) == {"expansionhunter", "gauchian", "mtdna"}


def test_atxn8os_above_cutoff_is_expanded(tmp_path, cfg):
    path = tmp_path / "eh_atxn8.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##INFO=<ID=REF,Number=1,Type=Integer,Description=Reference repeats>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chr13\t70139383\t.\tA\t<STR>\t.\tPASS\tEND=70139428;REPID=ATXN8OS;REF=15\t"
                "GT:REPCN:REPCI\t1/2:9/101:9-9/90-120",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, _ = callsets.ingest_sample_callsets("SAMPLE_A", expansionhunter=path, cfg=cfg)
    row = table[table["str_locus"] == "ATXN8OS"].iloc[0]
    assert row["repeat_count"] == 101
    assert row["alt"] == "<STR9>,<STR101>"
    assert row["str_repcn"] == "9/101"
    assert row["str_repeat_ci"] == "9-9/90-120"
    assert bool(row["str_expanded"]) is True
    assert bool(row["str_intermediate"]) is False
    assert "NBK1268" in str(row["str_citation"])


def test_atxn1_intermediate_not_pathogenic(tmp_path, cfg):
    """Gray-zone ATXN1 (36–38) qualifies as str_intermediate, not str_expanded."""
    path = tmp_path / "eh_atxn1.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##INFO=<ID=REF,Number=1,Type=Integer,Description=Reference repeats>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chr6\t16327635\t.\tA\t<STR>\t.\tPASS\tEND=16327705;REPID=ATXN1;REF=30\t"
                "GT:REPCN:REPCI\t0/1:30/37:30-30/36-38",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, _ = callsets.ingest_sample_callsets("SAMPLE_A", expansionhunter=path, cfg=cfg)
    row = table[table["str_locus"] == "ATXN1"].iloc[0]
    assert row["str_repcn"] == "30/37"
    assert bool(row["str_expanded"]) is False
    assert bool(row["str_intermediate"]) is True


def test_atxn10_near_ref_not_intermediate_until_triage_floor(tmp_path, cfg):
    """ATXN10 STRchive intermediate starts at 33; triage floor is 224 (R+0.25·gap)."""
    path = tmp_path / "eh_atxn10.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chr22\t45795355\t.\tA\t<STR>\t.\tPASS\tEND=45795424;REPID=ATXN10\t"
                "GT:REPCN:REPCI\t0/1:14/40:14-14/35-45",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, _ = callsets.ingest_sample_callsets("SAMPLE_A", expansionhunter=path, cfg=cfg)
    near = table[table["str_locus"] == "ATXN10"].iloc[0]
    assert bool(near["str_expanded"]) is False
    assert bool(near["str_intermediate"]) is False

    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chr22\t45795355\t.\tA\t<STR>\t.\tPASS\tEND=45795424;REPID=ATXN10\t"
                "GT:REPCN:REPCI\t0/1:14/250:14-14/200-300",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, _ = callsets.ingest_sample_callsets("SAMPLE_A", expansionhunter=path, cfg=cfg)
    raised = table[table["str_locus"] == "ATXN10"].iloc[0]
    assert bool(raised["str_expanded"]) is False
    assert bool(raised["str_intermediate"]) is True


def test_fxn_both_alleles_and_repci(tmp_path, cfg):
    """FXN expansions keep both <STRn> alleles and REPCI spanning ranges."""
    path = tmp_path / "eh_fxn.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=End>",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##INFO=<ID=VARID,Number=1,Type=String,Description=Locus>",
                "##INFO=<ID=REF,Number=1,Type=Integer,Description=Reference repeats>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeat counts>",
                "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=Repeat count CI>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chr9\t69037286\t.\tA\t<STR8>,<STR90>\t.\tPASS\t"
                "END=69037304;REPID=FXN;VARID=FXN;REF=8\t"
                "GT:REPCN:REPCI\t0/1:8/90:8-8/71-119",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, _ = callsets.ingest_sample_callsets("SAMPLE_A", expansionhunter=path, cfg=cfg)
    row = table[table["str_locus"] == "FXN"].iloc[0]
    assert row["alt"] == "<STR8>,<STR90>"
    assert row["str_repcn"] == "8/90"
    assert row["str_repeat_ci"] == "8-8/71-119"
    assert row["variant_id"] == "9-69037286-A-<STR8>,<STR90>-FXN"
    assert row["repeat_count"] == 90
    assert bool(row["str_expanded"]) is True
    assert bool(row["str_intermediate"]) is False


def test_absent_callsets_are_not_assessed():
    table, assessment = callsets.ingest_sample_callsets("SAMPLE_A")
    assert table.empty
    assert set(assessment["callset_status"]) == {
        "STR not assessed",
        "GBA1 not assessed",
        "GBA1 paralog hotspots not assessed",
        "mtDNA not assessed",
    }


def test_native_gauchian_json_other_variants(tmp_path, cfg):
    """Gauchian 1.0.2 emits {sample: metrics}; other_variants must become GBA1 rows."""
    path = tmp_path / "MH00246.gauchian.json"
    path.write_text(
        json.dumps(
            {
                "MH00246_SYD": {
                    "Coverage_MAD": 0.079,
                    "Median_depth": 38.88,
                    "deletion_CN": 2,
                    "deletion_CN_raw": 1.811,
                    "GBAP1_like_variant_exon9_11": "",
                    "other_variants": "c.681T>G(p.Asn227Lys),c.667T>C(p.Trp223Arg)",
                    "variant_raw_count": {
                        "c.681T>G(p.Asn227Lys)": "11,14",
                        "c.667T>C(p.Trp223Arg)": "10,17",
                    },
                    "haplotypes": {"is_biallelic": False, "is_carrier": False},
                }
            }
        ),
        encoding="utf-8",
    )
    table, assessment = callsets.ingest_sample_callsets("MH00246_SYD", gauchian=path, cfg=cfg)
    assert not table.empty
    assert set(table["hit_source"]) == {"gauchian"}
    assert set(table["gene"]) == {"GBA1"}
    assert set(table["hgvsc"]) == {"c.681T>G", "c.667T>C"}
    assert set(table["clinvar_class"]) == {"P/LP"}
    assert set(table["dosage_event"]) == {"other_variant"}
    c681 = table[table["hgvsc"] == "c.681T>G"].iloc[0]
    assert c681["depth"] == 25.0
    assert abs(float(c681["allele_balance"]) - 11 / 25) < 1e-9
    status = assessment.set_index("module")["callset_status"]
    assert status["gauchian"] == "GBA1 carrier"


def test_native_gauchian_recnci_qualifies_for_candidates(tmp_path, cfg):
    """RecNciI carrier JSON becomes risk_carrier and is shortlisted."""
    from pdvar.assess import _load_panel
    from pdvar import filters, inheritance, report, scoring, gba1_pd, sv
    from pdvar.config import PROJECT_ROOT

    path = tmp_path / "APGS_012381.gauchian.json"
    path.write_text(
        json.dumps(
            {
                "APGS_012381": {
                    "deletion_CN": 1,
                    "GBAP1_like_variant_exon9_11": "RecNciI/",
                    "other_variants": "",
                    "haplotypes": {
                        "is_carrier": True,
                        "variants_allele1": ["RecNciI"],
                        "variants_allele2": [],
                    },
                }
            }
        ),
        encoding="utf-8",
    )
    table, assessment = callsets.ingest_sample_callsets("APGS_012381", gauchian=path, cfg=cfg)
    assert assessment.set_index("module").loc["gauchian", "callset_status"] == "GBA1 carrier"
    row = table.iloc[0]
    assert row["alt"] == "RecNciI/"
    assert row["gba1_pd_class"] == "severe"

    panel = _load_panel(PROJECT_ROOT / "resources" / "panel" / "monopdaus-gene-inheritance.csv", cfg)
    scored = filters.apply_filters(table, panel, cfg["filters"])
    scored = scoring.score_variants(scored, cfg["scoring"])
    scored = sv.apply_dosage_evidence(scored, cfg["scoring"])
    scored = gba1_pd.annotate_and_score(scored, cfg)
    scored = inheritance.annotate_moi(scored, panel)
    scored = inheritance.evaluate_inheritance(scored, cfg["inheritance"])
    assert scored.iloc[0]["inheritance_status"] == "risk_carrier"
    assert int(scored.iloc[0]["evidence_score"]) >= 4  # gba1_pd_severe bump
    cands = report.patient_candidates(scored, 20)
    assert len(cands) == 1
    assert cands.iloc[0]["alt"] == "RecNciI/"
    assert "RecNciI" in report._report_candidates(cands)["alt"].astype(str).iloc[0]


def test_gauchian_gbap1_like_needs_browser_path(tmp_path, cfg):
    """Terra pip-install has no repo resources; explicit browser TSV is required."""
    from pdvar.config import PROJECT_ROOT

    browser = PROJECT_ROOT / "resources" / "gba1" / "gba1_pd_browser.tsv"
    path = tmp_path / "APGS.gauchian.json"
    path.write_text(
        json.dumps(
            {
                "APGS_001143": {
                    "deletion_CN": 2,
                    "GBAP1_like_variant_exon9_11": "L483P/",
                    "other_variants": "",
                    "haplotypes": {"is_carrier": True, "variants_allele1": ["L483P"]},
                }
            }
        ),
        encoding="utf-8",
    )
    empty_browser = tmp_path / "gba1_pd_browser.tsv"
    empty_browser.write_text("cdna\tprotein\tpd_class\n", encoding="utf-8")
    without, _, _ = callsets.parse_gauchian(
        path,
        default_sample="APGS_001143",
        gba1_pd_browser=empty_browser,
    )
    assert without.iloc[0]["consequence"] == "structural_variant"
    assert without.iloc[0]["dosage_event"] == "recombinant"
    with_table, _, _ = callsets.parse_gauchian(
        path,
        default_sample="APGS_001143",
        gba1_pd_browser=browser,
    )
    assert set(with_table["hgvsc"]) == {"c.1448T>C"}


def test_gauchian_gbap1_like_protein_resolves_to_cdna(tmp_path, cfg):
    """GBAP1_like tokens such as L483P/ must become catalog SNV rows, not unscored SVs."""
    path = tmp_path / "MONOPDAUS.gauchian.json"
    path.write_text(
        json.dumps(
            {
                "MONOPDAUS_000008": {
                    "deletion_CN": 2,
                    "GBAP1_like_variant_exon9_11": "L483P/",
                    "other_variants": "",
                    "variant_raw_count": {"c.1448T>C(p.Leu483Pro)": "17,71"},
                    "haplotypes": {
                        "is_carrier": True,
                        "variants_allele1": ["L483P"],
                        "variants_allele2": [],
                    },
                }
            }
        ),
        encoding="utf-8",
    )
    table, assessment = callsets.ingest_sample_callsets("MONOPDAUS_000008", gauchian=path, cfg=cfg)
    assert not table.empty
    assert set(table["dosage_event"]) == {"other_variant"}
    assert set(table["hgvsc"]) == {"c.1448T>C"}
    row = table.iloc[0]
    assert row["consequence"] == "missense_variant"
    assert row["clinvar_class"] == "P/LP"
    assert row["depth"] == 88.0
    assert assessment.set_index("module")["callset_status"]["gauchian"] == "GBA1 carrier"


def test_drop_redundant_gauchian_snvs_prefers_small_variant():
    df = pd.DataFrame(
        [
            {
                "gene": "GBA1",
                "hit_source": "small_variant",
                "hgvsc": "ENST00000368373.8:c.681T>G",
                "dosage_event": "",
                "variant_id": "1-155238214-A-C",
            },
            {
                "gene": "GBA1",
                "hit_source": "gauchian",
                "hgvsc": "c.681T>G",
                "dosage_event": "other_variant",
                "variant_id": "GBA1-c.681T>G-S",
            },
            {
                "gene": "GBA1",
                "hit_source": "gauchian",
                "hgvsc": "c.667T>C",
                "dosage_event": "other_variant",
                "variant_id": "GBA1-c.667T>C-S",
            },
        ]
    )
    out = callsets.drop_redundant_gauchian_snvs(df)
    assert set(out["variant_id"]) == {"1-155238214-A-C", "GBA1-c.667T>C-S"}


def test_mtdna_drops_low_heteroplasmy_and_missing_mitomap(tmp_path, cfg):
    path = tmp_path / "mt.vcf"
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=AF,Number=A,Type=Float,Description=AF>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A",
                "chrM\t11778\t.\tG\tA\t.\tPASS\tMI_MITOMAP_GB_freq=0.0001\tGT:AF\t0/1:0.005",
                "chrM\t3460\t.\tG\tA\t.\tPASS\tMI_MITOMAP_GB_freq=0.0001\tGT:AF\t0/1:0.01",
                "chrM\t3243\t.\tA\tG\t.\tPASS\tMI_MITOMAP_status=Cfrm-[P]\tGT:AF\t0/1:0.40",
                "chrM\t8993\t.\tT\tG\t.\tPASS\tMI_MITOMAP_GB_freq=0.001\tGT:AF\t0/1:0.80",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table, assessment = callsets.ingest_sample_callsets("SAMPLE_A", mtdna=path, cfg=cfg)
    assert set(table["pos"].astype(int)) == {3460, 8993}
    assert assessment.loc[assessment["module"] == "mtdna", "callset_status"].iloc[0] == "mtDNA carrier"


def test_single_foreign_sample_is_relabelled(tmp_path, cfg):
    mt = tmp_path / "mt.vcf"
    _mt(mt)
    table, assessment = callsets.ingest_sample_callsets("SYNTHETIC_SAMPLE", mtdna=mt, cfg=cfg)
    assert table["sample_id"].tolist() == ["SYNTHETIC_SAMPLE"]
    assert assessment.loc[assessment["module"] == "mtdna", "callset_status"].iloc[0] == "mtDNA carrier"
