"""End-to-end assessment on one synthetic sample."""

import json
from pathlib import Path

import pandas as pd
import pytest

from pdvar.assess import assess_sample
from pdvar.config import load_config

ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "resources" / "panel" / "monopdaus-gene-inheritance.csv"

CSQ = (
    "Allele|Consequence|SYMBOL|HGVSc|HGVSp|CANONICAL|CADD_PHRED|REVEL|"
    "SpliceAI_pred_DS_AG|SpliceAI_pred_DS_AL|SpliceAI_pred_DS_DG|SpliceAI_pred_DS_DL"
)


def _vep(path: Path) -> None:
    header = [
        "##fileformat=VCFv4.2",
        f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: {CSQ}">',
        '##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description="gnomAD AF">',
        '##INFO=<ID=AF_popmax,Number=A,Type=Float,Description="popmax AF">',
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=GQ>",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=DP>",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=AD>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC",
    ]
    rows = [
        "1\t20650000\t.\tG\tA\t.\tPASS\t"
        "CSQ=A|missense_variant|PINK1|c.1G>A|p.Met1Ile|YES|30|0.9||||;gnomAD_AF=0;AF_popmax=0\t"
        "GT:GQ:DP:AD\t0/1:99:40:20,20",
        "1\t20651000\t.\tC\tT\t.\tPASS\t"
        "CSQ=T|stop_gained|PINK1|c.2C>T|p.Gln1Ter|YES|40|0||||;gnomAD_AF=0;AF_popmax=0\t"
        "GT:GQ:DP:AD\t0/1:99:40:20,20",
        "1\t20652000\t.\tA\tG\t.\tPASS\t"
        "CSQ=G|missense_variant|PINK1|c.3A>G|p.X|YES|25|0.8||||;gnomAD_AF=0.5;AF_popmax=0.5\t"
        "GT:GQ:DP:AD\t0/1:99:40:20,20",
        "2\t179390000\t.\tC\tT\t.\tPASS\t"
        "CSQ=T|stop_gained|TTN|c.10C>T|p.Gln4Ter|YES|40|||||;gnomAD_AF=0\t"
        "GT:GQ:DP:AD\t0/1:99:40:20,20",
    ]
    path.write_text("\n".join(header + rows) + "\n", encoding="utf-8")


def _eh(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=REPID,Number=1,Type=String,Description=Locus>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=Repeats>",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=DP>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC_SAMPLE",
                "4\t39348425\t.\tA\t<STR>\t.\tPASS\tREPID=RFC1\tGT:REPCN:DP\t0/1:11/12:30",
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
                "##INFO=<ID=MI_APOGEE2,Number=1,Type=String,Description=APOGEE2>",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=GT>",
                "##FORMAT=<ID=AF,Number=A,Type=Float,Description=AF>",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=DP>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC_SAMPLE",
                "M\t11778\t.\tG\tA\t.\tPASS\t"
                "GENE=MT-ND4;MI_gene=MT-ND4;MI_ClinVar_CLNSIG=Pathogenic;"
                "MI_MITOMAP_status=Cfrm-[P];MI_MITOMAP_GB_freq=0.00012;"
                "MI_MITOMAP_clinical=LHON_/_Progressive_Dystonia;MI_MLC_score=0.72;"
                "MI_gnomAD_AF_hom=0.0002;MI_APOGEE2=Pathogenic\t"
                "GT:AF:DP\t0/1:0.4:100",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def _sv(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC_SAMPLE",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def _bed(path: Path, gene: str) -> None:
    path.write_text(f"chr1\t1000\t2000\t.\t{gene}\n", encoding="utf-8")


def test_assess_ranks_one_synthetic_sample(tmp_path):
    vep = tmp_path / "vep.vcf"
    eh = tmp_path / "eh.vcf"
    mt = tmp_path / "mt.vcf"
    sv = tmp_path / "sv.vcf"
    gene_bed = tmp_path / "genes.bed"
    exon_bed = tmp_path / "exons.bed"
    gba = tmp_path / "gauchian.json"
    introme = tmp_path / "introme.tsv"
    _vep(vep)
    _eh(eh)
    _mt(mt)
    _sv(sv)
    _bed(gene_bed, "PINK1")
    _bed(exon_bed, "PINK1")
    gba.write_text(
        json.dumps({"sample_id": "SYNTHETIC_SAMPLE", "GBA_copy_number": 0}) + "\n",
        encoding="utf-8",
    )
    introme.write_text("CHROM\tPOS\tREF\tALT\tgene\tsamples_with_alt\tintrome_score\n", encoding="utf-8")
    sample = {
        "sample_id": "SYNTHETIC_SAMPLE",
        "sex": "female",
        "vep_vcf": str(vep),
        "sv_vcf": str(sv),
        "expansionhunter_vcf": str(eh),
        "gauchian_json": str(gba),
        "mtdna_vcf": str(mt),
        "mtdna_annotation": "called",
        "introme_tsv": str(introme),
        "qc": {
            "pass": True,
            "failures": [],
            "sex": {"value": "female", "source": "provided", "somalier": "female", "provided": "female"},
            "contamination": {"freemix": 0.001, "max_freemix": 0.02, "pass": True},
            "coverage": {"mean": 32.1, "min_mean_coverage": 20, "pass": True},
            "reference": {"ok": True, "bam_contigs": 195, "reference_contigs": 195},
            "relatedness": "not_run",
        },
        "phenotype": {
            "age_onset": "55",
            "symptoms": "cognitive impairment, dementia, hallucinations",
            "ethnicity": "Ashkenazi Jewish",
        },
    }
    written = assess_sample(
        sample,
        load_config(),
        panel_csv=PANEL,
        outdir=tmp_path / "out",
        gene_bed=gene_bed,
        exon_bed=exon_bed,
    )
    candidates = pd.read_csv(written["candidates_tsv"], sep="\t")
    by_gene = candidates.groupby("gene")["inheritance_status"].apply(lambda values: set(values))
    assert by_gene["PINK1"] == {"AR_comphet_candidate"}
    assert "1-20652000-A-G" not in set(candidates["variant_id"].astype(str))
    assert by_gene["GBA1"] == {"risk_biallelic"}
    gba_rows = candidates[candidates["gene"] == "GBA1"]
    assert set(gba_rows["clinical_match"]) == {"matched"}
    assert set(gba_rows["phenotype_score"]) == {6}
    assert gba_rows["clinical_match_reason"].str.contains("Age of onset").all()
    pink = candidates[candidates["gene"] == "PINK1"]
    assert set(pink["clinical_match"]) == {"unmatched"}
    assert "TTN" not in set(candidates["gene"].astype(str))
    for column in (
        "incidental",
        "disposition",
        "lof_weight",
        "weighted_evidence_score",
        "brain_pext",
        "brain_expressed",
        "phase_relation",
        "phase_source",
        "statistical_phasing",
    ):
        assert column not in candidates.columns
    assert by_gene["MT-ND4"] == {"mtdna_pathogenic_candidate"}
    mito = candidates[candidates["gene"] == "MT-ND4"].iloc[0]
    assert mito["clinvar_class"] == "P/LP"
    assert "mitomap_pathogenic" in str(mito["evidence_reasons"])
    # Near-reference RFC1 (11/12) is not intermediate (floor omitted); sample is
    # already solved by PINK1 so any intermediate STR would also be suppressed.
    assert "RFC1" not in by_gene

    assert set(written) >= {"candidates_tsv", "report_html", "qc_json", "summary_tsv"}
    assert written["report_html"].name == "SYNTHETIC_SAMPLE_report.html"
    assert written["candidates_tsv"].name == "SYNTHETIC_SAMPLE_candidates.tsv"
    assert written["summary_tsv"].name == "SYNTHETIC_SAMPLE_summary.tsv"
    assert "followup_reason" in candidates.columns
    assert list(candidates.columns)[-1] == "followup_reason"

    qc = json.loads(written["qc_json"].read_text(encoding="utf-8"))
    assert qc["modules"]["avi"] == "not_assessed"
    assert qc["modules"]["mtdna_annotation"] == "called"
    assert qc["sv_status"] == "called"
    assert qc["modules"]["gatk_sv"] == "called"
    assert qc["sv"][0]["sv_status"] == "no SV"
    callsets = {item["module"]: item["callset_status"] for item in qc["callsets"]}
    assert callsets["expansionhunter"] == "STR carrier"
    report = written["report_md"].read_text(encoding="utf-8")
    assert "SYNTHETIC_SAMPLE" in report
    assert "## Sample summary" not in report
    assert "## QC" in report
    assert "pass: True" in report
    assert "sex: female (source=provided; somalier=female; provided=female)." in report
    assert "contamination: FREEMIX 0.001 (max 0.02; pass=True)." in report
    assert "coverage: mean 32.1 (min 20; pass=True)." in report
    assert "reference: ok=True; BAM contigs=195; reference contigs=195." in report
    assert "relatedness: not_run." in report
    html = written["report_html"].read_text(encoding="utf-8")
    assert "## QC" in html
    assert "FREEMIX 0.001" in html
    assert "relatedness: not_run." in html
    assert "sample_summary" not in qc
    assert "Classification: **solved**." in report
    summary = pd.read_csv(written["summary_tsv"], sep="\t").iloc[0]
    assert summary["mt_2158_genotype"] == "T"
    assert summary["mean_mlc"] == 0.72
    assert summary["mss"] == 0.72
    assert "Explained liability:" in report
    assert "## Phenotype concordance" in report
    assert "Age at onset: 55." in report
    assert "GBA1" in report.split("## Phenotype concordance", 1)[1].split("## Ranked candidates", 1)[0]
    assert qc["phenotype"]["provided"] is True
    assert qc["phenotype"]["age_onset"] == 55
    assert qc["phenotype"]["ethnicity"] == "Ashkenazi Jewish"
    assert written["report_html"].read_text(encoding="utf-8").startswith("<!DOCTYPE html>")


def test_assess_requires_sv_vcf(tmp_path):
    vep = tmp_path / "vep.vcf"
    _vep(vep)
    sample = {"sample_id": "SYNTHETIC_SAMPLE", "sex": "female", "vep_vcf": str(vep)}
    with pytest.raises(FileNotFoundError, match="sv_vcf"):
        assess_sample(sample, load_config(), panel_csv=PANEL, outdir=tmp_path / "out")
