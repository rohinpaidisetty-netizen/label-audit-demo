"""Gene-to-drug rules for the genome cross-check."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "web"))

import genome  # noqa: E402

NCBI = ('"aac(6\')-Ib,blaKPC-2,blaOXA=MISTRANSLATION,blaSHV-12,gyrA_S83I=POINT,'
        'parC_S80I=POINT,mph(A)=PARTIAL_END_OF_CONTIG"')


def test_reads_ncbi_genotype_strings():
    genes = genome.tokens(NCBI)
    assert "blaKPC-2" in genes and "gyrA_S83I=POINT" in genes
    # Broken or partial genes don't count as present.
    assert not any(g.startswith(("blaOXA", "mph(A)")) for g in genes)


def test_carbapenemase_predicts_carbapenem_failure():
    genes = genome.tokens(NCBI)
    assert genome.predicting(genes, "meropenem") == ["blaKPC-2"]
    assert genome.predicting(genes, "Meropenem") == ["blaKPC-2"]


def test_oxa48_is_left_out_on_purpose():
    assert genome.predicting({"blaOXA-48"}, "meropenem") == []


def test_ctxm_variants_are_matched_exactly():
    assert genome.predicting({"blaCTX-M-150"}, "ceftazidime") == []
    assert genome.predicting({"blaCTX-M-15"}, "ceftazidime") == ["blaCTX-M-15"]
    assert genome.predicting({"blaCTX-M-14"}, "cefotaxime") == ["blaCTX-M-14"]


def test_fluoroquinolones_need_two_qrdr_mutations():
    assert genome.predicting({"gyrA_S83L=POINT"}, "ciprofloxacin") == []
    two = {"gyrA_S83L=POINT", "parC_S80I=POINT"}
    assert genome.predicting(two, "ciprofloxacin") == ["gyrA_S83L", "parC_S80I"]


def test_load_accepts_ncbi_and_simple_files(tmp_path):
    tsv = tmp_path / "pd.tsv"
    tsv.write_text("biosample_acc\tAMR_genotypes\nSAMN1\tblaNDM-1,armA\n")
    csv_ = tmp_path / "simple.csv"
    csv_.write_text('BioSample,genes\nSAMN2,"rmtB1;aac(3)-IIa"\n')
    assert genome.load(tsv) == {"SAMN1": {"blaNDM-1", "armA"}}
    assert genome.predicting(genome.load(csv_)["SAMN2"], "gentamicin") == ["aac(3)-IIa", "rmtB1"]
