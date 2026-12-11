import sys
from pathlib import Path
import pytest
pytest.importorskip("pandas"); pytest.importorskip("scipy")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from platelet_cv import read_proteome_table, rna_protein_concordance  # noqa: E402
import pandas as pd


def test_read_proteome_table(tmp_path):
    f = tmp_path / "prot.csv"
    f.write_text("gene,copies\nPF4,1000\nPPBP,500\nPF4,2000\n")  # PF4 dup -> max
    s = read_proteome_table(f, "gene", "copies", log=False, agg="max")
    assert s.loc["PF4"] == 2000 and s.loc["PPBP"] == 500


def test_rna_protein_concordance_positive():
    rna = pd.Series({"A": 1.0, "B": 2.0, "C": 3.0, "D": 4.0})
    prot = pd.Series({"A": 1.1, "B": 2.2, "C": 2.9, "D": 4.3, "E": 9.0})  # E only in prot
    m, s = rna_protein_concordance(rna, prot)
    assert s["n_genes"] == 4 and s["spearman_r"] > 0.9


def test_paxdb_comment_header_and_negative_abundance(tmp_path):
    f = tmp_path/'paxdb.txt'
    f.write_text('# source: PaxDb\n# units: ppm\ngene_name\tabundance\nPF4\t100\n')
    assert read_proteome_table(f, 'gene_name', 'abundance', log=False).loc['PF4'] == 100
    # Real PaxDb files prefix the column header itself with '#'
    f.write_text('#id: 4032989270\n#\n#gene_name\tstring_external_id\tabundance\nTMSB4X\t9606.1\t197220\nPF4\t9606.2\t12351\n')
    s = read_proteome_table(f, 'gene_name', 'abundance', log=False)
    assert s.loc['TMSB4X'] == 197220 and s.loc['PF4'] == 12351
    f.write_text('gene_name\tabundance\nPF4\t-1\n')
    with pytest.raises(ValueError, match='nonnegative'):
        read_proteome_table(f, 'gene_name', 'abundance')
