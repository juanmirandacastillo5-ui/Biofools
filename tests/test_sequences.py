import pytest
from core import sequences as sq


def test_clean_fasta_and_numbers():
    text = ">seq1 prueba\n1 atgc atgc\n9 NNnn\n>otra\nGGGG"
    assert sq.clean_sequence(text) == "ATGCATGCNNNN"


def test_clean_rna_to_dna():
    assert sq.clean_sequence("AUGGCC") == "ATGGCC"


def test_clean_rejects_invalid():
    with pytest.raises(ValueError):
        sq.clean_sequence("ATGXZ1")  # X y Z no son IUPAC de ADN


def test_reverse_complement():
    assert sq.reverse_complement("ATGC") == "GCAT"
    assert sq.reverse_complement("AAACCCGGGTTT") == "AAACCCGGGTTT"


def test_gc_content():
    assert sq.gc_content("GGCC") == 100.0
    assert sq.gc_content("ATAT") == 0.0
    assert sq.gc_content("ATGC") == 50.0


def test_translate_basic():
    assert sq.translate("ATGGCCTAA") == "MA*"
    assert sq.translate("CATGGCC", frame=2) == "MA"


def test_translate_standard_vs_bacterial_same_for_common_codons():
    assert sq.translate("ATGAAATTTGGGTAA", 1, 11) == "MKFG*"


def test_find_orf_forward_coordinates():
    seq = "CCATGAAATTTGGGTAACC"
    orfs = sq.find_orfs(seq, min_aa=1)
    assert len(orfs) == 1
    o = orfs[0]
    assert (o.strand, o.start, o.end) == ("+", 3, 17)
    assert o.protein == "MKFG"
    assert o.length_aa == 4


def test_find_orf_reverse_strand_coordinates():
    seq = sq.reverse_complement("CCATGAAATTTGGGTAACC")
    orfs = sq.find_orfs(seq, min_aa=1)
    assert len(orfs) == 1
    o = orfs[0]
    assert o.strand == "-"
    assert (o.start, o.end) == (3, 17)  # misma región, en coordenadas de la hebra directa
    assert o.protein == "MKFG"


def test_find_orf_respects_min_length():
    seq = "CCATGAAATTTGGGTAACC"
    assert sq.find_orfs(seq, min_aa=5) == []


def test_alternative_start_codons():
    seq = "CCGTGAAATTTGGGTAACC"  # GTG como inicio
    assert sq.find_orfs(seq, min_aa=1, table=11) == []
    alt = sq.find_orfs(seq, min_aa=1, table=11, use_table_starts=True)
    assert len(alt) == 1
    assert alt[0].start_codon == "GTG"
    assert alt[0].protein.startswith("M")


def test_orf_requires_stop_codon():
    assert sq.find_orfs("CCATGAAATTTGGG", min_aa=1) == []


def test_six_frames_keys():
    out = sq.translate_six_frames("ATGAAATTTGGGTAA")
    assert set(out) == {"+1", "+2", "+3", "-1", "-2", "-3"}
