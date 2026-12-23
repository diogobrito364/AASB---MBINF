import pytest
from bioinf.Sequences import (
    BioSequence,
    NucleotideSequence,
    DNA_SEQ,
    RNA_SEQ,
    PROTEIN_SEQ
)

# BIOSEQUENCE CLASS TESTS

@pytest.mark.parametrize(
        "seq_class, raw_seq, expected_seq, seq_type",
        [
        (DNA_SEQ, "atcg", "ATCG", "DNA"),            # lowercase DNA normalized to uppercase
        (RNA_SEQ, "aucg", "AUCG", "RNA"),            # lowercase RNA normalized to uppercase
        (PROTEIN_SEQ, "mala", "MALA", "Protein"),    # lowercase Protein normalized to uppercase
        (DNA_SEQ, "", "", "DNA"),                    # empty DNA sequence
        (RNA_SEQ, "", "", "RNA"),                    # empty RNA sequence
        (PROTEIN_SEQ, "", "", "Protein"),            # empty Protein sequence
        ]
)
def test_biosequence_basic_methods(seq_class, raw_seq, expected_seq, seq_type):
    seq = seq_class(raw_seq)
    assert seq.sequence == expected_seq
    assert str(seq) == f"{seq_type} sequence: {expected_seq}"
    assert repr(seq) == f"{seq_class.__name__}('{expected_seq}')"
    assert len(seq) == len(expected_seq)

@pytest.mark.parametrize(
    "seq_class, invalid_input, expected_error",
    [
        (DNA_SEQ, 1234, TypeError),          # integer input raises TypeError
        (RNA_SEQ, 3.14, TypeError),          # float input raises TypeError
        (PROTEIN_SEQ, ["M", "A"], TypeError),# list input raises TypeError
        (DNA_SEQ, None, TypeError),          # None input raises TypeError
        (DNA_SEQ, "ATGU", ValueError),       # Uracil ('U') is invalid in DNA
        (DNA_SEQ, "ATGX", ValueError),       # unknown character in DNA
        (RNA_SEQ, "ATGC", ValueError),       # Thymine ('T') is invalid in RNA
        (RNA_SEQ, "AUG1", ValueError),       # numeric character in RNA
        (PROTEIN_SEQ, "MALB", ValueError),   # non-standard amino acid ('B') in Protein
        (PROTEIN_SEQ, "MA L", ValueError),   # whitespace character in Protein],
    ]
)
def test_biosequence_validation_errors(seq_class, invalid_input, expected_error):
    with pytest.raises(expected_error):
        seq_class(invalid_input)

@pytest.mark.parametrize(
    "seq_class, input_seq, expected_counts",
    [
        (DNA_SEQ, "AATTTCCCG", {"A": 2, "T": 3, "C": 3, "G": 1}),   # mixed DNA bases
        (DNA_SEQ, "", {"A": 0, "T": 0, "C": 0, "G": 0}),            # empty DNA sequence
        (RNA_SEQ, "AAUUUG", {"A": 2, "U": 3, "C": 0, "G": 1}),      # mixed RNA bases with zero count for C
        (PROTEIN_SEQ, "MAAM*", {
            "A": 2, "C": 0, "D": 0, "E": 0, "F": 0, "G": 0, "H": 0,
            "I": 0, "K": 0, "L": 0, "M": 2, "N": 0, "P": 0, "Q": 0,
            "R": 0, "S": 0, "T": 0, "V": 0, "W": 0, "Y": 0, "*": 1,
        }),                                                         # protein residue counts including stop codon
    ]
)
def test_biosequence_monomer_counts(seq_class, input_seq, expected_counts):
    assert seq_class(input_seq).monomer_counts() == expected_counts

@pytest.mark.parametrize(
    "seq_class, input_seq, motif, expected_positions",
    [
        (DNA_SEQ, "ATATATA", "ATA", [0, 2, 4]),         # overlapping motif occurrences in DNA
        (DNA_SEQ, "ATCGATCG", "cg", [2, 6]),            # case-insensitive motif search
        (RNA_SEQ, "AUAUAU", "UAU", [1, 3]),             # overlapping motif occurrences in RNA
        (PROTEIN_SEQ, "MALAMALA", "MA", [0, 4]),        # motif occurrences in Protein
        (DNA_SEQ, "ATCG", "GG", []),                    # motif not present in sequence
        (DNA_SEQ, "", "A", []),                         # search inside empty sequence
    ]
)
def test_biosequence_find_motif(seq_class, input_seq, motif, expected_positions):
    positions = seq_class(input_seq).find_motif(motif)
    assert positions == expected_positions

@pytest.mark.parametrize(
    "seq_class, invalid_motif, expected_error",
    [
        (DNA_SEQ, 123, TypeError),       # non-string motif raises TypeError
        (DNA_SEQ, "", ValueError),       # empty motif raises ValueError
        (DNA_SEQ, "ATX", ValueError),    # motif with invalid character for DNA
        (RNA_SEQ, "ATG", ValueError),    # motif with 'T' is invalid for RNA
        (PROTEIN_SEQ, "MB", ValueError), # motif with invalid amino acid for Protein
    ],
)
def test_biosequence_find_motif_errors(seq_class, invalid_motif, expected_error):
    seq = seq_class("ACGU" if seq_class is RNA_SEQ else "ACGT")
    with pytest.raises(expected_error):
        seq.find_motif(invalid_motif)

# NUCLEOTIDE SEQUENCE TESTS (DNA & RNA)

@pytest.mark.parametrize(
    "seq_class, input_sequence, expected_complement",
    [
        # DNA cases
        (DNA_SEQ, "ATGC", "TACG"),   # mixed bases
        (DNA_SEQ, "AAAA", "TTTT"),   # homopolymer A
        (DNA_SEQ, "TTTT", "AAAA"),   # homopolymer T
        (DNA_SEQ, "GCGC", "CGCG"),   # alternating GC
        (DNA_SEQ, "A", "T"),         # single base A
        (DNA_SEQ, "T", "A"),         # single base T
        (DNA_SEQ, "G", "C"),         # single base G
        (DNA_SEQ, "C", "G"),         # single base C
        (DNA_SEQ, "", ""),           # empty string
        (DNA_SEQ, "atgc", "TACG"),   # lowercase
        (DNA_SEQ, "AtGc", "TACG"),   # mixed case
        # RNA cases
        (RNA_SEQ, "AUGC", "UACG"),   # mixed bases
        (RNA_SEQ, "AAAA", "UUUU"),   # homopolymer A
        (RNA_SEQ, "UUUU", "AAAA"),   # homopolymer U
        (RNA_SEQ, "GCGC", "CGCG"),   # alternating GC
        (RNA_SEQ, "", ""),           # empty string
        (RNA_SEQ, "augc", "UACG"),   # lowercase
    ]
)
def test_complement(seq_class, input_sequence, expected_complement):
    assert seq_class(input_sequence).complement() == expected_complement

@pytest.mark.parametrize(
    "seq_class, input_sequence, expected_reverse_complement",
    [
        # DNA cases
        (DNA_SEQ, "ATGC", "GCAT"),       # mixed bases
        (DNA_SEQ, "AAAA", "TTTT"),       # homopolymer A
        (DNA_SEQ, "TTTT", "AAAA"),       # homopolymer T
        (DNA_SEQ, "GCGC", "GCGC"),       # palindromic alternating GC
        (DNA_SEQ, "GAATTC", "GAATTC"),   # palindromic restriction site
        (DNA_SEQ, "A", "T"),             # single base A
        (DNA_SEQ, "T", "A"),             # single base T
        (DNA_SEQ, "G", "C"),             # single base G
        (DNA_SEQ, "C", "G"),             # single base C
        (DNA_SEQ, "", ""),               # empty string
        (DNA_SEQ, "atgc", "GCAT"),       # lowercase
        (DNA_SEQ, "AtGc", "GCAT"),       # mixed case
        # RNA cases
        (RNA_SEQ, "AUGC", "GCAU"),       # mixed bases
        (RNA_SEQ, "AAAA", "UUUU"),       # homopolymer A
        (RNA_SEQ, "UUUU", "AAAA"),       # homopolymer U
        (RNA_SEQ, "GCGC", "GCGC"),       # palindromic alternating GC
        (RNA_SEQ, "AAACCC", "GGGUUU"),   # asymmetric sequence
        (RNA_SEQ, "", ""),               # empty string
        (RNA_SEQ, "augc", "GCAU"),       # lowercase
        (RNA_SEQ, "AuGc", "GCAU"),       # mixed case
    ],
)
def test_reverse_complement(seq_class, input_sequence, expected_reverse_complement):
    assert seq_class(input_sequence).reverse_complement() == expected_reverse_complement

@pytest.mark.parametrize(
    "seq_class, input_sequence, expected_gc_content",
    [
        # DNA cases
        (DNA_SEQ, "GCGC", 100.0),        # 100% GC content
        (DNA_SEQ, "ATAT", 0.0),          # 0% GC content
        (DNA_SEQ, "ATGC", 50.0),         # 50% GC content
        (DNA_SEQ, "ATGCG", 60.0),        # 60% GC content
        (DNA_SEQ, "G", 100.0),           # single G base
        (DNA_SEQ, "A", 0.0),             # single A base
        (DNA_SEQ, "", 0.0),              # empty string
        (DNA_SEQ, "atgc", 50.0),         # lowercase
        (DNA_SEQ, "AtGc", 50.0),         # mixed case
        # RNA cases
        (RNA_SEQ, "GCGC", 100.0),        # 100% GC content
        (RNA_SEQ, "AUAU", 0.0),          # 0% GC content
        (RNA_SEQ, "AUGC", 50.0),         # 50% GC content
        (RNA_SEQ, "AUGGCCAUUUAA", 33.33),# rounded percentage (4/12)
        (RNA_SEQ, "", 0.0),              # empty string
        (RNA_SEQ, "augc", 50.0),         # lowercase
        (RNA_SEQ, "AuGc", 50.0),         # mixed case
    ],
)
def test_gc_content(seq_class, input_sequence, expected_gc_content):
    assert seq_class(input_sequence).gc_content() == expected_gc_content

# DNA_SEQ SPECIFIC TESTS

@pytest.mark.parametrize(
    "dna_seq, expected_rna",
    [
        ("ATGGCCATT", "AUGGCCAUU"),      # standard transcription (T -> U)
        ("TTTT", "UUUU"),                # all thymines transcribed to uracils
        ("atgc", "AUGC"),                # lowercase DNA transcribed to uppercase RNA
        ("", ""),                        # empty DNA sequence
    ],
)
def test_dna_transcribe(dna_seq, expected_rna):
    rna = DNA_SEQ(dna_seq).transcribe()
    assert isinstance(rna, RNA_SEQ)
    assert rna.sequence == expected_rna

@pytest.mark.parametrize(
    "input_seq, expected_codons",
    [
        ("ATGGCCATT", ["ATG", "GCC", "ATT"]),  # exact multiple of 3
        ("ATGGCCAT", ["ATG", "GCC"]),          # 2 trailing bases ignored
        ("ATGGCCA", ["ATG", "GCC"]),           # 1 trailing base ignored
        ("ATG", ["ATG"]),                      # single codon
        ("AT", []),                            # fewer than 3 bases
        ("", []),                              # empty string
        ("atggcc", ["ATG", "GCC"]),            # lowercase input
    ]
)
def test_sequence_to_codons(input_seq, expected_codons):
    assert DNA_SEQ(input_seq).sequence_to_codons() == expected_codons

@pytest.mark.parametrize(
    "input_seq, expected_aminoacids",
    [
        ("ATG", ["M"]),                                       # start codon 
        ("TAATAGTGA", ["*", "*", "*"]),                       # all 3 stop codons
        ("TTTTTC", ["F", "F"]),                               # redundancy 
        ("ATGGCCATTTAA", ["M", "A", "I", "*"]),               # full peptide sequence
        ("atggccat", ["M", "A"]),                             # lowercase + ignores trailing bases
        ("", []),                                             # empty sequence
    ]
)
def test_codons_to_aminoacids(input_seq, expected_aminoacids):
    assert DNA_SEQ(input_seq).codons_to_aminoacids() == expected_aminoacids

@pytest.mark.parametrize(
    "input_seq, expected_frames",
    [
        ("ATGGCCATT",
            [
            ["M", "A", "I"],  # frame +1: ATG GCC ATT
            ["W", "P"],       # frame +2: TGG CCA (TT ignored)
            ["G", "H"],       # frame +3: GGC CAT (T ignored)
            ]),
        ("ATG",
            [
            ["M"],            # frame +1: ATG
            [],               # frame +2: TG (incomplete)
            [],               # frame +3: G (incomplete)
            ]),
        ("",
        [[], [], []])         # empty sequence returns 3 empty frames
    ]
)
def test_reading_frames(input_seq, expected_frames):
    assert DNA_SEQ(input_seq).reading_frames() == expected_frames

@pytest.mark.parametrize(
    "input_seq, expected_proteins",
    [
        ("GCTATGGGCCGCTAGCTG", ["MGR*"]),              # single complete protein (A M G R * L)
        ("ATGGCTTAAATGGTGTAG", ["MA*", "MV*"]),        # two separate proteins in same frame (M A * M V *)
        ("ATGGCTATGGTGTAG", ["MAMV*"]),                # nested start codon (reads from first M)
        ("TAAATGGCCTAG", ["MA*"]),                     # stop codon before start is ignored
        ("ATGGCCGGG", []),                             # start codon without stop produces no protein
        ("GCCGGGCTG", []),                             # no start or stop codons
        ("", []),                                      # empty sequence
    ],
)
def test_aminoacids_to_proteins(input_seq, expected_proteins):
    assert DNA_SEQ(input_seq).aminoacids_to_proteins() == expected_proteins

@pytest.mark.parametrize(
    "input_seq, expected_proteins",
    [
        ("ATGGCCATTGTAATGGGCCGCTGA", ["MAIVMGR*"]),    # single ORF on forward strand
        ("ATGGCTTAATTACAT", ["MA*", "M*"]),            # proteins on both forward and reverse strands
        ("ATGTAAATGTAG", ["M*"]),                      # duplicate proteins removed
        ("TTACAT", ["M*"]),                            # protein only on reverse strand
        ("GCGCGCGCGCGC", []),                          # no complete ORFs
        ("", []),                                      # empty sequence
    ]
)
def test_all_proteins(input_seq, expected_proteins):
    assert DNA_SEQ(input_seq).all_proteins() == expected_proteins

# RNA_SEQ SPECIFIC TESTS

@pytest.mark.parametrize(
    "rna_seq, expected_dna",
    [
        ("AUGGCCAUU", "ATGGCCATT"),      # standard reverse transcription (U -> T)
        ("UUUU", "TTTT"),                # all uracils converted to thymines
        ("augc", "ATGC"),                # lowercase RNA converted to uppercase DNA
        ("", ""),                        # empty RNA sequence
    ],
)
def test_rna_reverse_transcribe(rna_seq, expected_dna):
    dna = RNA_SEQ(rna_seq).reverse_transcribe()
    assert isinstance(dna, DNA_SEQ)
    assert dna.sequence == expected_dna


@pytest.mark.parametrize(
    "rna_seq, expected_protein",
    [
        ("AUGGCCAUUUAA", "MAI*"),        # standard RNA translation into Protein
        ("AUGGCCAU", "MA"),              # incomplete trailing codon ignored
        ("", ""),                        # empty RNA sequence
    ],
)
def test_rna_translate(rna_seq, expected_protein):
    protein = RNA_SEQ(rna_seq).translate()
    assert isinstance(protein, PROTEIN_SEQ)
    assert protein.sequence == expected_protein