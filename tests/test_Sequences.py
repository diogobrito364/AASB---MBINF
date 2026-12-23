import pytest
from bioinf.Sequences import (
    DNA_SEQ,
    RNA_SEQ,
    PROTEIN_SEQ,
)

# TESTES DA CLASSE BIOSEQUENCE


@pytest.mark.parametrize(
    "classe_seq, seq_bruta, seq_esperada, tipo_seq",
    [
        (DNA_SEQ, "atcg", "ATCG", "DNA"),            # DNA em minúsculas normalizado para maiúsculas
        (RNA_SEQ, "aucg", "AUCG", "RNA"),            # RNA em minúsculas normalizado para maiúsculas
        (PROTEIN_SEQ, "mala", "MALA", "Protein"),    # proteína em minúsculas normalizada para maiúsculas
        (DNA_SEQ, "", "", "DNA"),                    # sequência de DNA vazia
        (RNA_SEQ, "", "", "RNA"),                    # sequência de RNA vazia
        (PROTEIN_SEQ, "", "", "Protein"),            # sequência proteica vazia
    ],
)
def test_biosequence_metodos_basicos(classe_seq, seq_bruta, seq_esperada, tipo_seq):
    seq = classe_seq(seq_bruta)
    assert seq.sequence == seq_esperada
    assert str(seq) == f"{tipo_seq} sequence: {seq_esperada}"
    assert repr(seq) == f"{classe_seq.__name__}('{seq_esperada}')"
    assert len(seq) == len(seq_esperada)


@pytest.mark.parametrize(
    "classe_seq, entrada_invalida, erro_esperado",
    [
        (DNA_SEQ, 1234, TypeError),            # inteiro levanta TypeError
        (RNA_SEQ, 3.14, TypeError),            # float levanta TypeError
        (PROTEIN_SEQ, ["M", "A"], TypeError),  # lista levanta TypeError
        (DNA_SEQ, None, TypeError),            # None levanta TypeError
        (DNA_SEQ, "ATGU", ValueError),         # uracilo ('U') inválido em DNA
        (DNA_SEQ, "ATGX", ValueError),         # caráter desconhecido em DNA
        (RNA_SEQ, "ATGC", ValueError),         # timina ('T') inválida em RNA
        (RNA_SEQ, "AUG1", ValueError),         # caráter numérico em RNA
        (PROTEIN_SEQ, "MALB", ValueError),     # aminoácido não padrão ('B') em proteína
        (PROTEIN_SEQ, "MA L", ValueError),     # espaço em branco em proteína
    ],
)
def test_biosequence_erros_validacao(classe_seq, entrada_invalida, erro_esperado):
    with pytest.raises(erro_esperado):
        classe_seq(entrada_invalida)


@pytest.mark.parametrize(
    "classe_seq, seq_entrada, contagens_esperadas",
    [
        (DNA_SEQ, "AATTTCCCG", {"A": 2, "T": 3, "C": 3, "G": 1}),   # bases mistas de DNA
        (DNA_SEQ, "", {"A": 0, "T": 0, "C": 0, "G": 0}),            # sequência de DNA vazia
        (RNA_SEQ, "AAUUUG", {"A": 2, "U": 3, "C": 0, "G": 1}),      # bases mistas de RNA com zero em C
        (PROTEIN_SEQ, "MAAM*", {
            "A": 2, "C": 0, "D": 0, "E": 0, "F": 0, "G": 0, "H": 0,
            "I": 0, "K": 0, "L": 0, "M": 2, "N": 0, "P": 0, "Q": 0,
            "R": 0, "S": 0, "T": 0, "V": 0, "W": 0, "Y": 0, "*": 1,
        }),                                                         # contagem de resíduos incluindo codão stop
    ],
)
def test_biosequence_contagem_monomeros(classe_seq, seq_entrada, contagens_esperadas):
    assert classe_seq(seq_entrada).monomer_counts() == contagens_esperadas


@pytest.mark.parametrize(
    "classe_seq, seq_entrada, motif, posicoes_esperadas",
    [
        (DNA_SEQ, "ATATATA", "ATA", [0, 2, 4]),         # ocorrências sobrepostas em DNA
        (DNA_SEQ, "ATCGATCG", "cg", [2, 6]),            # pesquisa insensível a maiúsculas/minúsculas
        (RNA_SEQ, "AUAUAU", "UAU", [1, 3]),             # ocorrências sobrepostas em RNA
        (PROTEIN_SEQ, "MALAMALA", "MA", [0, 4]),        # ocorrências em proteína
        (DNA_SEQ, "ATCG", "GG", []),                    # motif ausente na sequência
        (DNA_SEQ, "ATG", "ATGC", []),                   # motif maior do que a sequência
        (DNA_SEQ, "", "A", []),                         # pesquisa em sequência vazia
    ],
)
def test_biosequence_find_motif(classe_seq, seq_entrada, motif, posicoes_esperadas):
    posicoes = classe_seq(seq_entrada).find_motif(motif)
    assert posicoes == posicoes_esperadas


@pytest.mark.parametrize(
    "classe_seq, motif_invalido, erro_esperado",
    [
        (DNA_SEQ, 123, TypeError),        # motif não string levanta TypeError
        (DNA_SEQ, "", ValueError),        # motif vazio levanta ValueError
        (DNA_SEQ, "ATX", ValueError),     # motif com caráter inválido para DNA
        (RNA_SEQ, "ATG", ValueError),     # motif com 'T' inválido para RNA
        (PROTEIN_SEQ, "MB", ValueError),  # motif com aminoácido inválido para proteína
    ],
)
def test_biosequence_find_motif_erros(classe_seq, motif_invalido, erro_esperado):
    seq = classe_seq("ACGU" if classe_seq is RNA_SEQ else "ACGT")
    with pytest.raises(erro_esperado):
        seq.find_motif(motif_invalido)


# TESTES DE SEQUÊNCIAS DE NUCLEÓTIDOS (DNA E RNA)


@pytest.mark.parametrize(
    "classe_seq, seq_entrada, complemento_esperado",
    [
        # Casos de DNA
        (DNA_SEQ, "ATGC", "TACG"),   # bases mistas
        (DNA_SEQ, "AAAA", "TTTT"),   # homopolímero A
        (DNA_SEQ, "TTTT", "AAAA"),   # homopolímero T
        (DNA_SEQ, "GCGC", "CGCG"),   # alternância GC
        (DNA_SEQ, "A", "T"),         # base única A
        (DNA_SEQ, "T", "A"),         # base única T
        (DNA_SEQ, "G", "C"),         # base única G
        (DNA_SEQ, "C", "G"),         # base única C
        (DNA_SEQ, "", ""),           # string vazia
        (DNA_SEQ, "atgc", "TACG"),   # minúsculas
        (DNA_SEQ, "AtGc", "TACG"),   # maiúsculas e minúsculas mistas
        # Casos de RNA
        (RNA_SEQ, "AUGC", "UACG"),   # bases mistas
        (RNA_SEQ, "AAAA", "UUUU"),   # homopolímero A
        (RNA_SEQ, "UUUU", "AAAA"),   # homopolímero U
        (RNA_SEQ, "GCGC", "CGCG"),   # alternância GC
        (RNA_SEQ, "A", "U"),         # base única A
        (RNA_SEQ, "U", "A"),         # base única U
        (RNA_SEQ, "", ""),           # string vazia
        (RNA_SEQ, "augc", "UACG"),   # minúsculas
    ],
)
def test_complemento(classe_seq, seq_entrada, complemento_esperado):
    assert classe_seq(seq_entrada).complement() == complemento_esperado


@pytest.mark.parametrize(
    "classe_seq, seq_entrada, rev_comp_esperado",
    [
        # Casos de DNA
        (DNA_SEQ, "ATGC", "GCAT"),       # bases mistas
        (DNA_SEQ, "AAAA", "TTTT"),       # homopolímero A
        (DNA_SEQ, "TTTT", "AAAA"),       # homopolímero T
        (DNA_SEQ, "GCGC", "GCGC"),       # alternância GC palindrómica
        (DNA_SEQ, "GAATTC", "GAATTC"),   # local de restrição EcoRI palindrómico
        (DNA_SEQ, "A", "T"),             # base única A
        (DNA_SEQ, "T", "A"),             # base única T
        (DNA_SEQ, "G", "C"),             # base única G
        (DNA_SEQ, "C", "G"),             # base única C
        (DNA_SEQ, "", ""),               # string vazia
        (DNA_SEQ, "atgc", "GCAT"),       # minúsculas
        (DNA_SEQ, "AtGc", "GCAT"),       # maiúsculas e minúsculas mistas
        # Casos de RNA
        (RNA_SEQ, "AUGC", "GCAU"),       # bases mistas
        (RNA_SEQ, "AAAA", "UUUU"),       # homopolímero A
        (RNA_SEQ, "UUUU", "AAAA"),       # homopolímero U
        (RNA_SEQ, "GCGC", "GCGC"),       # alternância GC palindrómica
        (RNA_SEQ, "AAACCC", "GGGUUU"),   # sequência assimétrica
        (RNA_SEQ, "A", "U"),             # base única A
        (RNA_SEQ, "", ""),               # string vazia
        (RNA_SEQ, "augc", "GCAU"),       # minúsculas
        (RNA_SEQ, "AuGc", "GCAU"),       # maiúsculas e minúsculas mistas
    ],
)
def test_complemento_inverso(classe_seq, seq_entrada, rev_comp_esperado):
    assert classe_seq(seq_entrada).reverse_complement() == rev_comp_esperado


@pytest.mark.parametrize(
    "classe_seq, seq_entrada, gc_esperado",
    [
        # Casos de DNA
        (DNA_SEQ, "GCGC", 100.0),          # 100% de conteúdo GC
        (DNA_SEQ, "ATAT", 0.0),            # 0% de conteúdo GC
        (DNA_SEQ, "ATGC", 50.0),           # 50% de conteúdo GC
        (DNA_SEQ, "ATGCG", 60.0),          # 60% de conteúdo GC
        (DNA_SEQ, "G", 100.0),             # base única G
        (DNA_SEQ, "A", 0.0),               # base única A
        (DNA_SEQ, "", 0.0),                # string vazia
        (DNA_SEQ, "atgc", 50.0),           # minúsculas
        (DNA_SEQ, "AtGc", 50.0),           # maiúsculas e minúsculas mistas
        # Casos de RNA
        (RNA_SEQ, "GCGC", 100.0),          # 100% de conteúdo GC
        (RNA_SEQ, "AUAU", 0.0),            # 0% de conteúdo GC
        (RNA_SEQ, "AUGC", 50.0),           # 50% de conteúdo GC
        (RNA_SEQ, "AUGGCCAUUUAA", 33.33),  # percentagem arredondada (4/12)
        (RNA_SEQ, "G", 100.0),             # base única G
        (RNA_SEQ, "A", 0.0),               # base única A
        (RNA_SEQ, "", 0.0),                # string vazia
        (RNA_SEQ, "augc", 50.0),           # minúsculas
        (RNA_SEQ, "AuGc", 50.0),           # maiúsculas e minúsculas mistas
    ],
)
def test_conteudo_gc(classe_seq, seq_entrada, gc_esperado):
    assert classe_seq(seq_entrada).gc_content() == gc_esperado


# TESTES ESPECÍFICOS DE DNA_SEQ


@pytest.mark.parametrize(
    "seq_dna, rna_esperado",
    [
        ("ATGGCCATT", "AUGGCCAUU"),   # transcrição padrão (T -> U)
        ("TTTT", "UUUU"),             # todas as timinas convertidas em uracilos
        ("atgc", "AUGC"),             # DNA em minúsculas transcrito para RNA em maiúsculas
        ("", ""),                     # sequência de DNA vazia
    ],
)
def test_transcrever_dna(seq_dna, rna_esperado):
    rna = DNA_SEQ(seq_dna).transcribe()
    assert isinstance(rna, RNA_SEQ)
    assert rna.sequence == rna_esperado


@pytest.mark.parametrize(
    "seq_entrada, codoes_esperados",
    [
        ("ATGGCCATT", ["ATG", "GCC", "ATT"]),  # múltiplo exato de 3
        ("ATGGCCAT", ["ATG", "GCC"]),          # 2 bases finais ignoradas
        ("ATGGCCA", ["ATG", "GCC"]),           # 1 base final ignorada
        ("ATG", ["ATG"]),                      # codão único
        ("AT", []),                            # menos de 3 bases
        ("", []),                              # string vazia
        ("atggcc", ["ATG", "GCC"]),            # entrada em minúsculas
    ],
)
def test_sequencia_para_codoes(seq_entrada, codoes_esperados):
    assert DNA_SEQ(seq_entrada).sequence_to_codons() == codoes_esperados


@pytest.mark.parametrize(
    "seq_entrada, aminoacidos_esperados",
    [
        ("ATG", ["M"]),                           # codão de iniciação
        ("TAATAGTGA", ["*", "*", "*"]),           # todos os 3 codões stop
        ("TTTTTC", ["F", "F"]),                   # redundância do código genético
        ("ATGGCCATTTAA", ["M", "A", "I", "*"]),   # sequência peptídica completa
        ("atggccat", ["M", "A"]),                 # minúsculas e bases finais ignoradas
        ("", []),                                 # sequência vazia
    ],
)
def test_codoes_para_aminoacidos(seq_entrada, aminoacidos_esperados):
    assert DNA_SEQ(seq_entrada).codons_to_aminoacids() == aminoacidos_esperados


@pytest.mark.parametrize(
    "seq_entrada, frames_esperados",
    [
        (
            "ATGGCCATT",
            [
                ["M", "A", "I"],  # grelha +1: ATG GCC ATT
                ["W", "P"],       # grelha +2: TGG CCA (TT ignorado)
                ["G", "H"],       # grelha +3: GGC CAT (T ignorado)
            ],
        ),
        (
            "ATG",
            [
                ["M"],            # grelha +1: ATG
                [],               # grelha +2: TG (incompleto)
                [],               # grelha +3: G (incompleto)
            ],
        ),
        ("", [[], [], []]),       # sequência vazia devolve 3 grelhas vazias
    ],
)
def test_grelhas_leitura(seq_entrada, frames_esperados):
    assert DNA_SEQ(seq_entrada).reading_frames() == frames_esperados


@pytest.mark.parametrize(
    "seq_entrada, proteinas_esperadas",
    [
        ("GCTATGGGCCGCTAGCTG", ["MGR*"]),         # uma proteína completa (A M G R * L)
        ("ATGGCTTAAATGGTGTAG", ["MA*", "MV*"]),   # duas proteínas separadas na mesma grelha
        ("ATGGCTATGGTGTAG", ["MAMV*"]),           # codão de iniciação interno (lê a partir do primeiro M)
        ("TAAATGGCCTAG", ["MA*"]),                # codão stop antes do início é ignorado
        ("ATGGCCGGG", []),                        # início sem codão stop não gera proteína
        ("GCCGGGCTG", []),                        # sem codões de início ou stop
        ("", []),                                 # sequência vazia
    ],
)
def test_aminoacidos_para_proteinas(seq_entrada, proteinas_esperadas):
    assert DNA_SEQ(seq_entrada).aminoacids_to_proteins() == proteinas_esperadas


@pytest.mark.parametrize(
    "seq_entrada, proteinas_esperadas",
    [
        ("ATGGCCATTGTAATGGGCCGCTGA", ["MAIVMGR*"]),   # uma ORF na cadeia direta
        ("ATGGCTTAATTACAT", ["MA*", "M*"]),           # proteínas na cadeia direta e na reversa
        ("ATGTAAATGTAG", ["M*"]),                     # remoção de proteínas duplicadas
        ("ATGTTATAAATGGCTTGA", ["MA*", "ML*"]),       # desempate alfabético com igual comprimento
        ("TTACAT", ["M*"]),                           # proteína apenas na cadeia reversa
        ("GCGCGCGCGCGC", []),                         # sem ORFs completas
        ("", []),                                     # sequência vazia
    ],
)
def test_todas_proteinas(seq_entrada, proteinas_esperadas):
    assert DNA_SEQ(seq_entrada).all_proteins() == proteinas_esperadas


# TESTES ESPECÍFICOS DE RNA_SEQ


@pytest.mark.parametrize(
    "seq_rna, dna_esperado",
    [
        ("AUGGCCAUU", "ATGGCCATT"),   # transcrição reversa padrão (U -> T)
        ("UUUU", "TTTT"),             # todos os uracilos convertidos em timinas
        ("augc", "ATGC"),             # RNA em minúsculas convertido para DNA em maiúsculas
        ("", ""),                     # sequência de RNA vazia
    ],
)
def test_transcrever_reverso_rna(seq_rna, dna_esperado):
    dna = RNA_SEQ(seq_rna).reverse_transcribe()
    assert isinstance(dna, DNA_SEQ)
    assert dna.sequence == dna_esperado


@pytest.mark.parametrize(
    "seq_rna, proteina_esperada",
    [
        ("AUGGCCAUUUAA", "MAI*"),   # tradução padrão de RNA para proteína
        ("auggccauuuaa", "MAI*"),   # RNA em minúsculas traduzido para proteína em maiúsculas
        ("AUGGCCAU", "MA"),         # codão final incompleto ignorado
        ("", ""),                   # sequência de RNA vazia
    ],
)
def test_traduzir_rna(seq_rna, proteina_esperada):
    proteina = RNA_SEQ(seq_rna).translate()
    assert isinstance(proteina, PROTEIN_SEQ)
    assert proteina.sequence == proteina_esperada

