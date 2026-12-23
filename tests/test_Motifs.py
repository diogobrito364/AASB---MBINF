from math import log2
import pytest
from bioinf.Motifs import (
    iub_para_regex,
    procurar_padrao,
    prosite_para_regex,
    procurar_prosite,
    enzima_para_regex,
    posicoes_corte,
    fragmentar_dna,
    PWM,
    PSSM,
)

# TESTES DE CÓDIGOS IUB E PROCURA DE PADRÕES DE DNA


@pytest.mark.parametrize(
    "padrao, regex_esperada",
    [
        ("ARY", "A[GA][CT]"),                                                     # mistura de códigos exatos e ambíguos
        ("ary", "A[GA][CT]"),                                                     # minúsculas convertidas para maiúsculas
        ("RYMKSWBDHVN", "[GA][CT][AC][GT][GC][AT][CGT][AGT][ACT][ACG][ACGT]"),    # todos os 11 códigos IUB
        ("ATCG", "ATCG"),                                                         # bases de DNA sem ambiguidade
        ("A", "A"),                                                               # base única
        ("N", "[ACGT]"),                                                          # código curinga único
    ],
)
def test_iub_para_regex(padrao, regex_esperada):
    assert iub_para_regex(padrao) == regex_esperada


@pytest.mark.parametrize(
    "padrao_invalido",
    [
        "",      # padrão vazio
        "AXZ",   # carateres desconhecidos
        "AUG",   # uracilo (RNA) inválido no mapa IUB de DNA
        "A G",   # espaço no meio do padrão
    ],
)
def test_iub_para_regex_erros(padrao_invalido):
    with pytest.raises(ValueError):
        iub_para_regex(padrao_invalido)


@pytest.mark.parametrize(
    "seq, padrao, correspondencias_esperadas",
    [
        ("AATTTAGTTGAC", "WTT", [(1, "ATT"), (2, "TTT")]),   # ocorrências ambíguas sobrepostas
        ("aatttagttgac", "wtt", [(1, "ATT"), (2, "TTT")]),   # sequência e padrão em minúsculas
        ("AAAA", "AA", [(0, "AA"), (1, "AA"), (2, "AA")]),   # ocorrências exatas sobrepostas
        ("GGGG", "ATG", []),                                 # padrão ausente
        ("AT", "ATGC", []),                                  # padrão maior do que a sequência
        ("A", "A", [(0, "A")]),                              # correspondência exata de tamanho 1
        ("T", "W", [(0, "T")]),                              # correspondência ambígua de tamanho 1
    ],
)
def test_procurar_padrao(seq, padrao, correspondencias_esperadas):
    assert procurar_padrao(seq, padrao) == correspondencias_esperadas


@pytest.mark.parametrize(
    "seq, padrao",
    [
        ("", "ATG"),     # sequência vazia
        ("ATGC", ""),    # padrão vazio
        ("", ""),        # ambos vazios
        ("ATGC", "AX"),  # base inválida no padrão
    ],
)
def test_procurar_padrao_erros(seq, padrao):
    with pytest.raises(ValueError):
        procurar_padrao(seq, padrao)


# TESTES DE PADRÕES PROSITE


@pytest.mark.parametrize(
    "padrao, regex_esperada",
    [
        ("[AC]-x-V-x(4)-{ED}", "[AC].V.{4}[^ED]"),   # sintaxe PROSITE padrão
        ("<M - X(2,3) - G>", "^M.{2,3}G$"),          # âncoras, X maiúsculo, intervalo e espaços
        ("N-{P}-[ST]-{P}", "N[^P][ST][^P]"),         # motif de N-glicosilação
        ("A", "A"),                                  # aminoácido único
        ("x", "."),                                  # curinga único
    ],
)
def test_prosite_para_regex(padrao, regex_esperada):
    assert prosite_para_regex(padrao) == regex_esperada


@pytest.mark.parametrize(
    "padrao_invalido",
    [
        "",       # padrão vazio
        "   ",    # apenas espaços
        "\t\n",   # apenas tabulação e quebra de linha
    ],
)
def test_prosite_para_regex_erros(padrao_invalido):
    with pytest.raises(ValueError):
        prosite_para_regex(padrao_invalido)


@pytest.mark.parametrize(
    "seq, padrao, correspondencias_esperadas",
    [
        ("MAVVVVTED", "[AC]-x-V-x(2)-{ED}", [(1, "AVVVVT")]),   # correspondência padrão
        ("mavvvvted", "[AC]-x-V-x(2)-{ED}", [(1, "AVVVVT")]),   # sequência em minúsculas
        ("AAAA", "A-A", [(0, "AA"), (1, "AA"), (2, "AA")]),     # ocorrências sobrepostas
        ("AANASGP", "N-{P}-[ST]-{P}", [(2, "NASG")]),           # correspondência de N-glicosilação
        ("AANPSGP", "N-{P}-[ST]-{P}", []),                      # prolina excluída impede correspondência
        ("GGGG", "M-A", []),                                    # padrão ausente
        ("MAVV", "<M-A", [(0, "MA")]),                          # âncora N-terminal com correspondência
        ("AMMA", "<M-A", []),                                   # âncora N-terminal sem correspondência
        ("MAVV", "V-V>", [(2, "VV")]),                          # âncora C-terminal com correspondência
        ("VVMA", "V-V>", []),                                   # âncora C-terminal sem correspondência
        ("M", "M", [(0, "M")]),                                 # resíduo único
    ],
)
def test_procurar_prosite(seq, padrao, correspondencias_esperadas):
    assert procurar_prosite(seq, padrao) == correspondencias_esperadas


@pytest.mark.parametrize(
    "seq, padrao",
    [
        ("AAA", "[AC"),  # regex inválida por parêntese reto por fechar
        ("", "M-A"),     # sequência vazia
        ("MA", ""),      # padrão vazio
        ("MA", "   "),   # padrão apenas com espaços
    ],
)
def test_procurar_prosite_erros(seq, padrao):
    with pytest.raises(ValueError):
        procurar_prosite(seq, padrao)


# TESTES DE ENZIMAS DE RESTRIÇÃO E FRAGMENTAÇÃO


@pytest.mark.parametrize(
    "enzima, resultado_esperado",
    [
        ("G^AMTV", ("GA[AC]T[ACG]", 1)),   # enzima de restrição com ambiguidades
        ("G^AATTC", ("GAATTC", 1)),         # local de reconhecimento EcoRI
        ("G^GATCC", ("GGATCC", 1)),         # local de reconhecimento BamHI
        ("A^AGCTT", ("AAGCTT", 1)),         # local de reconhecimento HindIII
        ("g^aattc", ("GAATTC", 1)),         # enzima em minúsculas normalizada
        ("^ACGT", ("ACGT", 0)),             # corte no início do local
        ("ACGT^", ("ACGT", 4)),             # corte no fim do local
    ],
)
def test_enzima_para_regex(enzima, resultado_esperado):
    assert enzima_para_regex(enzima) == resultado_esperado


@pytest.mark.parametrize(
    "enzima_invalida",
    [
        "",          # padrão vazio
        "^",         # apenas marcador de corte (local vazio)
        "GAATTC",    # falta marcador de corte
        "G^AA^TTC",  # múltiplos marcadores de corte
        "G^XATC",    # base inválida no padrão da enzima
    ],
)
def test_enzima_para_regex_erros(enzima_invalida):
    with pytest.raises(ValueError):
        enzima_para_regex(enzima_invalida)


@pytest.mark.parametrize(
    "seq, enzima, cortes_esperados",
    [
        ("TAAGACTGAAT", "G^AMTV", [4]),             # corte único com ambiguidade
        ("AAGAATTCCGAATTCG", "G^AATTC", [3, 10]),   # múltiplos cortes EcoRI
        ("aagaattccgaattcg", "G^AATTC", [3, 10]),   # sequência em minúsculas
        ("AAA", "A^A", [1, 2]),                     # locais de corte sobrepostos
        ("AAAAAA", "G^AATTC", []),                  # sem local de restrição
        ("GAATTC", "^GAATTC", [0]),                 # corte no índice 0
        ("GAATTC", "GAATTC^", [6]),                 # corte no índice final
    ],
)
def test_posicoes_corte(seq, enzima, cortes_esperados):
    assert posicoes_corte(seq, enzima) == cortes_esperados


@pytest.mark.parametrize(
    "seq, enzima",
    [
        ("", "G^AATTC"),     # sequência vazia
        ("ATGC", "GAATTC"),  # falta marcador de corte
        ("ATGC", "G^X"),     # base inválida na enzima
    ],
)
def test_posicoes_corte_erros(seq, enzima):
    with pytest.raises(ValueError):
        posicoes_corte(seq, enzima)


@pytest.mark.parametrize(
    "seq, enzima, fragmentos_esperados",
    [
        ("taagactgaat", "G^AMTV", ["TAAG", "ACTGAAT"]),                 # minúsculas convertidas para maiúsculas
        ("AAGAATTCCGAATTCG", "G^AATTC", ["AAG", "AATTCCG", "AATTCG"]),  # múltiplos fragmentos EcoRI
        ("AAA", "A^A", ["A", "A", "A"]),                                # cortes sobrepostos
        ("aaaaaa", "G^AATTC", ["AAAAAA"]),                              # sequência sem corte em maiúsculas
        ("ACGT", "^ACGT", ["ACGT"]),                                    # corte no início devolve um fragmento
        ("ACGT", "ACGT^", ["ACGT"]),                                    # corte no fim devolve um fragmento
        ("A", "A^", ["A"]),                                             # sequência de base única
    ],
)
def test_fragmentar_dna(seq, enzima, fragmentos_esperados):
    fragmentos = fragmentar_dna(seq, enzima)
    assert fragmentos == fragmentos_esperados
    assert "".join(fragmentos) == seq.upper()


@pytest.mark.parametrize(
    "seq, enzima",
    [
        ("", "G^AATTC"),   # sequência vazia
        ("ACGT", "ACGT"),  # falta marcador de corte
        ("ACGT", "G^X"),   # base inválida na enzima
    ],
)
def test_fragmentar_dna_erros(seq, enzima):
    with pytest.raises(ValueError):
        fragmentar_dna(seq, enzima)


# TESTES DA CLASSE PWM


@pytest.mark.parametrize(
    "seqs, pseudocount",
    [
        ([], 1),              # lista de sequências vazia
        ([""], 1),            # lista com string vazia
        (["", ""], 1),        # lista com várias strings vazias
        (["AA", "A"], 1),     # sequências desalinhadas (comprimentos diferentes)
        (["AA"], -0.1),       # pseudocontagem negativa
    ],
)
def test_pwm_init_erros(seqs, pseudocount):
    with pytest.raises(ValueError):
        PWM(seqs, pseudocount=pseudocount)


@pytest.mark.parametrize(
    "seqs, pseudocount, alfabeto, consulta, prob_esperada",
    [
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "AA", 0.25),                         # consulta padrão de DNA
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "aa", 0.25),                         # consulta em minúsculas
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "CT", 0.0625),                       # motif menos frequente
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "CG", 0.03125),                      # combinação de bases não observada
        (["ATTG", "ATCG", "ATTC", "ACTC"], 0.5, "ACGT", "ATTG", 245 / 2304),       # exemplo calculado à mão (~0.1063)
        (["A"], 1, "ACGT", "A", 0.4),                                              # motif de tamanho 1
        (["AA", "AT"], 0, "ACGT", "AA", 0.5),                                      # pseudocontagem 0 com motif observado
        (["AA", "AT"], 0, "ACGT", "CA", 0.0),                                      # pseudocontagem 0 com base não observada
        (["AU", "AC"], 1, "aucg", "AU", 6 / 36),                                   # alfabeto RNA personalizado em minúsculas
        (["MK", "MK"], 1, "ACDEFGHIKLMNPQRSTVWY", "MK", 9 / 484),                  # alfabeto proteico de 20 aminoácidos
    ],
)
def test_pwm_prob_seq(seqs, pseudocount, alfabeto, consulta, prob_esperada):
    pwm = PWM(seqs, pseudocount=pseudocount, alfabet=alfabeto)
    assert alfabeto[0].upper() in repr(pwm)
    assert pwm.prob_seq(consulta) == pytest.approx(prob_esperada)


@pytest.mark.parametrize(
    "seqs, pseudocount, seq, melhores_esperadas",
    [
        (["AA", "AA", "AA", "CT"], 1, "GTAA", ["AA"]),                  # melhor subsequência única
        (["AA", "AA", "AA", "CT"], 1, "gtaa", ["AA"]),                  # sequência-alvo em minúsculas
        (["AA", "AA", "AA", "CT"], 1, "CT", ["CT"]),                    # sequência com o tamanho exato do motif
        (["ATTG", "ATCG", "ATTC", "ACTC"], 0.5, "CAATTGTT", ["ATTG"]),  # pesquisa com perfil de 4 bases
        (["AT", "GC"], 1, "ATGC", ["AT", "GC"]),                        # empate devolve todas as melhores subsequências
        (["A"], 1, "TCA", ["A"]),                                       # motif de tamanho 1
    ],
)
def test_pwm_seq_mais_provavel(seqs, pseudocount, seq, melhores_esperadas):
    assert PWM(seqs, pseudocount=pseudocount).seq_mais_provavel(seq) == melhores_esperadas


@pytest.mark.parametrize(
    "alfabeto, metodo, seq_invalida",
    [
        ("ACGT", "prob_seq", "A"),                      # mais curta do que o motif
        ("ACGT", "prob_seq", "AAA"),                    # mais longa do que o motif
        ("ACGT", "prob_seq", ""),                       # sequência vazia
        ("ACGT", "prob_seq", "AX"),                     # caráter inválido
        ("aucg", "prob_seq", "AT"),                     # 'T' inválido no alfabeto de RNA
        ("ACDEFGHIKLMNPQRSTVWY", "prob_seq", "M*"),     # '*' inválido no alfabeto de 20 aminoácidos
        ("ACGT", "seq_mais_provavel", "A"),             # mais curta do que o motif
        ("ACGT", "seq_mais_provavel", ""),              # sequência vazia
        ("ACGT", "seq_mais_provavel", "AAX"),           # caráter inválido
    ],
)
def test_pwm_erros_validacao(alfabeto, metodo, seq_invalida):
    treino = "MK" if len(alfabeto) == 20 else ("AU" if "u" in alfabeto else "AA")
    pwm = PWM([treino, treino], pseudocount=1, alfabet=alfabeto)
    with pytest.raises(ValueError):
        getattr(pwm, metodo)(seq_invalida)


# TESTES DA CLASSE PSSM


@pytest.mark.parametrize(
    "arg, pseudocount",
    [
        ([], 1),              # lista de sequências vazia
        ([""], 1),            # lista com string vazia
        (["", ""], 1),        # lista com várias strings vazias
        (["AA", "A"], 1),     # sequências desalinhadas
        (["AA"], -1),         # pseudocontagem negativa
    ],
)
def test_pssm_init_erros(arg, pseudocount):
    with pytest.raises(ValueError):
        PSSM(arg, pseudocount=pseudocount)


@pytest.mark.parametrize(
    "seqs, pseudocount, alfabeto, consulta, score_esperado",
    [
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "AA", 2.0),                   # score log-odds positivo
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "aa", 2.0),                   # consulta em minúsculas
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "CT", 0.0),                   # score igual ao fundo
        (["AA", "AA", "AA", "CT"], 1, "ACGT", "GG", -2.0),                  # score log-odds negativo
        (["AA", "AT"], 0, "ACGT", "AA", 3.0),                               # pseudocontagem 0 com motif observado
        (["AA", "AT"], 0, "ACGT", "CA", float("-inf")),                     # pseudocontagem 0 com base não observada
        (["MK", "MK"], 1, "ACDEFGHIKLMNPQRSTVWY", "MK", 2 * log2(30 / 11)), # alfabeto proteico de 20 aminoácidos
    ],
)
def test_pssm_score_seq(seqs, pseudocount, alfabeto, consulta, score_esperado):
    pssm = PSSM(seqs, pseudocount=pseudocount, alfabet=alfabeto)
    assert alfabeto[0].upper() in repr(pssm)
    assert pssm.score_seq(consulta) == pytest.approx(score_esperado)


def test_pssm_a_partir_de_pwm_ignora_parametros_extra():
    pwm = PWM(["AA", "AA", "AA", "CT"], pseudocount=1)
    pssm = PSSM(pwm, pseudocount=99, alfabet="AUCG")
    assert pssm.pseudocount == 1
    assert pssm.alfabet == "ACGT"
    assert pssm.score_seq("AA") == pytest.approx(2.0)


@pytest.mark.parametrize(
    "seqs, pseudocount, seq, melhores_esperadas",
    [
        (["AA", "AA", "AA", "CT"], 1, "GTAA", ["AA"]),   # melhor subsequência única
        (["AA", "AA", "AA", "CT"], 1, "gtaa", ["AA"]),   # sequência-alvo em minúsculas
        (["AT", "GC"], 1, "ATGC", ["AT", "GC"]),         # empate devolve todas as melhores subsequências
        (["AA", "AT"], 0, "CCAA", ["AA"]),               # pseudocontagem 0 lida com scores -inf
    ],
)
def test_pssm_seq_mais_provavel(seqs, pseudocount, seq, melhores_esperadas):
    assert PSSM(seqs, pseudocount=pseudocount).seq_mais_provavel(seq) == melhores_esperadas


@pytest.mark.parametrize(
    "metodo, seq_invalida",
    [
        ("score_seq", "A"),           # mais curta do que o motif
        ("score_seq", "AAA"),         # mais longa do que o motif
        ("score_seq", ""),            # sequência vazia
        ("score_seq", "AZ"),          # caráter inválido
        ("seq_mais_provavel", "A"),   # mais curta do que o motif
        ("seq_mais_provavel", ""),    # sequência vazia
        ("seq_mais_provavel", "AAZ"), # caráter inválido
    ],
)
def test_pssm_erros_validacao(metodo, seq_invalida):
    pssm = PSSM(["AA", "AT"], pseudocount=1)
    with pytest.raises(ValueError):
        getattr(pssm, metodo)(seq_invalida)
