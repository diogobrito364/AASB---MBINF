"""Testes unitários de ``bioinf.alinhamento``.

Os casos "das aulas" usam as saídas guardadas no notebook
``AASB_NW_SW_Aula`` e os exemplos de ``AASB_DotPlot_Enunciado``; os
exemplos de alinhamento global vêm do enunciado do trabalho.
"""

import unittest

from bioinf.alinhamento import (
    DotPlot,
    alinhamento_global,
    alinhamento_local,
    alinhamento_multiplo,
    consenso,
    matriz_pontos,
)
from bioinf.matrizes import (
    BLOSUM62, MATRIZ_DNA, PAM250, blosum62, criar_matriz_simples)
from bioinf.alinhamento import sequencia_aleatoria

AMINOACIDOS = "ACDEFGHIKLMNPQRSTVWY"

# Exemplos do enunciado/notebook de matrizes de pontos (cada linha tem os
# espaços finais do original).
DOTPLOT_JANELA_1 = "\n".join([
    '  A T T A A C G A T T',
    'A *     * *     *    ',
    'T   * *           * *',
    'T   * *           * *',
    'A *     * *     *    ',
    'A *     * *     *    ',
    'C           *        ',
    'G             *      ',
    'A *     * *     *    ',
    'T   * *           * *',
    'T   * *           * *',
])

DOTPLOT_JANELA_4_RIGOR_3 = "\n".join([
    '     C G A T A T T A A C G',
    '     G A T A T T A A C G A',
    '     A T A T T A A C G A T',
    '     T A T T A A C G A T T',
    'CGAT *                 *  ',
    'GATA   *                 *',
    'ATAT     *                ',
    'TATT       *             *',
    'ATTA         *            ',
    'TTAA           *          ',
    'TAAC             *        ',
    'AACG               *      ',
    'ACGA                 *    ',
    'CGAT *                 *  ',
    'GATT   *   *             *',
])


def pontuar(alin1, alin2, matriz, gap):
    """Recalcula a pontuação de um alinhamento já feito."""
    total = 0
    for x, y in zip(alin1, alin2):
        total += gap if "-" in (x, y) else matriz[x][y]
    return total


def sem_gaps(seq):
    return seq.replace("-", "")


class TestMatrizPontos(unittest.TestCase):
    def test_sequencias_pequenas(self):
        self.assertEqual(matriz_pontos("AT", "TA"),
                         [[False, True], [True, False]])

    def test_dimensoes_com_janela(self):
        mat = matriz_pontos("CGATATTAACGATT", "CGATATTAACGATT", 4, 3)
        self.assertEqual((len(mat), len(mat[0])), (11, 11))

    def test_maiusculas_e_minusculas_equivalem(self):
        self.assertEqual(matriz_pontos("at", "TA"), matriz_pontos("AT", "ta"))

    def test_sequencias_de_tamanhos_diferentes(self):
        mat = matriz_pontos("ATT", "ATTAA")
        self.assertEqual((len(mat), len(mat[0])), (3, 5))

    def test_um_simbolo(self):
        self.assertEqual(matriz_pontos("A", "A"), [[True]])
        self.assertEqual(matriz_pontos("A", "C"), [[False]])

    def test_rigor_total_exige_janela_identica(self):
        mat = matriz_pontos("ACGT", "ACCT", janela=4, rigor=4)
        self.assertEqual(mat, [[False]])
        mat = matriz_pontos("ACGT", "ACCT", janela=4, rigor=3)
        self.assertEqual(mat, [[True]])

    def test_sequencia_vazia(self):
        with self.assertRaises(ValueError):
            matriz_pontos("", "ATG")
        with self.assertRaises(ValueError):
            matriz_pontos("ATG", "")

    def test_janela_invalida(self):
        for janela in (0, -1, 4):
            with self.subTest(janela=janela):
                with self.assertRaises(ValueError):
                    matriz_pontos("ATG", "ATGC", janela=janela)

    def test_rigor_invalido(self):
        for rigor in (0, 3):
            with self.subTest(rigor=rigor):
                with self.assertRaises(ValueError):
                    matriz_pontos("ATG", "ATG", janela=2, rigor=rigor)

    def test_tipos_invalidos(self):
        with self.assertRaises(TypeError):
            matriz_pontos(None, "ATG")
        with self.assertRaises(TypeError):
            matriz_pontos("ATG", 123)
        for valor in (1.5, "2", True):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    matriz_pontos("ATG", "ATG", janela=valor)
                with self.assertRaises(TypeError):
                    matriz_pontos("ATG", "ATG", rigor=valor)


class TestDotPlot(unittest.TestCase):
    def test_exemplo_do_enunciado_janela_1(self):
        texto = str(DotPlot("ATTAACGATT", "ATTAACGATT"))
        self.assertEqual(texto, DOTPLOT_JANELA_1)

    def test_exemplo_do_enunciado_janela_4_rigor_3(self):
        texto = str(DotPlot("CGATATTAACGATT", "CGATATTAACGATT", 4, 3))
        self.assertEqual(texto, DOTPLOT_JANELA_4_RIGOR_3)

    def test_repr_igual_a_str(self):
        grafico = DotPlot("ATTA", "ATTA")
        self.assertEqual(repr(grafico), str(grafico))

    def test_atributos(self):
        grafico = DotPlot("at", "ta", 1, 1)
        self.assertEqual((grafico.seq1, grafico.seq2), ("AT", "TA"))
        self.assertEqual((grafico.janela, grafico.rigor), (1, 1))
        self.assertEqual(grafico.mat, matriz_pontos("AT", "TA"))

    def test_valores_por_omissao(self):
        grafico = DotPlot("AT", "TA")
        self.assertEqual((grafico.janela, grafico.rigor), (1, 1))

    def test_argumentos_invalidos_propagam_excecoes(self):
        with self.assertRaises(ValueError):
            DotPlot("", "ATG")
        with self.assertRaises(ValueError):
            DotPlot("ATG", "ATG", janela=5)
        with self.assertRaises(TypeError):
            DotPlot(None, "ATG")


class TestAlinhamentoGlobal(unittest.TestCase):
    def test_exemplo_do_enunciado(self):
        self.assertEqual(alinhamento_global("HEAG", "HAG", blosum62),
                         ("HEAG", "H-AG", 10))

    def test_sequencias_identicas_do_enunciado(self):
        alin1, alin2, score = alinhamento_global("HEAG", "HEAG", blosum62)
        self.assertEqual((alin1, alin2), ("HEAG", "HEAG"))
        self.assertEqual(score, 23)

    def test_caso_das_aulas_dna(self):
        resultado = alinhamento_global("GATTACA", "GCATGCT", MATRIZ_DNA, -4)
        self.assertEqual(resultado, ("GATTACA", "GCATGCT", 10))

    def test_caso_das_aulas_blosum(self):
        resultado = alinhamento_global("HGWAG", "PHSWG", BLOSUM62, -8)
        self.assertEqual(resultado, ("-HGWAG", "PHSW-G", 9))

    def test_um_simbolo_cada(self):
        self.assertEqual(alinhamento_global("A", "A", BLOSUM62), ("A", "A", 4))
        self.assertEqual(alinhamento_global("A", "W", BLOSUM62),
                         ("A", "W", -3))

    def test_tamanhos_muito_diferentes(self):
        alin1, alin2, score = alinhamento_global("AAAA", "A", BLOSUM62)
        self.assertEqual(sem_gaps(alin2), "A")
        self.assertEqual(len(alin1), len(alin2))
        self.assertEqual(score, 4 - 3 * 8)

    def test_gap_zero(self):
        self.assertEqual(alinhamento_global("HEAG", "HAG", BLOSUM62, 0),
                         ("HEAG", "H-AG", 18))

    def test_gap_decimal_devolve_score_decimal(self):
        resultado = alinhamento_global("HEAG", "HAG", BLOSUM62, -2.5)
        self.assertEqual(resultado, ("HEAG", "H-AG", 15.5))

    def test_minusculas_devolvem_maiusculas(self):
        self.assertEqual(alinhamento_global("heag", "hag", BLOSUM62),
                         ("HEAG", "H-AG", 10))

    def test_propriedades_em_sequencias_aleatorias(self):
        for semente in range(40):
            seq1 = sequencia_aleatoria(1 + semente % 12, AMINOACIDOS, semente)
            seq2 = sequencia_aleatoria(1 + semente % 9, AMINOACIDOS, -semente)
            with self.subTest(seq1=seq1, seq2=seq2):
                alin1, alin2, score = alinhamento_global(seq1, seq2, BLOSUM62)
                self.assertEqual(len(alin1), len(alin2))
                self.assertEqual(sem_gaps(alin1), seq1)
                self.assertEqual(sem_gaps(alin2), seq2)
                self.assertEqual(score, pontuar(alin1, alin2, BLOSUM62, -8))
                self.assertFalse(any(
                    x == "-" and y == "-" for x, y in zip(alin1, alin2)))

    def test_score_simetrico(self):
        for semente in range(20):
            seq1 = sequencia_aleatoria(8, AMINOACIDOS, semente)
            seq2 = sequencia_aleatoria(6, AMINOACIDOS, 100 + semente)
            direto = alinhamento_global(seq1, seq2, BLOSUM62)[2]
            inverso = alinhamento_global(seq2, seq1, BLOSUM62)[2]
            self.assertEqual(direto, inverso)

    def test_sequencia_vazia_levanta_excecao(self):
        with self.assertRaises(ValueError):
            alinhamento_global("", "HEAG", blosum62)
        with self.assertRaises(ValueError):
            alinhamento_global("HEAG", "", blosum62)

    def test_simbolo_fora_da_matriz(self):
        with self.assertRaises(ValueError):
            alinhamento_global("HEAJ", "HAG", blosum62)
        with self.assertRaises(ValueError):
            alinhamento_global("HEAG", "HA-G", blosum62)
        with self.assertRaises(ValueError):
            alinhamento_global("ACGT", "ACGN", MATRIZ_DNA)

    def test_tipos_invalidos(self):
        with self.assertRaises(TypeError):
            alinhamento_global(None, "HAG", blosum62)
        with self.assertRaises(TypeError):
            alinhamento_global("HEAG", 5, blosum62)
        with self.assertRaises(TypeError):
            alinhamento_global("HEAG", "HAG", [[1]])
        for gap in ("-8", None, True):
            with self.subTest(gap=gap):
                with self.assertRaises(TypeError):
                    alinhamento_global("HEAG", "HAG", blosum62, gap)

    def test_gap_nao_finito_levanta_excecao(self):
        for gap in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(gap=gap):
                with self.assertRaises(ValueError):
                    alinhamento_global("HEAG", "HAG", blosum62, gap)

    def test_empate_prefere_gap_em_seq2_antes_de_gap_em_seq1(self):
        # AB/BA tem dois alinhamentos ótimos (-1): "-AB / BA-" e
        # "AB- / -BA". A regra (diagonal, esquerda, cima) escolhe o 1.º.
        matriz = criar_matriz_simples("AB", 1, -1)
        self.assertEqual(alinhamento_global("AB", "BA", matriz, -1),
                         ("-AB", "BA-", -1))

    def test_gap_positivo(self):
        with self.assertRaises(ValueError):
            alinhamento_global("HEAG", "HAG", blosum62, 2)

    def test_matriz_invalida(self):
        with self.assertRaises(ValueError):
            alinhamento_global("A", "A", {})
        assimetrica = {"A": {"A": 1, "C": 0}, "C": {"A": 3, "C": 1}}
        with self.assertRaises(ValueError):
            alinhamento_global("A", "C", assimetrica)

    def test_sequencia_aleatoria_invalidas(self):
        with self.assertRaises(TypeError):
            sequencia_aleatoria(True)       # ou 3.5
        with self.assertRaises(ValueError):
            sequencia_aleatoria(-1)
        with self.assertRaises(ValueError):
            sequencia_aleatoria(5, alfabeto="")


class TestAlinhamentoComPam250(unittest.TestCase):
    def test_global_exemplo_do_enunciado(self):
        self.assertEqual(alinhamento_global("HEAG", "HAG", PAM250),
                         ("HEAG", "H-AG", 5))

    def test_global_exemplo_das_aulas(self):
        self.assertEqual(alinhamento_global("HGWAG", "PHSWG", PAM250),
                         ("-HGWAG", "PHSW-G", 13))

    def test_local_exemplo_das_aulas(self):
        self.assertEqual(alinhamento_local("HGWAG", "PHSWG", PAM250),
                         ("HGWA", "HSWG", 25))

    def test_sequencias_identicas_somam_a_diagonal(self):
        self.assertEqual(alinhamento_global("WCY", "WCY", PAM250),
                         ("WCY", "WCY", 17 + 12 + 10))

    def test_multiplo_mantem_o_tamanho_e_as_sequencias(self):
        seqs = ["HEAG", "HAG", "HEG"]
        resultado = alinhamento_multiplo(seqs, PAM250)
        self.assertEqual(len({len(r) for r in resultado}), 1)
        self.assertEqual([r.replace("-", "") for r in resultado], seqs)


class TestAlinhamentoLocal(unittest.TestCase):
    def test_gap_nao_finito_levanta_excecao(self):
        for gap in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(gap=gap):
                with self.assertRaises(ValueError):
                    alinhamento_local("HEAG", "HAG", blosum62, gap)

    def test_caso_das_aulas(self):
        resultado = alinhamento_local("HGWAG", "PHSWG", BLOSUM62, -8)
        self.assertEqual(resultado, ("HGWA", "HSWG", 19))

    def test_regiao_conservada_no_meio(self):
        resultado = alinhamento_local("WWHEAGWW", "AAHEAGAA", blosum62)
        self.assertEqual(resultado, ("HEAG", "HEAG", 23))

    def test_sequencias_identicas(self):
        self.assertEqual(alinhamento_local("HEAG", "HEAG", blosum62),
                         ("HEAG", "HEAG", 23))

    def test_desempate_das_aulas_usa_a_ultima_celula_maxima(self):
        # A/C vale 0 na BLOSUM62: a extensão não muda o score e, pelo
        # critério das aulas (última célula máxima), entra no alinhamento.
        self.assertEqual(blosum62["A"]["C"], 0)
        self.assertEqual(alinhamento_local("HEAGAA", "HEAGCC", blosum62),
                         ("HEAGAA", "HEAGCC", 23))
        # Com um par negativo (W/A) o flanco já não entra.
        self.assertEqual(alinhamento_local("HEAGWW", "HEAGAA", blosum62),
                         ("HEAG", "HEAG", 23))

    def test_sem_pontuacao_positiva_devolve_vazio(self):
        self.assertEqual(alinhamento_local("W", "A", blosum62), ("", "", 0))

    def test_um_simbolo_igual(self):
        self.assertEqual(alinhamento_local("W", "W", blosum62), ("W", "W", 11))

    def test_com_gap_dentro_da_regiao_local(self):
        alin1, alin2, score = alinhamento_local("WHEAGW", "AHAGA", blosum62)
        self.assertIn(sem_gaps(alin1), "WHEAGW")
        self.assertEqual(score, pontuar(alin1, alin2, blosum62, -8))

    def test_propriedades_em_sequencias_aleatorias(self):
        for semente in range(40):
            seq1 = sequencia_aleatoria(2 + semente % 12, AMINOACIDOS, semente)
            seq2 = sequencia_aleatoria(2 + semente % 9, AMINOACIDOS, -semente)
            with self.subTest(seq1=seq1, seq2=seq2):
                alin1, alin2, score = alinhamento_local(seq1, seq2, BLOSUM62)
                self.assertGreaterEqual(score, 0)
                self.assertEqual(len(alin1), len(alin2))
                self.assertIn(sem_gaps(alin1), seq1)
                self.assertIn(sem_gaps(alin2), seq2)
                self.assertEqual(score, pontuar(alin1, alin2, BLOSUM62, -8))
                global_ = alinhamento_global(seq1, seq2, BLOSUM62)[2]
                self.assertGreaterEqual(score, max(0, global_))

    def test_validacoes(self):
        with self.assertRaises(ValueError):
            alinhamento_local("", "HEAG", blosum62)
        with self.assertRaises(ValueError):
            alinhamento_local("HEAJ", "HAG", blosum62)
        with self.assertRaises(ValueError):
            alinhamento_local("HEAG", "HAG", blosum62, 1)
        with self.assertRaises(TypeError):
            alinhamento_local(None, "HAG", blosum62)
        with self.assertRaises(TypeError):
            alinhamento_local("HEAG", "HAG", None)


class TestConsenso(unittest.TestCase):
    def test_simbolo_mais_frequente(self):
        self.assertEqual(consenso(["ACGT", "ACGA", "ACCA"]), "ACGA")

    def test_ignora_gaps(self):
        self.assertEqual(consenso(["A-C", "AGC"]), "AGC")
        self.assertEqual(consenso(["HEAG", "H-AG"]), "HEAG")

    def test_empate_ordem_alfabetica(self):
        self.assertEqual(consenso(["A", "C"]), "A")
        self.assertEqual(consenso(["CT", "AG"]), "AG")

    def test_coluna_so_com_gaps(self):
        self.assertEqual(consenso(["A-", "A-"]), "A-")

    def test_uma_sequencia_e_um_simbolo(self):
        self.assertEqual(consenso(["acg"]), "ACG")
        self.assertEqual(consenso(["a"]), "A")

    def test_aceita_tuplo(self):
        self.assertEqual(consenso(("AC", "AC")), "AC")

    def test_erros(self):
        with self.assertRaises(ValueError):
            consenso([])
        with self.assertRaises(ValueError):
            consenso(["ACG", "AC"])
        with self.assertRaises(ValueError):
            consenso(["ACG", ""])
        with self.assertRaises(TypeError):
            consenso("ACGT")
        with self.assertRaises(TypeError):
            consenso(["ACG", 5])
        with self.assertRaises(TypeError):
            consenso(None)


class TestAlinhamentoMultiplo(unittest.TestCase):
    def test_gap_nao_finito_levanta_excecao(self):
        for gap in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(gap=gap):
                with self.assertRaises(ValueError):
                    alinhamento_multiplo(["HEAG", "HAG"], blosum62, gap)

    def test_duas_sequencias(self):
        self.assertEqual(alinhamento_multiplo(["HEAG", "HAG"], blosum62),
                         ["HEAG", "H-AG"])

    def test_gap_propagado_as_sequencias_anteriores(self):
        self.assertEqual(alinhamento_multiplo(["HAG", "HEAG"], blosum62),
                         ["H-AG", "HEAG"])

    def test_tres_sequencias(self):
        resultado = alinhamento_multiplo(["HEAG", "HAG", "HEG"], blosum62)
        self.assertEqual(resultado, ["HEAG", "H-AG", "HE-G"])

    def test_sequencias_identicas(self):
        resultado = alinhamento_multiplo(["HEAG"] * 3, blosum62)
        self.assertEqual(resultado, ["HEAG"] * 3)

    def test_uma_sequencia(self):
        self.assertEqual(alinhamento_multiplo(["heag"], blosum62), ["HEAG"])

    def test_aceita_tuplo_e_minusculas(self):
        resultado = alinhamento_multiplo(("heag", "hag"), blosum62)
        self.assertEqual(resultado, ["HEAG", "H-AG"])

    def test_dna_com_matriz_das_aulas(self):
        seqs = ["ACGT", "ACT", "AGT"]
        resultado = alinhamento_multiplo(seqs, MATRIZ_DNA, -4)
        self.assertEqual(len({len(linha) for linha in resultado}), 1)
        self.assertEqual([sem_gaps(r) for r in resultado], seqs)

    def test_propriedades_em_conjuntos_aleatorios(self):
        for semente in range(25):
            seqs = [sequencia_aleatoria(3 + (semente + i) % 6, AMINOACIDOS,
                                        semente * 10 + i) for i in range(4)]
            with self.subTest(seqs=seqs):
                alinhadas = alinhamento_multiplo(seqs, BLOSUM62)
                self.assertEqual(len(alinhadas), len(seqs))
                self.assertEqual(len({len(a) for a in alinhadas}), 1)
                self.assertEqual([sem_gaps(a) for a in alinhadas], seqs)
                colunas = list(zip(*alinhadas))
                self.assertFalse(any(set(c) == {"-"} for c in colunas))

    def test_com_duas_sequencias_coincide_com_needleman_wunsch(self):
        for semente in range(40):
            seq1 = sequencia_aleatoria(1 + semente % 9, AMINOACIDOS, semente)
            seq2 = sequencia_aleatoria(1 + semente % 7, AMINOACIDOS,
                                       100 + semente)
            esperado = list(alinhamento_global(seq1, seq2, BLOSUM62)[:2])
            with self.subTest(seq1=seq1, seq2=seq2):
                self.assertEqual(
                    alinhamento_multiplo([seq1, seq2], BLOSUM62), esperado)

    def test_a_ordem_das_sequencias_pode_alterar_o_resultado(self):
        # Pressuposto 1: sem árvore guia, a ordem de entrada conta.
        a, b, c = "KGAKE", "KHHGH", "AWA"
        self.assertEqual(alinhamento_multiplo([a, b, c], BLOSUM62),
                         ["KGAKE", "KHHGH", "--AWA"])
        c_a_b = alinhamento_multiplo([c, a, b], BLOSUM62)
        self.assertEqual([c_a_b[1], c_a_b[2], c_a_b[0]],
                         ["KGAKE", "KHHGH", "AWA--"])
        b_c_a = alinhamento_multiplo([b, c, a], BLOSUM62)
        self.assertEqual([b_c_a[2], b_c_a[0], b_c_a[1]],
                         ["KGAKE", "KHHGH", "A-WA-"])

    def test_coluna_com_maioria_de_gaps_mantem_o_simbolo_no_consenso(self):
        # Pressuposto 3: o consenso ignora gaps; HEAG tem de voltar a
        # alinhar sem gaps com o consenso HEAG, apesar de a coluna 2 ter
        # dois gaps em três linhas.
        resultado = alinhamento_multiplo(
            ["HEAG", "HAG", "HAG", "HEAG"], BLOSUM62)
        self.assertEqual(resultado, ["HEAG", "H-AG", "H-AG", "HEAG"])
        self.assertEqual(consenso(resultado[:3]), "HEAG")

    def test_desempate_herdado_do_needleman_wunsch(self):
        # Pressuposto 4: com várias posições possíveis para o gap, vale o
        # critério das aulas (diagonal, depois esquerda, depois cima).
        self.assertEqual(alinhamento_multiplo(["AAAA", "A"], BLOSUM62),
                         ["AAAA", "---A"])

    def test_consenso_do_alinhamento_tem_o_numero_de_colunas(self):
        alinhadas = alinhamento_multiplo(["HEAG", "HAG", "HEG"], blosum62)
        self.assertEqual(len(consenso(alinhadas)), len(alinhadas[0]))

    def test_argumentos_invalidos(self):
        with self.assertRaises(TypeError):
            alinhamento_multiplo("HEAG", blosum62)
        with self.assertRaises(TypeError):
            alinhamento_multiplo(["HEAG", 5], blosum62)
        with self.assertRaises(TypeError):
            alinhamento_multiplo(["HEAG"], None)
        with self.assertRaises(TypeError):
            alinhamento_multiplo(["HEAG"], blosum62, "-8")

    def test_valores_invalidos(self):
        with self.assertRaises(ValueError):
            alinhamento_multiplo([], blosum62)
        with self.assertRaises(ValueError):
            alinhamento_multiplo(["HEAG", ""], blosum62)
        with self.assertRaises(ValueError):
            alinhamento_multiplo(["HEAG", "HEAJ"], blosum62)
        with self.assertRaises(ValueError):
            alinhamento_multiplo(["HEAG", "HAG"], blosum62, 3)
        with self.assertRaises(ValueError):
            alinhamento_multiplo(["HEAG", "HAG"], {})


if __name__ == "__main__":
    unittest.main()
