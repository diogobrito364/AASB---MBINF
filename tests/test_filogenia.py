"""Testes unitários de ``bioinf.filogenia``.

O exemplo numérico dos slides 19 a 22 (matriz de distâncias ``s1`` a ``s5``)
serve de caso de referência: o WPGMA (média simples, ``ponderado=False``)
reproduz os valores do slide e o UPGMA ponderado dá a última fusão a 6.5. As
alturas de referência do UPGMA vêm do exemplo clássico da Wikipedia (5 taxa
a-e, alturas 8.5, 11, 14 e 16.5).
"""

import itertools
import unittest
from functools import partial

from bioinf.filogenia import (
    Arvore,
    arvore_de_sequencias,
    distancia_alinhamento,
    distancia_edicao,
    matriz_distancias,
    upgma,
)
from bioinf.matrizes import blosum62
from bioinf.alinhamento import sequencia_aleatoria

SEQS_AULA = {
    "s1": "CCGTCTACGG",
    "s2": "CCGATCTAGG",
    "s3": "CCTCATGTAG",
    "s4": "TCTAAGGAAG",
    "s5": "ATAAGGGAAG",
}

MATRIZ_AULA = {
    "s1": {"s2": 2, "s3": 5, "s4": 7, "s5": 9},
    "s2": {"s1": 2, "s3": 4, "s4": 6, "s5": 7},
    "s3": {"s1": 5, "s2": 4, "s4": 4, "s5": 6},
    "s4": {"s1": 7, "s2": 6, "s3": 4, "s5": 3},
    "s5": {"s1": 9, "s2": 7, "s3": 6, "s4": 3},
}

MATRIZ_WIKIPEDIA = {
    "a": {"b": 17, "c": 21, "d": 31, "e": 23},
    "b": {"a": 17, "c": 30, "d": 34, "e": 21},
    "c": {"a": 21, "b": 30, "d": 28, "e": 39},
    "d": {"a": 31, "b": 34, "c": 28, "e": 43},
    "e": {"a": 23, "b": 21, "c": 39, "d": 43},
}

NEWICK_AULA_UPGMA = "((s4:1.5,s5:1.5):1.75,(s3:2.25,(s1:1,s2:1):1.25):1);"
NEWICK_SLIDE_WPGMA = (
    "((s4:1.5,s5:1.5):1.5625,(s3:2.25,(s1:1,s2:1):1.25):0.8125);"
)


def par(nome1, nome2):
    return Arvore.juntar(Arvore.folha(nome1), Arvore.folha(nome2), 1)


class TestDistanciaEdicao(unittest.TestCase):
    def test_exemplo_das_aulas(self):
        self.assertEqual(distancia_edicao("CCGTCTACGG", "CCGATCTAGG"), 2)

    def test_exemplo_classico_da_literatura(self):
        self.assertEqual(distancia_edicao("KITTEN", "SITTING"), 3)

    def test_sequencias_identicas(self):
        self.assertEqual(distancia_edicao("ACGT", "ACGT"), 0)

    def test_um_simbolo(self):
        self.assertEqual(distancia_edicao("A", "A"), 0)
        self.assertEqual(distancia_edicao("A", "C"), 1)
        self.assertEqual(distancia_edicao("A", "AA"), 1)

    def test_custos_de_substituicao_e_indel_diferentes(self):
        # substituição 1 e indel 2 (custos ajustáveis; por omissão 1 e 1)
        casos = {("ACT", "ACGT"): 2, ("ACT", "TGCGT"): 5,
                 ("TG", "GT"): 2, ("GT", "TGT"): 2}
        for (seq1, seq2), esperado in casos.items():
            with self.subTest(seq1=seq1, seq2=seq2):
                self.assertEqual(distancia_edicao(seq1, seq2, 1, 2), esperado)

    def test_custos_decimais(self):
        self.assertEqual(distancia_edicao("A", "C", 0.5, 1), 0.5)

    def test_custo_zero(self):
        self.assertEqual(distancia_edicao("AC", "AG", 0, 1), 0)

    def test_maiusculas_e_minusculas_equivalem(self):
        self.assertEqual(distancia_edicao("acgt", "ACCT"), 1)

    def test_propriedades_de_metrica(self):
        for semente in range(30):
            a = sequencia_aleatoria(1 + semente % 9, semente=semente)
            b = sequencia_aleatoria(1 + semente % 7, semente=100 + semente)
            c = sequencia_aleatoria(1 + semente % 5, semente=200 + semente)
            with self.subTest(a=a, b=b, c=c):
                self.assertEqual(distancia_edicao(a, b),
                                 distancia_edicao(b, a))
                self.assertLessEqual(
                    distancia_edicao(a, c),
                    distancia_edicao(a, b) + distancia_edicao(b, c))
                self.assertGreaterEqual(distancia_edicao(a, b),
                                        abs(len(a) - len(b)))

    def test_sequencia_vazia(self):
        with self.assertRaises(ValueError):
            distancia_edicao("", "ACGT")
        with self.assertRaises(ValueError):
            distancia_edicao("ACGT", "")

    def test_tipos_invalidos(self):
        with self.assertRaises(TypeError):
            distancia_edicao(None, "ACGT")
        with self.assertRaises(TypeError):
            distancia_edicao("ACGT", 5)
        for custo in ("1", None, True):
            with self.subTest(custo=custo):
                with self.assertRaises(TypeError):
                    distancia_edicao("A", "C", custo_subst=custo)
                with self.assertRaises(TypeError):
                    distancia_edicao("A", "C", custo_indel=custo)

    def test_custos_invalidos(self):
        for custo in (-1, float("inf"), float("nan")):
            with self.subTest(custo=custo):
                with self.assertRaises(ValueError):
                    distancia_edicao("A", "C", custo_subst=custo)
                with self.assertRaises(ValueError):
                    distancia_edicao("A", "C", custo_indel=custo)


class TestDistanciaAlinhamento(unittest.TestCase):
    def test_um_gap(self):
        self.assertEqual(distancia_alinhamento("HEAG", "HAG", blosum62), 1)

    def test_identicas(self):
        self.assertEqual(distancia_alinhamento("HEAG", "HEAG", blosum62), 0)

    def test_uma_substituicao(self):
        self.assertEqual(distancia_alinhamento("W", "A", blosum62), 1)

    def test_gap_personalizado(self):
        self.assertEqual(distancia_alinhamento("HEAG", "HAG", blosum62, -2), 1)

    def test_valor_entre_zero_e_o_maior_comprimento(self):
        for semente in range(20):
            a = sequencia_aleatoria(2 + semente % 8, "ACDEFGHIKLMNPQRSTVWY",
                                    semente)
            b = sequencia_aleatoria(2 + semente % 6, "ACDEFGHIKLMNPQRSTVWY",
                                    50 + semente)
            valor = distancia_alinhamento(a, b, blosum62)
            with self.subTest(a=a, b=b):
                self.assertGreaterEqual(valor, abs(len(a) - len(b)))
                self.assertLessEqual(valor, len(a) + len(b))

    def test_erros_do_alinhamento_propagam(self):
        with self.assertRaises(ValueError):
            distancia_alinhamento("", "HAG", blosum62)
        with self.assertRaises(ValueError):
            distancia_alinhamento("HEAJ", "HAG", blosum62)
        with self.assertRaises(ValueError):
            distancia_alinhamento("HEAG", "HAG", blosum62, 3)
        with self.assertRaises(TypeError):
            distancia_alinhamento(None, "HAG", blosum62)
        with self.assertRaises(TypeError):
            distancia_alinhamento("HEAG", "HAG", None)


class TestMatrizDistancias(unittest.TestCase):
    def test_matriz_das_aulas(self):
        self.assertEqual(matriz_distancias(SEQS_AULA), MATRIZ_AULA)

    def test_simetrica_e_sem_diagonal(self):
        matriz = matriz_distancias(SEQS_AULA)
        for a, linha in matriz.items():
            self.assertNotIn(a, linha)
            for b, valor in linha.items():
                self.assertEqual(valor, matriz[b][a])

    def test_duas_sequencias(self):
        self.assertEqual(matriz_distancias({"a": "AC", "b": "AG"}),
                         {"a": {"b": 1}, "b": {"a": 1}})

    def test_funcao_de_distancia_personalizada(self):
        matriz = matriz_distancias({"a": "AC", "b": "ACGT", "c": "A"},
                                   lambda x, y: abs(len(x) - len(y)))
        self.assertEqual(matriz["a"]["b"], 2)
        self.assertEqual(matriz["b"]["c"], 3)

    def test_distancia_baseada_em_alinhamento(self):
        dist = partial(distancia_alinhamento, matriz_subst=blosum62)
        matriz = matriz_distancias({"x": "HEAG", "y": "HAG", "z": "HEAG"},
                                   dist)
        self.assertEqual(matriz["x"]["y"], 1)
        self.assertEqual(matriz["x"]["z"], 0)

    def test_sequencias_em_minusculas(self):
        matriz = matriz_distancias({"a": "acgt", "b": "ACGT"})
        self.assertEqual(matriz["a"]["b"], 0)

    def test_erros_de_tipo(self):
        with self.assertRaises(TypeError):
            matriz_distancias(["ACGT", "ACCT"])
        with self.assertRaises(TypeError):
            matriz_distancias(SEQS_AULA, distancia="edicao")
        with self.assertRaises(TypeError):
            matriz_distancias({1: "ACGT", "b": "ACCT"})
        with self.assertRaises(TypeError):
            matriz_distancias({"a": "ACGT", "b": 5})
        with self.assertRaises(TypeError):
            matriz_distancias({"a": "ACGT", "b": "ACCT"},
                              lambda x, y: "longe")

    def test_erros_de_valor(self):
        with self.assertRaises(ValueError):
            matriz_distancias({"a": "ACGT"})
        with self.assertRaises(ValueError):
            matriz_distancias({})
        with self.assertRaises(ValueError):
            matriz_distancias({"a": "ACGT", "b": ""})
        for nome in ("", "a b", "a(1)", "a:b", "a,b", "a;", "a[x]", "a'"):
            with self.subTest(nome=nome):
                with self.assertRaises(ValueError):
                    matriz_distancias({nome: "ACGT", "b": "ACCT"})
        with self.assertRaises(ValueError):
            matriz_distancias({"a": "AC", "b": "AG"}, lambda x, y: -1)
        with self.assertRaises(ValueError):
            matriz_distancias({"a": "AC", "b": "AG"},
                              lambda x, y: float("nan"))


class TestArvore(unittest.TestCase):
    def test_folha(self):
        folha = Arvore.folha("s1")
        self.assertTrue(folha.e_folha())
        self.assertEqual((folha.nome, folha.altura), ("s1", 0.0))
        self.assertEqual(folha.folhas(), ["s1"])
        self.assertEqual(folha.n_folhas, 1)
        self.assertEqual(folha.alturas_internas(), [])
        self.assertEqual(folha.como_tuplo(), "s1")
        self.assertEqual(folha.newick(), "s1;")

    def test_no_interno(self):
        no = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1.5)
        self.assertFalse(no.e_folha())
        self.assertIsNone(no.nome)
        self.assertEqual(no.altura, 1.5)
        self.assertEqual(no.folhas(), ["a", "b"])
        self.assertEqual(no.n_folhas, 2)
        self.assertEqual(no.alturas_internas(), [1.5])

    def test_construtor_direto_equivale_a_juntar(self):
        no = Arvore(esquerda=Arvore.folha("a"), direita=Arvore.folha("b"),
                    altura=2)
        self.assertEqual(no.newick(), "(a:2,b:2);")

    def test_altura_zero_e_valida(self):
        no = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 0)
        self.assertEqual(no.newick(), "(a:0,b:0);")

    def test_arvore_maior_ordem_e_contagens(self):
        direita = Arvore.juntar(Arvore.folha("c"), par("a", "b"), 2)
        raiz = Arvore.juntar(Arvore.folha("d"), direita, 3)
        self.assertEqual(raiz.folhas(), ["d", "c", "a", "b"])
        self.assertEqual(raiz.n_folhas, 4)
        self.assertEqual(raiz.alturas_internas(), [1.0, 2.0, 3.0])
        self.assertEqual(raiz.como_tuplo(), ("d", ("c", ("a", "b"))))

    def test_newick_com_comprimentos_dos_ramos(self):
        direita = Arvore.juntar(Arvore.folha("c"), par("a", "b"), 2.25)
        raiz = Arvore.juntar(Arvore.folha("d"), direita, 3.25)
        self.assertEqual(raiz.newick(),
                         "(d:3.25,(c:2.25,(a:1,b:1):1.25):1);")

    def test_newick_arredonda_erros_de_virgula_flutuante(self):
        no = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 0.1 + 0.2)
        self.assertEqual(no.newick(), "(a:0.3,b:0.3);")

    def test_altura_ligeiramente_abaixo_por_arredondamento_e_ajustada(self):
        base = par("a", "b")
        no = Arvore.juntar(Arvore.folha("c"), base, 1 - 1e-15)
        self.assertEqual(no.altura, 1.0)
        self.assertEqual(no.newick(), "(c:1,(a:1,b:1):0);")

    def test_repr_mostra_o_newick(self):
        self.assertEqual(repr(par("a", "b")), "Arvore('(a:1,b:1);')")

    def test_caminho_e_distancia_na_mesma_subarvore(self):
        raiz = Arvore.juntar(Arvore.folha("c"), par("a", "b"), 2)
        nos = raiz.caminho("a", "b")
        self.assertEqual([no.nome for no in nos], ["a", None, "b"])
        self.assertEqual(raiz.distancia("a", "b"), 2.0)

    def test_caminho_e_distancia_atraves_da_raiz(self):
        raiz = Arvore.juntar(Arvore.folha("c"), par("a", "b"), 2)
        nos = raiz.caminho("a", "c")
        self.assertEqual(len(nos), 4)
        self.assertEqual(nos[0].nome, "a")
        self.assertEqual(nos[-1].nome, "c")
        self.assertIs(nos[2], raiz)
        self.assertEqual(raiz.distancia("a", "c"), 4.0)
        self.assertEqual(raiz.distancia("c", "a"), 4.0)

    def test_caminho_de_uma_folha_para_si_propria(self):
        raiz = par("a", "b")
        self.assertEqual([no.nome for no in raiz.caminho("a", "a")], ["a"])
        self.assertEqual(raiz.distancia("a", "a"), 0.0)

    def test_distancia_numa_folha_isolada(self):
        self.assertEqual(Arvore.folha("x").distancia("x", "x"), 0.0)

    def test_folha_inexistente(self):
        raiz = par("a", "b")
        with self.assertRaises(ValueError):
            raiz.caminho("a", "z")
        with self.assertRaises(ValueError):
            raiz.distancia("z", "a")

    def test_nome_de_folha_invalido_em_consultas(self):
        raiz = par("a", "b")
        with self.assertRaises(TypeError):
            raiz.distancia(None, "a")
        with self.assertRaises(TypeError):
            raiz.caminho("a", 5)
        with self.assertRaises(ValueError):
            raiz.distancia("", "a")

    def test_folha_com_argumentos_invalidos(self):
        with self.assertRaises(TypeError):
            Arvore.folha(None)
        with self.assertRaises(TypeError):
            Arvore.folha(5)
        for nome in ("", "a b", "a(", "a:b"):
            with self.subTest(nome=nome):
                with self.assertRaises(ValueError):
                    Arvore.folha(nome)
        with self.assertRaises(ValueError):
            Arvore(nome="a", altura=1)
        with self.assertRaises(TypeError):
            Arvore(nome="a", altura="0")

    def test_no_interno_com_argumentos_invalidos(self):
        a, b = Arvore.folha("a"), Arvore.folha("b")
        with self.assertRaises(TypeError):
            Arvore.juntar(a, "b", 1)
        with self.assertRaises(TypeError):
            Arvore.juntar(None, b, 1)
        with self.assertRaises(TypeError):
            Arvore(esquerda=a, altura=1)
        with self.assertRaises(TypeError):
            Arvore.juntar(a, b, "1")
        with self.assertRaises(TypeError):
            Arvore.juntar(a, b, True)
        with self.assertRaises(ValueError):
            Arvore.juntar(a, b, -1)
        with self.assertRaises(ValueError):
            Arvore.juntar(a, b, float("nan"))
        with self.assertRaises(ValueError):
            Arvore(nome="x", esquerda=a, direita=b, altura=1)

    def test_altura_inferior_a_dos_filhos(self):
        with self.assertRaises(ValueError):
            Arvore.juntar(Arvore.folha("c"), par("a", "b"), 0.5)

    def test_folhas_repetidas(self):
        with self.assertRaises(ValueError):
            Arvore.juntar(Arvore.folha("a"), Arvore.folha("a"), 1)
        with self.assertRaises(ValueError):
            Arvore.juntar(par("a", "b"), par("b", "c"), 2)


class TestUPGMA(unittest.TestCase):
    def test_exemplo_do_slide_com_upgma_ponderado(self):
        arvore = upgma(MATRIZ_AULA)
        self.assertEqual(arvore.como_tuplo(),
                         (("s4", "s5"), ("s3", ("s1", "s2"))))
        self.assertEqual(arvore.alturas_internas(), [1.0, 1.5, 2.25, 3.25])
        self.assertEqual(arvore.newick(), NEWICK_AULA_UPGMA)

    def test_exemplo_do_slide_a_partir_das_sequencias(self):
        arvore = arvore_de_sequencias(SEQS_AULA)
        self.assertEqual(arvore.alturas_internas(), [1.0, 1.5, 2.25, 3.25])
        self.assertEqual(arvore.newick(), NEWICK_AULA_UPGMA)

    def test_ponderado_e_o_valor_por_omissao(self):
        self.assertEqual(upgma(MATRIZ_AULA).newick(),
                         upgma(MATRIZ_AULA, ponderado=True).newick())

    def test_wpgma_reproduz_os_valores_do_slide(self):
        # Média simples: d({s1,s2,s3},{s4,s5}) = (5 + 7.25) / 2 = 6.125,
        # logo a raiz fica à altura 3.0625.
        raiz = upgma(MATRIZ_AULA, ponderado=False)
        self.assertEqual(raiz.alturas_internas(), [1.0, 1.5, 2.25, 3.0625])
        self.assertAlmostEqual(2 * raiz.altura, 6.125)
        self.assertEqual(raiz.newick(), NEWICK_SLIDE_WPGMA)

    def test_variantes_dao_a_mesma_topologia_no_exemplo_do_slide(self):
        ponderado = upgma(MATRIZ_AULA)
        simples = upgma(MATRIZ_AULA, ponderado=False)
        self.assertEqual(ponderado.como_tuplo(), simples.como_tuplo())
        self.assertEqual(ponderado.alturas_internas()[:3],
                         simples.alturas_internas()[:3])

    def test_ponderacao_so_muda_a_ultima_fusao_do_exemplo(self):
        # UPGMA: (1*5 + 2*7.25) / 3 = 6.5 -> altura 3.25.
        # WPGMA: (5 + 7.25) / 2 = 6.125 -> altura 3.0625.
        self.assertAlmostEqual(upgma(MATRIZ_AULA).altura, 3.25)
        self.assertAlmostEqual(
            upgma(MATRIZ_AULA, ponderado=False).altura, 3.0625)

    def test_variantes_coincidem_em_matriz_ultrametrica(self):
        ultrametrica = {
            "a": {"b": 2, "c": 6, "d": 6}, "b": {"a": 2, "c": 6, "d": 6},
            "c": {"a": 6, "b": 6, "d": 4}, "d": {"a": 6, "b": 6, "c": 4},
        }
        self.assertEqual(upgma(ultrametrica).newick(),
                         upgma(ultrametrica, ponderado=False).newick())

    def test_variantes_coincidem_com_tres_taxa(self):
        matriz = {"a": {"b": 2, "c": 6}, "b": {"a": 2, "c": 8},
                  "c": {"a": 6, "b": 8}}
        self.assertEqual(upgma(matriz).newick(),
                         upgma(matriz, ponderado=False).newick())

    def test_wikipedia_so_e_reproduzido_pelo_upgma_ponderado(self):
        self.assertEqual(upgma(MATRIZ_WIKIPEDIA).alturas_internas()[-1], 16.5)
        simples = upgma(MATRIZ_WIKIPEDIA, ponderado=False)
        self.assertEqual(simples.alturas_internas(),
                         [8.5, 11.0, 14.0, 17.5])

    def test_ponderado_com_tipo_invalido(self):
        for valor in (1, 0, None, "True"):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    upgma(MATRIZ_AULA, ponderado=valor)

    def test_upgma_nao_modifica_a_matriz_nas_duas_variantes(self):
        copia = {a: dict(linha) for a, linha in MATRIZ_AULA.items()}
        upgma(MATRIZ_AULA)
        upgma(MATRIZ_AULA, ponderado=False)
        self.assertEqual(MATRIZ_AULA, copia)

    def test_distancias_entre_folhas_do_exemplo_classico(self):
        arvore = upgma(MATRIZ_AULA)
        esperadas = {("s1", "s2"): 2.0, ("s1", "s3"): 4.5,
                     ("s4", "s5"): 3.0, ("s1", "s4"): 6.5,
                     ("s3", "s5"): 6.5}
        for (a, b), valor in esperadas.items():
            with self.subTest(par=(a, b)):
                self.assertAlmostEqual(arvore.distancia(a, b), valor)

    def test_exemplo_da_wikipedia(self):
        arvore = upgma(MATRIZ_WIKIPEDIA)
        self.assertEqual(arvore.alturas_internas(), [8.5, 11.0, 14.0, 16.5])
        self.assertEqual(
            arvore.newick(),
            "((e:11,(a:8.5,b:8.5):2.5):5.5,(c:14,d:14):2.5);")
        self.assertEqual(arvore.como_tuplo(),
                         (("e", ("a", "b")), ("c", "d")))

    def test_arvore_ultrametrica(self):
        # Numa árvore ultramétrica, das três distâncias entre três folhas
        # as duas maiores são iguais.
        arvore = upgma(MATRIZ_WIKIPEDIA)
        for a, b, c in itertools.combinations(arvore.folhas(), 3):
            ordenadas = sorted([arvore.distancia(a, b),
                                arvore.distancia(a, c),
                                arvore.distancia(b, c)])
            with self.subTest(trio=(a, b, c)):
                self.assertAlmostEqual(ordenadas[1], ordenadas[2])

    def test_duas_sequencias(self):
        arvore = upgma({"a": {"b": 6}, "b": {"a": 6}})
        self.assertEqual(arvore.newick(), "(a:3,b:3);")
        self.assertEqual(arvore.altura, 3.0)

    def test_tres_sequencias(self):
        matriz = {"a": {"b": 2, "c": 6}, "b": {"a": 2, "c": 6},
                  "c": {"a": 6, "b": 6}}
        arvore = upgma(matriz)
        self.assertEqual(arvore.como_tuplo(), ("c", ("a", "b")))
        self.assertEqual(arvore.alturas_internas(), [1.0, 3.0])

    def test_distancias_nulas_entre_sequencias_iguais(self):
        matriz = {"a": {"b": 0, "c": 4}, "b": {"a": 0, "c": 4},
                  "c": {"a": 4, "b": 4}}
        arvore = upgma(matriz)
        self.assertEqual(arvore.newick(), "(c:2,(a:0,b:0):2);")

    def test_diagonal_nula_e_aceite(self):
        com_diagonal = {a: dict(linha, **{a: 0})
                        for a, linha in MATRIZ_AULA.items()}
        self.assertEqual(upgma(com_diagonal).newick(), NEWICK_AULA_UPGMA)

    def test_aceita_valores_decimais(self):
        matriz = {"a": {"b": 0.5}, "b": {"a": 0.5}}
        self.assertEqual(upgma(matriz).newick(), "(a:0.25,b:0.25);")

    def test_nao_modifica_a_matriz_de_entrada(self):
        copia = {a: dict(linha) for a, linha in MATRIZ_AULA.items()}
        upgma(MATRIZ_AULA)
        self.assertEqual(MATRIZ_AULA, copia)

    def test_desempate_escolhe_os_primeiros_clusters(self):
        iguais = {a: {b: 4 for b in "abc" if b != a} for a in "abc"}
        self.assertEqual(upgma(iguais).como_tuplo(), ("c", ("a", "b")))

    def test_empates_com_arredondamento_resolvem_se_como_empates(self):
        d = 0.1 + 0.2
        matriz = {"a": {"b": d, "c": 0.3}, "b": {"a": d, "c": 0.3},
                  "c": {"a": 0.3, "b": 0.3}}
        self.assertEqual(upgma(matriz).como_tuplo(), ("c", ("a", "b")))

    def test_ordem_das_folhas_acompanha_a_ordem_da_matriz(self):
        arvore = upgma(MATRIZ_AULA)
        self.assertEqual(sorted(arvore.folhas()), sorted(MATRIZ_AULA))
        self.assertEqual(arvore.n_folhas, 5)

    def test_alturas_nao_decrescem_para_o_topo(self):
        for semente in range(25):
            nomes = [f"t{i}" for i in range(2 + semente % 6)]
            matriz = {a: {} for a in nomes}
            for k, (a, b) in enumerate(itertools.combinations(nomes, 2)):
                matriz[a][b] = matriz[b][a] = 1 + (semente * 7 + k * 5) % 11
            arvore = upgma(matriz)
            with self.subTest(matriz=matriz):
                pilha = [arvore]
                while pilha:
                    no = pilha.pop()
                    if not no.e_folha():
                        self.assertGreaterEqual(no.altura, no.esquerda.altura)
                        self.assertGreaterEqual(no.altura, no.direita.altura)
                        pilha.extend((no.esquerda, no.direita))
                self.assertEqual(sorted(arvore.folhas()), sorted(nomes))

    def test_erros_de_tipo(self):
        for entrada in (None, [[0, 1], [1, 0]], "ab"):
            with self.subTest(entrada=entrada):
                with self.assertRaises(TypeError):
                    upgma(entrada)
        with self.assertRaises(TypeError):
            upgma({"a": [1], "b": {"a": 1}})
        with self.assertRaises(TypeError):
            upgma({1: {2: 1}, 2: {1: 1}})
        with self.assertRaises(TypeError):
            upgma({"a": {"b": "1"}, "b": {"a": "1"}})
        with self.assertRaises(TypeError):
            upgma({"a": {"b": True}, "b": {"a": True}})

    def test_erros_de_valor(self):
        with self.assertRaises(ValueError):
            upgma({})
        with self.assertRaises(ValueError):
            upgma({"a": {}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": -1}, "b": {"a": -1}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": float("inf")}, "b": {"a": float("inf")}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": float("nan")}, "b": {"a": float("nan")}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": 1}, "b": {"a": 2}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": 1, "c": 2}, "b": {"a": 1}, "c": {"a": 2}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": 1, "a": 3}, "b": {"a": 1}})
        with self.assertRaises(ValueError):
            upgma({"a b": {"c": 1}, "c": {"a b": 1}})
        with self.assertRaises(ValueError):
            upgma({"a": {"b": 1, "z": 2}, "b": {"a": 1, "z": 2}})


class TestArvoreDeSequencias(unittest.TestCase):
    def test_equivale_a_upgma_da_matriz(self):
        direta = arvore_de_sequencias(SEQS_AULA)
        passos = upgma(matriz_distancias(SEQS_AULA))
        self.assertEqual(direta.newick(), passos.newick())

    def test_com_distancia_de_alinhamento(self):
        dist = partial(distancia_alinhamento, matriz_subst=blosum62)
        seqs = {"x": "HEAG", "y": "HAG", "z": "WWWW"}
        arvore = arvore_de_sequencias(seqs, dist)
        self.assertEqual(sorted(arvore.folhas()), ["x", "y", "z"])
        self.assertEqual(arvore.como_tuplo()[0], "z")

    def test_variante_wpgma_a_partir_das_sequencias(self):
        arvore = arvore_de_sequencias(SEQS_AULA, ponderado=False)
        self.assertEqual(arvore.newick(), NEWICK_SLIDE_WPGMA)
        self.assertEqual(arvore.newick(),
                         upgma(matriz_distancias(SEQS_AULA),
                               ponderado=False).newick())

    def test_ponderado_invalido(self):
        with self.assertRaises(TypeError):
            arvore_de_sequencias(SEQS_AULA, ponderado="sim")

    def test_exemplo_pequeno(self):
        arvore = arvore_de_sequencias({"a": "AAAA", "b": "AAAT", "c": "TTTT"})
        self.assertEqual(arvore.newick(), "(c:1.75,(a:0.5,b:0.5):1.25);")

    def test_erros_propagam(self):
        with self.assertRaises(ValueError):
            arvore_de_sequencias({"a": "ACGT"})
        with self.assertRaises(TypeError):
            arvore_de_sequencias(None)


if __name__ == "__main__":
    unittest.main()
