"""Testes unitários de ``bioinf.matrizes``."""

import unittest

from bioinf.matrizes import (
    BLOSUM62,
    GAP,
    MATRIZ_DNA,
    PAM250,
    blosum62,
    carregar_blosum62,
    carregar_matriz,
    carregar_pam250,
    criar_matriz_simples,
    pam250,
    validar_matriz,
)

AMINOACIDOS = "ARNDCQEGHILKMFPSTWYV"


class TestBlosum62(unittest.TestCase):
    def test_tem_23_simbolos(self):
        self.assertEqual(set(BLOSUM62), set(AMINOACIDOS) | set("BZX"))

    def test_nao_tem_entradas_de_gap(self):
        self.assertNotIn(GAP, BLOSUM62)
        for simbolo, linha in BLOSUM62.items():
            with self.subTest(simbolo=simbolo):
                self.assertNotIn(GAP, linha)

    def test_e_quadrada_e_simetrica(self):
        for a in BLOSUM62:
            self.assertEqual(set(BLOSUM62[a]), set(BLOSUM62))
            for b in BLOSUM62:
                self.assertEqual(BLOSUM62[a][b], BLOSUM62[b][a])

    def test_diagonal_conhecida_da_literatura(self):
        esperada = dict(A=4, R=5, N=6, D=6, C=9, Q=5, E=5, G=6, H=8, I=4,
                        L=4, K=5, M=5, F=6, P=7, S=4, T=5, W=11, Y=7, V=4)
        for aminoacido, valor in esperada.items():
            with self.subTest(aminoacido=aminoacido):
                self.assertEqual(BLOSUM62[aminoacido][aminoacido], valor)

    def test_valores_fora_da_diagonal(self):
        self.assertEqual(BLOSUM62["H"]["G"], -2)
        self.assertEqual(BLOSUM62["W"]["C"], -2)
        self.assertEqual(BLOSUM62["I"]["L"], 2)
        self.assertEqual(BLOSUM62["D"]["B"], 4)

    def test_nome_usado_no_enunciado(self):
        self.assertIs(blosum62, BLOSUM62)

    def test_carregar_devolve_copia_independente(self):
        copia = carregar_blosum62()
        copia["A"]["A"] = 99
        self.assertEqual(BLOSUM62["A"]["A"], 4)
        self.assertEqual(carregar_blosum62(), BLOSUM62)


class TestPam250(unittest.TestCase):
    def test_tem_23_simbolos(self):
        self.assertEqual(set(PAM250), set(AMINOACIDOS) | set("BZX"))

    def test_nao_tem_gap_nem_simbolo_de_paragem(self):
        for simbolo in (GAP, "*"):
            self.assertNotIn(simbolo, PAM250)
            for linha in PAM250.values():
                self.assertNotIn(simbolo, linha)

    def test_e_quadrada_e_simetrica(self):
        for a in PAM250:
            self.assertEqual(set(PAM250[a]), set(PAM250))
            for b in PAM250:
                self.assertEqual(PAM250[a][b], PAM250[b][a])

    def test_passa_a_validacao(self):
        self.assertIsNone(validar_matriz(PAM250))

    def test_diagonal_conhecida_da_literatura(self):
        esperada = dict(A=2, R=6, N=2, D=4, C=12, Q=4, E=4, G=5, H=6, I=5,
                        L=6, K=5, M=6, F=9, P=6, S=2, T=3, W=17, Y=10, V=4)
        for aminoacido, valor in esperada.items():
            with self.subTest(aminoacido=aminoacido):
                self.assertEqual(PAM250[aminoacido][aminoacido], valor)

    def test_valores_fora_da_diagonal(self):
        esperados = {("C", "W"): -8, ("F", "Y"): 7, ("I", "V"): 4,
                     ("D", "E"): 3, ("K", "R"): 3, ("L", "M"): 4,
                     ("W", "A"): -6, ("B", "D"): 3, ("Z", "E"): 3,
                     ("X", "X"): -1}
        for (a, b), valor in esperados.items():
            with self.subTest(par=(a, b)):
                self.assertEqual(PAM250[a][b], valor)

    def test_alias_em_minusculas(self):
        self.assertIs(pam250, PAM250)

    def test_carregar_devolve_copia_independente(self):
        copia = carregar_pam250()
        copia["A"]["A"] = 99
        self.assertEqual(PAM250["A"]["A"], 2)
        self.assertEqual(carregar_pam250(), PAM250)

    def test_difere_da_blosum62(self):
        self.assertNotEqual(PAM250["T"]["T"], BLOSUM62["T"]["T"])
        self.assertNotEqual(PAM250, BLOSUM62)


class TestMatrizDna(unittest.TestCase):
    def test_valores_das_aulas(self):
        self.assertEqual(MATRIZ_DNA["A"]["A"], 5)
        self.assertEqual(MATRIZ_DNA["A"]["G"], -2)
        self.assertEqual(MATRIZ_DNA["C"]["G"], -3)
        self.assertEqual(MATRIZ_DNA["G"]["T"], -1)

    def test_sem_gap_e_valida(self):
        self.assertEqual(set(MATRIZ_DNA), set("ACGT"))
        validar_matriz(MATRIZ_DNA)


class TestCarregarMatriz(unittest.TestCase):
    def test_texto_valido(self):
        matriz = carregar_matriz("  A  C\nA  1 -1\nC -1  1\n")
        self.assertEqual(matriz, {"A": {"A": 1, "C": -1},
                                  "C": {"A": -1, "C": 1}})

    def test_ignora_linhas_vazias(self):
        matriz = carregar_matriz("\n  A\n\nA 3\n\n")
        self.assertEqual(matriz, {"A": {"A": 3}})

    def test_tipo_invalido(self):
        with self.assertRaises(TypeError):
            carregar_matriz(None)

    def test_texto_sem_corpo(self):
        for texto in ("", "   \n  ", "  A  C"):
            with self.subTest(texto=texto):
                with self.assertRaises(ValueError):
                    carregar_matriz(texto)

    def test_linha_com_numero_errado_de_valores(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  C\nA 1\nC -1 1")

    def test_linha_com_valores_a_mais(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  C\nA 1 -1 5\nC -1 1")

    def test_valor_nao_inteiro(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  C\nA 1 x\nC x 1")

    def test_matriz_assimetrica(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  C\nA 1 2\nC 3 1")

    def test_linhas_diferentes_do_cabecalho(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  C\nA 1 0\nB 0 1")

    def test_rejeita_simbolo_de_gap(self):
        with self.assertRaises(ValueError):
            carregar_matriz("  A  -\nA 1 -4\n- -4 1")


class TestValidarMatriz(unittest.TestCase):
    def test_matriz_valida_devolve_none(self):
        self.assertIsNone(validar_matriz({"A": {"A": 1}}))

    def test_nao_dicionario(self):
        for valor in (None, [["A"]], "ACGT", 5):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    validar_matriz(valor)

    def test_vazia(self):
        with self.assertRaises(ValueError):
            validar_matriz({})

    def test_valores_nao_numericos_ou_nao_finitos(self):
        for valor in ("x", None, True, float("nan"), float("inf")):
            with self.subTest(valor=valor):
                with self.assertRaises(ValueError):
                    validar_matriz({"A": {"A": valor}})

    def test_simbolo_de_gap(self):
        matriz = {"A": {"A": 1, "-": 0}, "-": {"A": 0, "-": 0}}
        with self.assertRaises(ValueError):
            validar_matriz(matriz)

    def test_simbolo_invalido(self):
        for simbolo in ("AB", 1, ""):
            with self.subTest(simbolo=simbolo):
                with self.assertRaises(ValueError):
                    validar_matriz({simbolo: {simbolo: 1}})

    def test_linha_que_nao_e_dicionario(self):
        with self.assertRaises(ValueError):
            validar_matriz({"A": [1]})

    def test_nao_quadrada(self):
        with self.assertRaises(ValueError):
            validar_matriz({"A": {"A": 1, "C": 0}, "C": {"C": 1}})

    def test_assimetrica(self):
        matriz = {"A": {"A": 1, "C": 0}, "C": {"A": 5, "C": 1}}
        with self.assertRaises(ValueError):
            validar_matriz(matriz)


class TestCriarMatrizSimples(unittest.TestCase):
    def test_valores_por_omissao(self):
        matriz = criar_matriz_simples("ACGT")
        self.assertEqual(matriz["A"]["A"], 1)
        self.assertEqual(matriz["A"]["C"], -1)
        self.assertEqual(len(matriz), 4)

    def test_valores_personalizados(self):
        self.assertEqual(
            criar_matriz_simples("AC", 2, -1),
            {"A": {"A": 2, "C": -1}, "C": {"A": -1, "C": 2}},
        )

    def test_alfabeto_em_minusculas(self):
        self.assertEqual(criar_matriz_simples("ac"),
                         criar_matriz_simples("AC"))

    def test_um_simbolo(self):
        self.assertEqual(criar_matriz_simples("A"), {"A": {"A": 1}})

    def test_simbolos_repetidos(self):
        with self.assertRaises(ValueError):
            criar_matriz_simples("AAC")

    def test_alfabeto_vazio(self):
        with self.assertRaises(ValueError):
            criar_matriz_simples("")

    def test_alfabeto_com_gap(self):
        with self.assertRaises(ValueError):
            criar_matriz_simples("A-")

    def test_tipo_invalido(self):
        with self.assertRaises(TypeError):
            criar_matriz_simples(["A", "C"])


if __name__ == "__main__":
    unittest.main()
