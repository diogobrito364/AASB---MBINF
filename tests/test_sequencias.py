"""Testes unitários de ``bioinf.sequencias``.

Executar a partir da raiz do projeto::

    pytest
    python -m unittest discover
"""

import unittest

from bioinf.sequencias import (
    CODAO_STOP,
    CODIGO_GENETICO,
    complemento,
    complemento_reverso,
    contar_nucleotidos,
    dividir_codoes,
    encontrar_proteinas,
    limpar_sequencia,
    percentagem_gc,
    retrotranscrever,
    reverso,
    sequencia_aleatoria,
    transcrever,
    transcrever_de_molde,
    traduzir,
    traduzir_seis_grelhas,
    validar_dna,
    validar_proteina,
    validar_rna,
)

TIPOS_INVALIDOS = (123, None, ["A", "T"], 3.5, b"ATG")


class TestLimparSequencia(unittest.TestCase):
    def test_remove_espacos_e_converte_para_maiusculas(self):
        self.assertEqual(limpar_sequencia("atagcaggaa ctacaagtac"),
                         "ATAGCAGGAACTACAAGTAC")

    def test_remove_numeracao_e_mudancas_de_linha(self):
        self.assertEqual(limpar_sequencia("1 atg\n4 gcc"), "ATGGCC")

    def test_string_vazia(self):
        self.assertEqual(limpar_sequencia(""), "")

    def test_tipo_invalido_levanta_type_error(self):
        with self.assertRaises(TypeError):
            limpar_sequencia(None)


class TestValidacao(unittest.TestCase):
    def test_dna_valido_maiusculas_e_minusculas(self):
        self.assertTrue(validar_dna("ATGC"))
        self.assertTrue(validar_dna("aTgc"))

    def test_dna_invalido(self):
        for seq in ("ATGU", "ATGN", "AT GC", "ATG1", "AXE"):
            with self.subTest(seq=seq):
                self.assertFalse(validar_dna(seq))

    def test_sequencia_vazia_e_valida(self):
        self.assertTrue(validar_dna(""))
        self.assertTrue(validar_rna(""))
        self.assertTrue(validar_proteina(""))

    def test_rna_valido_e_invalido(self):
        self.assertTrue(validar_rna("ACGU"))
        self.assertFalse(validar_rna("ACGT"))

    def test_proteina_canonica(self):
        self.assertTrue(validar_proteina("ACDEFGHIKLMNPQRSTVWY"))
        self.assertFalse(validar_proteina("MKB"))
        self.assertFalse(validar_proteina("MK_"))

    def test_proteina_com_ambiguos(self):
        self.assertTrue(validar_proteina("MKBZX", permitir_ambiguos=True))
        self.assertFalse(validar_proteina("MKJ", permitir_ambiguos=True))

    def test_um_unico_simbolo(self):
        self.assertTrue(validar_dna("A"))
        self.assertFalse(validar_dna("U"))

    def test_tipo_invalido_levanta_type_error(self):
        for funcao in (validar_dna, validar_rna, validar_proteina):
            for valor in TIPOS_INVALIDOS:
                with self.subTest(funcao=funcao.__name__, valor=valor):
                    with self.assertRaises(TypeError):
                        funcao(valor)


class TestComposicao(unittest.TestCase):
    def test_contar_nucleotidos_normal(self):
        self.assertEqual(contar_nucleotidos("AATTCCGG"),
                         {"A": 2, "C": 2, "G": 2, "T": 2})

    def test_contar_devolve_sempre_quatro_chaves(self):
        self.assertEqual(contar_nucleotidos("AAA"),
                         {"A": 3, "C": 0, "G": 0, "T": 0})

    def test_contar_vazia(self):
        self.assertEqual(contar_nucleotidos(""),
                         {"A": 0, "C": 0, "G": 0, "T": 0})

    def test_contar_minusculas(self):
        self.assertEqual(contar_nucleotidos("acgt")["C"], 1)

    def test_contar_simbolo_invalido(self):
        with self.assertRaises(ValueError):
            contar_nucleotidos("ATGX")

    def test_contar_tipo_invalido(self):
        with self.assertRaises(TypeError):
            contar_nucleotidos(123)

    def test_gc_valores_conhecidos(self):
        self.assertEqual(percentagem_gc("ATGC"), 50.0)
        self.assertEqual(percentagem_gc("GGCC"), 100.0)
        self.assertEqual(percentagem_gc("ATAT"), 0.0)

    def test_gc_sequencia_vazia_devolve_zero(self):
        self.assertEqual(percentagem_gc(""), 0.0)

    def test_gc_devolve_float(self):
        self.assertIsInstance(percentagem_gc("ATGC"), float)
        self.assertIsInstance(percentagem_gc(""), float)

    def test_gc_aceita_rna(self):
        self.assertEqual(percentagem_gc("AUGC"), 50.0)

    def test_gc_rejeita_mistura_de_t_e_u(self):
        with self.assertRaises(ValueError):
            percentagem_gc("ATUG")

    def test_gc_tipo_invalido(self):
        with self.assertRaises(TypeError):
            percentagem_gc(None)


class TestComplementoReverso(unittest.TestCase):
    def test_complemento_normal(self):
        self.assertEqual(complemento("ATGC"), "TACG")
        self.assertEqual(complemento("AAAATTTT"), "TTTTAAAA")

    def test_complemento_minusculas_devolve_maiusculas(self):
        self.assertEqual(complemento("atgc"), "TACG")

    def test_complemento_vazia_e_um_simbolo(self):
        self.assertEqual(complemento(""), "")
        self.assertEqual(complemento("G"), "C")

    def test_complemento_dupla_aplicacao_devolve_original(self):
        self.assertEqual(complemento(complemento("GATTACA")), "GATTACA")

    def test_complemento_simbolo_invalido(self):
        for seq in ("ATGX", "ATG123", "ATG C", "ATGN", "AUG"):
            with self.subTest(seq=seq):
                with self.assertRaises(ValueError):
                    complemento(seq)

    def test_complemento_tipo_invalido(self):
        for valor in TIPOS_INVALIDOS:
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    complemento(valor)

    def test_reverso(self):
        self.assertEqual(reverso("atgc"), "CGTA")
        self.assertEqual(reverso(""), "")
        self.assertEqual(reverso("M"), "M")

    def test_reverso_tipo_invalido(self):
        with self.assertRaises(TypeError):
            reverso(123)

    def test_complemento_reverso_exemplos_das_aulas(self):
        self.assertEqual(complemento_reverso(""), "")
        self.assertEqual(complemento_reverso("ACGGT"), "ACCGT")
        self.assertEqual(complemento_reverso("GCCC"), "GGGC")

    def test_complemento_reverso_palindromo_de_restricao(self):
        # GAATTC (EcoRI) é igual ao seu complemento reverso
        self.assertEqual(complemento_reverso("GAATTC"), "GAATTC")

    def test_complemento_reverso_involucao(self):
        seq = "GATTACAGATTACA"
        self.assertEqual(complemento_reverso(complemento_reverso(seq)), seq)

    def test_complemento_reverso_invalido(self):
        with self.assertRaises(ValueError):
            complemento_reverso("ATGZ")


class TestTranscricao(unittest.TestCase):
    def test_transcrever_exemplo_das_aulas(self):
        self.assertEqual(transcrever("aaTTaGt"), "AAUUAGU")

    def test_transcrever_vazia(self):
        self.assertEqual(transcrever(""), "")

    def test_transcrever_rejeita_rna_e_tipo_invalido(self):
        with self.assertRaises(ValueError):
            transcrever("AUG")
        with self.assertRaises(TypeError):
            transcrever(5)

    def test_transcrever_de_molde(self):
        # molde 5'-TCAT-3' -> mRNA 5'-AUGA-3'
        self.assertEqual(transcrever_de_molde("TCAT"), "AUGA")

    def test_transcrever_de_molde_invalido(self):
        with self.assertRaises(ValueError):
            transcrever_de_molde("TCAU")

    def test_retrotranscrever(self):
        self.assertEqual(retrotranscrever("AUGC"), "ATGC")
        self.assertEqual(retrotranscrever(""), "")

    def test_retrotranscrever_rejeita_dna(self):
        with self.assertRaises(ValueError):
            retrotranscrever("ATGC")

    def test_ida_e_volta(self):
        seq = "ATGGCCTAA"
        self.assertEqual(retrotranscrever(transcrever(seq)), seq)


class TestCodigoGenetico(unittest.TestCase):
    def test_tem_64_codoes(self):
        self.assertEqual(len(CODIGO_GENETICO), 64)

    def test_21_simbolos_distintos(self):
        self.assertEqual(len(set(CODIGO_GENETICO.values())), 21)

    def test_tres_codoes_de_paragem(self):
        paragens = {c for c, a in CODIGO_GENETICO.items() if a == CODAO_STOP}
        self.assertEqual(paragens, {"TAA", "TAG", "TGA"})

    def test_codoes_conhecidos_da_literatura(self):
        esperados = {"ATG": "M", "TGG": "W", "TTT": "F", "GGG": "G",
                     "CGA": "R", "AGA": "R", "TCA": "S", "AGC": "S"}
        for codao, aminoacido in esperados.items():
            with self.subTest(codao=codao):
                self.assertEqual(CODIGO_GENETICO[codao], aminoacido)


class TestTraducao(unittest.TestCase):
    def test_dividir_codoes_normal(self):
        self.assertEqual(dividir_codoes("ATGGCC"), ["ATG", "GCC"])

    def test_dividir_codoes_ignora_fragmento_final(self):
        self.assertEqual(dividir_codoes("ATGGCCA"), ["ATG", "GCC"])
        self.assertEqual(dividir_codoes("ATGGCCAT"), ["ATG", "GCC"])

    def test_dividir_codoes_com_fase(self):
        self.assertEqual(dividir_codoes("ATGGCCA", fase=1), ["TGG", "CCA"])
        self.assertEqual(dividir_codoes("ATGGCCA", fase=2), ["GGC"])

    def test_dividir_codoes_casos_limite(self):
        self.assertEqual(dividir_codoes(""), [])
        self.assertEqual(dividir_codoes("AT"), [])
        self.assertEqual(dividir_codoes("ATG"), ["ATG"])
        self.assertEqual(dividir_codoes("ATG", fase=1), [])

    def test_dividir_codoes_fase_invalida(self):
        for fase in (-1, 3, 10):
            with self.subTest(fase=fase):
                with self.assertRaises(ValueError):
                    dividir_codoes("ATGGCC", fase=fase)

    def test_dividir_codoes_dna_invalido(self):
        with self.assertRaises(ValueError):
            dividir_codoes("ATNGCC")
        with self.assertRaises(TypeError):
            dividir_codoes(None)

    def test_traduzir_normal(self):
        self.assertEqual(traduzir("ATGGCCTAA"), "MA" + CODAO_STOP)
        self.assertEqual(traduzir("atggcc"), "MA")

    def test_traduzir_vazia_e_incompleta(self):
        self.assertEqual(traduzir(""), "")
        self.assertEqual(traduzir("AT"), "")

    def test_traduzir_parar_no_stop(self):
        self.assertEqual(traduzir("ATGGCCTAAGGG", parar_no_stop=True), "MA")
        self.assertEqual(traduzir("ATGGCCTAAGGG"), "MA" + CODAO_STOP + "G")

    def test_traduzir_parar_no_stop_sem_stop(self):
        self.assertEqual(traduzir("ATGGCC", parar_no_stop=True), "MA")

    def test_traduzir_com_fase(self):
        self.assertEqual(traduzir("AATGGCC", fase=1), "MA")

    def test_traduzir_invalidos(self):
        with self.assertRaises(ValueError):
            traduzir("ATGNNN")
        with self.assertRaises(TypeError):
            traduzir(123)
        with self.assertRaises(ValueError):
            traduzir("ATG", fase=5)

    def test_seis_grelhas_chaves(self):
        grelhas = traduzir_seis_grelhas("ATGAAATAG")
        self.assertEqual(sorted(grelhas), ["+1", "+2", "+3", "-1", "-2", "-3"])

    def test_seis_grelhas_valores_conhecidos(self):
        grelhas = traduzir_seis_grelhas("ATGAAATAG")
        self.assertEqual(grelhas["+1"], "MK" + CODAO_STOP)
        # complemento reverso: CTATTTCAT -> L F H
        self.assertEqual(grelhas["-1"], "LFH")

    def test_seis_grelhas_vazia(self):
        self.assertEqual(set(traduzir_seis_grelhas("").values()), {""})

    def test_seis_grelhas_invalida(self):
        with self.assertRaises(ValueError):
            traduzir_seis_grelhas("ATGX")


class TestEncontrarProteinas(unittest.TestCase):
    def test_proteina_simples(self):
        self.assertEqual(encontrar_proteinas("ATGAAATAG"), ["MK"])

    def test_duas_proteinas_na_mesma_grelha_ordenadas(self):
        self.assertEqual(
            encontrar_proteinas("ATGAAATAGATGCCCTGA"), ["MK", "MP"]
        )

    def test_orf_sem_stop_e_descartada(self):
        self.assertEqual(encontrar_proteinas("ATGAAA"), [])

    def test_m_interno_nao_inicia_nova_proteina(self):
        self.assertEqual(encontrar_proteinas("ATGATGAAATAG"), ["MMK"])

    def test_proteina_na_cadeia_complementar(self):
        # complemento reverso de ATGAAATAG
        self.assertEqual(encontrar_proteinas("CTATTTCAT"), ["MK"])

    def test_ordenacao_por_comprimento_decrescente(self):
        resultado = encontrar_proteinas("ATGAAAAAATAGATGCCCTGA")
        self.assertEqual(resultado, ["MKK", "MP"])

    def test_comprimento_minimo(self):
        dna = "ATGAAAAAATAGATGCCCTGA"
        self.assertEqual(encontrar_proteinas(dna, comprimento_minimo=3),
                         ["MKK"])
        self.assertEqual(encontrar_proteinas(dna, comprimento_minimo=10), [])

    def test_sequencia_vazia_ou_sem_m(self):
        self.assertEqual(encontrar_proteinas(""), [])
        self.assertEqual(encontrar_proteinas("TTTTTTTTT"), [])

    def test_comprimento_minimo_invalido(self):
        with self.assertRaises(ValueError):
            encontrar_proteinas("ATGAAATAG", comprimento_minimo=0)

    def test_dna_invalido_e_tipo_invalido(self):
        with self.assertRaises(ValueError):
            encontrar_proteinas("ATGXAATAG")
        with self.assertRaises(TypeError):
            encontrar_proteinas(None)


class TestSequenciaAleatoria(unittest.TestCase):
    def test_tamanho_e_alfabeto(self):
        seq = sequencia_aleatoria(200, semente=1)
        self.assertEqual(len(seq), 200)
        self.assertTrue(validar_dna(seq))

    def test_tamanho_zero(self):
        self.assertEqual(sequencia_aleatoria(0), "")

    def test_reprodutivel_com_semente(self):
        self.assertEqual(sequencia_aleatoria(50, semente=42),
                         sequencia_aleatoria(50, semente=42))

    def test_alfabeto_personalizado(self):
        seq = sequencia_aleatoria(100, alfabeto="AC", semente=3)
        self.assertEqual(set(seq) - {"A", "C"}, set())

    def test_sem_semente_funciona(self):
        self.assertEqual(len(sequencia_aleatoria(10)), 10)

    def test_tamanho_negativo(self):
        with self.assertRaises(ValueError):
            sequencia_aleatoria(-1)

    def test_alfabeto_vazio(self):
        with self.assertRaises(ValueError):
            sequencia_aleatoria(5, alfabeto="")

    def test_tamanho_com_tipo_invalido(self):
        for valor in ("5", 2.5, None, True):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    sequencia_aleatoria(valor)


if __name__ == "__main__":
    unittest.main()
