"""Testes unitários de ``bioinf.motifs``.

Os valores de referência de PWM/PSSM vêm das saídas guardadas no notebook
``AASB_2026_11_20_PWM_PSSM``. Os padrões PROSITE reais usados (PS00001,
PS00004, PS00005, PS00014, PS00017 e PS00028) foram confirmados na base
PROSITE ou em documentação que a reproduz; os restantes casos PROSITE são
sintéticos e identificados como tal.
"""

import math
import unittest

from bioinf.motifs import (
    AMINOACIDOS,
    ENZIMAS,
    IUPAC_DNA,
    PSSM,
    PWM,
    PROSITE2re,
    enzyme2re,
    fragmentar,
    iupac2re,
    posicao_corte,
    posicoes_corte,
    prob_seq,
    procurar_padrao,
    procurar_regex,
    pwm,
    seq_mais_provavel,
)

SEQS_AULA = ["ACGT", "ACCG", "ACCT", "ACGT", "CGAT"]
SEQS_AULA_2 = ["ATTG", "ATCG", "ATTC", "ACTC"]
# Caso em que dois valores teoricamente iguais diferem no último dígito.
SEQS_ARREDONDAMENTO = ["TCC", "CCA", "AGC", "ACC", "CGG", "CTT", "ATT"]


class TestIupac2re(unittest.TestCase):
    def test_bases_simples(self):
        self.assertEqual(iupac2re("ACGT"), "ACGT")

    def test_codigos_de_ambiguidade(self):
        esperados = {
            "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]",
            "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
            "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
        }
        for codigo, regex in esperados.items():
            with self.subTest(codigo=codigo):
                self.assertEqual(iupac2re(codigo), regex)

    def test_tabela_tem_15_codigos(self):
        self.assertEqual(len(IUPAC_DNA), 15)

    def test_padrao_misto_e_minusculas(self):
        self.assertEqual(iupac2re("GTYRAC"), "GT[CT][AG]AC")
        self.assertEqual(iupac2re("gtyrac"), "GT[CT][AG]AC")

    def test_um_simbolo(self):
        self.assertEqual(iupac2re("N"), "[ACGT]")

    def test_simbolos_invalidos(self):
        for padrao in ("ATGX", "AUG", "AT GC", "AT-C", "A1"):
            with self.subTest(padrao=padrao):
                with self.assertRaises(ValueError):
                    iupac2re(padrao)

    def test_padrao_vazio(self):
        with self.assertRaises(ValueError):
            iupac2re("")

    def test_tipo_invalido(self):
        for valor in (None, 5, ["A"]):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    iupac2re(valor)


class TestProcurarRegex(unittest.TestCase):
    def test_exemplo_das_aulas(self):
        resultado = procurar_regex("AATTTAGTTGACTTG", "A[AGC]TT")
        self.assertEqual(resultado,
                         [(0, "AATT"), (5, "AGTT"), (10, "ACTT")])

    def test_ocorrencias_sobrepostas_por_omissao(self):
        self.assertEqual(procurar_regex("AAA", "AA"),
                         [(0, "AA"), (1, "AA")])

    def test_sem_sobreposicao(self):
        self.assertEqual(procurar_regex("AAAA", "AA", sobrepostas=False),
                         [(0, "AA"), (2, "AA")])

    def test_sem_ocorrencias(self):
        self.assertEqual(procurar_regex("AAAA", "GG"), [])
        self.assertEqual(procurar_regex("AAAA", "GG", False), [])

    def test_sequencia_vazia_nao_tem_ocorrencias(self):
        self.assertEqual(procurar_regex("", "A"), [])

    def test_sequencia_minuscula_e_convertida(self):
        self.assertEqual(procurar_regex("gattaca", "TT"), [(2, "TT")])

    def test_grupos_na_expressao_nao_alteram_o_resultado(self):
        self.assertEqual(procurar_regex("GATTACA", "(A)(T)"), [(1, "AT")])

    def test_ocorrencia_de_um_simbolo(self):
        self.assertEqual(procurar_regex("A", "A"), [(0, "A")])

    def test_escape_de_algarismo_nao_e_alterado(self):
        # Regressão: \d era convertido em \D (não numérico).
        self.assertEqual(procurar_regex("AB1C2", r"\d"),
                         [(2, "1"), (4, "2")])
        self.assertEqual(procurar_regex("AB1C2", r"\d", sobrepostas=False),
                         [(2, "1"), (4, "2")])

    def test_escape_de_nao_algarismo_continua_a_funcionar(self):
        self.assertEqual(procurar_regex("AB1", r"\D"), [(0, "A"), (1, "B")])

    def test_escape_de_fronteira_de_palavra_nao_e_alterado(self):
        # Regressão: \b era convertido em \B.
        self.assertEqual(procurar_regex("AAA TTT", r"\bT"), [(4, "T")])
        self.assertEqual(procurar_regex("AAA TTT", r"A\b"), [(2, "A")])

    def test_escape_de_espaco_nao_e_alterado(self):
        self.assertEqual(procurar_regex("AT GC", r"\s"), [(2, " ")])

    def test_flag_global_i_e_preservada(self):
        # Regressão: (?i) era convertido em (?I) e dava erro.
        self.assertEqual(procurar_regex("atg", "(?i)atg"), [(0, "ATG")])
        self.assertEqual(procurar_regex("atg", "(?i)atg", sobrepostas=False),
                         [(0, "ATG")])

    def test_flag_i_com_ocorrencias_sobrepostas(self):
        self.assertEqual(procurar_regex("aaa", "(?i)aa"),
                         [(0, "AA"), (1, "AA")])

    def test_expressao_em_minusculas_nao_e_convertida(self):
        self.assertEqual(procurar_regex("ATG", "atg"), [])
        self.assertEqual(procurar_regex("ATG", "atg", sobrepostas=False), [])

    def test_ancoras_respeitam_o_inicio_real_da_sequencia(self):
        self.assertEqual(procurar_regex("AAA", "^A"), [(0, "A")])
        self.assertEqual(procurar_regex("AAA", "A$"), [(2, "A")])

    def test_lookbehind_ve_os_carateres_anteriores(self):
        self.assertEqual(procurar_regex("GAC", "(?<=G)A"), [(1, "A")])

    def test_expressao_que_aceita_a_cadeia_vazia(self):
        self.assertEqual(procurar_regex("AT", "G*"),
                         [(0, ""), (1, ""), (2, "")])

    def test_procurar_padrao_continua_a_aceitar_minusculas(self):
        self.assertEqual(procurar_padrao("AATTGATT", "ratt"),
                         [(0, "AATT"), (4, "GATT")])

    def test_expressao_invalida(self):
        with self.assertRaises(ValueError):
            procurar_regex("AAA", "(A")
        with self.assertRaises(ValueError):
            procurar_regex("AAA", "(A", sobrepostas=False)

    def test_expressao_vazia(self):
        with self.assertRaises(ValueError):
            procurar_regex("AAA", "")

    def test_tipos_invalidos(self):
        with self.assertRaises(TypeError):
            procurar_regex(None, "A")
        with self.assertRaises(TypeError):
            procurar_regex("AAA", 5)


class TestProcurarPadrao(unittest.TestCase):
    def test_ambiguidade_r(self):
        self.assertEqual(procurar_padrao("AATTGATT", "RATT"),
                         [(0, "AATT"), (4, "GATT")])

    def test_padrao_fixo(self):
        self.assertEqual(procurar_padrao("GATCGATC", "GATC"),
                         [(0, "GATC"), (4, "GATC")])

    def test_ambiguidade_n_com_sobreposicao(self):
        self.assertEqual(procurar_padrao("AAAA", "AN"),
                         [(0, "AA"), (1, "AA"), (2, "AA")])

    def test_sem_sobreposicao(self):
        self.assertEqual(procurar_padrao("AAAA", "AN", sobrepostas=False),
                         [(0, "AA"), (2, "AA")])

    def test_sem_ocorrencias(self):
        self.assertEqual(procurar_padrao("AAAA", "GY"), [])

    def test_padrao_invalido_e_tipos(self):
        with self.assertRaises(ValueError):
            procurar_padrao("AAAA", "AX")
        with self.assertRaises(ValueError):
            procurar_padrao("AAAA", "")
        with self.assertRaises(TypeError):
            procurar_padrao(None, "A")
        with self.assertRaises(TypeError):
            procurar_padrao("AAAA", None)


class TestPROSITE2re(unittest.TestCase):
    def test_n_glicosilacao_ps00001(self):
        self.assertEqual(PROSITE2re("N-{P}-[ST]-{P}."), "N[^P][ST][^P]")

    def test_p_loop_ps00017(self):
        self.assertEqual(PROSITE2re("[AG]-x(4)-G-K-[ST]."),
                         "[AG].{4}GK[ST]")

    def test_dedo_de_zinco_c2h2_ps00028(self):
        padrao = "C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H."
        self.assertEqual(PROSITE2re(padrao),
                         "C.{2,4}C.{3}[LIVMFYWC].{8}H.{3,5}H")

    def test_outros_padroes_reais_do_prosite(self):
        casos = {
            "[RK](2)-x-[ST].": "[RK]{2}.[ST]",              # PS00004
            "[ST]-x-[RK].": "[ST].[RK]",                    # PS00005
            "[KRHQSA]-[DENQ]-E-L>.": "[KRHQSA][DENQ]EL$",   # PS00014
        }
        for padrao, regex in casos.items():
            with self.subTest(padrao=padrao):
                self.assertEqual(PROSITE2re(padrao), regex)

    def test_ancora_c_terminal_dentro_de_parentesis_reto(self):
        # Na notação PROSITE, S-[T>] reconhece «ST» e «S» no fim da sequência.
        er = PROSITE2re("S-[T>]")
        self.assertEqual(procurar_regex("MAST", er), [(2, "ST")])
        self.assertEqual(procurar_regex("MAS", er), [(2, "S")])
        self.assertEqual(procurar_regex("MASA", er), [])

    def test_ponto_final_e_opcional(self):
        self.assertEqual(PROSITE2re("N-{P}-[ST]-{P}"), "N[^P][ST][^P]")

    def test_minusculas_equivalem(self):
        self.assertEqual(PROSITE2re("n-{p}-[st]-{p}"), "N[^P][ST][^P]")

    def test_ancoras_sinteticas(self):
        self.assertEqual(PROSITE2re("<M-x(2,3)-[LI]>"), "^M.{2,3}[LI]$")
        self.assertEqual(PROSITE2re("<M-A"), "^MA")
        self.assertEqual(PROSITE2re("A-C>"), "AC$")

    def test_ancora_dentro_de_classe(self):
        self.assertEqual(PROSITE2re("A-[GC>]"), "A(?:[GC]|$)")
        self.assertEqual(PROSITE2re("[<M]-A"), "(?:[M]|^)A")

    def test_repeticoes_em_todos_os_tipos_de_elemento(self):
        self.assertEqual(PROSITE2re("A(3)"), "A{3}")
        self.assertEqual(PROSITE2re("{P}(2)"), "[^P]{2}")
        self.assertEqual(PROSITE2re("[ST](2,3)"), "[ST]{2,3}")
        self.assertEqual(PROSITE2re("x(0,2)"), ".{0,2}")

    def test_elemento_unico(self):
        self.assertEqual(PROSITE2re("x"), ".")
        self.assertEqual(PROSITE2re("W"), "W")

    def test_procura_n_glicosilacao_numa_sequencia(self):
        er = PROSITE2re("N-{P}-[ST]-{P}.")
        self.assertEqual(procurar_regex("MKNASTAAC", er), [(2, "NAST")])
        self.assertEqual(procurar_regex("MKNPSTAAC", er), [])

    def test_procura_dedo_de_zinco_sintetico(self):
        seq = "C" + "AA" + "C" + "GGG" + "L" + "A" * 8 + "H" + "GGG" + "H"
        er = PROSITE2re("C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H.")
        self.assertEqual(procurar_regex(seq, er), [(0, seq)])

    def test_procura_com_ancoras(self):
        er = PROSITE2re("<M-x(2)-[LI]>")
        self.assertEqual(procurar_regex("MAAL", er), [(0, "MAAL")])
        self.assertEqual(procurar_regex("MAALK", er), [])
        self.assertEqual(procurar_regex("AMAAL", er), [])

    def test_padrao_vazio_ou_sem_elementos(self):
        for padrao in ("", ".", "<", ">", "<>."):
            with self.subTest(padrao=padrao):
                with self.assertRaises(ValueError):
                    PROSITE2re(padrao)

    def test_elementos_invalidos(self):
        invalidos = ("A--C", "A-", "-A", "A B", "A-1", "[]", "{}", "[<]",
                     "A(", "A()", "x(a)", "(2)", "[AC", "AC}")
        for padrao in invalidos:
            with self.subTest(padrao=padrao):
                with self.assertRaises(ValueError):
                    PROSITE2re(padrao)

    def test_aminoacidos_invalidos(self):
        for padrao in ("B", "[AB]", "{JK}", "A-O-C"):
            with self.subTest(padrao=padrao):
                with self.assertRaises(ValueError):
                    PROSITE2re(padrao)

    def test_intervalos_invalidos(self):
        for padrao in ("x(3,2)", "x(0,0)"):
            with self.subTest(padrao=padrao):
                with self.assertRaises(ValueError):
                    PROSITE2re(padrao)

    def test_tipo_invalido(self):
        with self.assertRaises(TypeError):
            PROSITE2re(None)


class TestEnzimas(unittest.TestCase):
    def test_enzyme2re_sitio_fixo(self):
        self.assertEqual(enzyme2re("G^AATTC"), "GAATTC")
        self.assertEqual(enzyme2re("GAATTC"), "GAATTC")

    def test_enzyme2re_com_ambiguidades(self):
        self.assertEqual(enzyme2re("GTY^RAC"), "GT[CT][AG]AC")
        self.assertEqual(enzyme2re("gty^rac"), "GT[CT][AG]AC")

    def test_enzyme2re_erros(self):
        for site in ("", "G^AA^TTC", "G^AATTX", "^"):
            with self.subTest(site=site):
                with self.assertRaises(ValueError):
                    enzyme2re(site)
        with self.assertRaises(TypeError):
            enzyme2re(None)

    def test_posicao_corte(self):
        self.assertEqual(posicao_corte("G^AATTC"), 1)
        self.assertEqual(posicao_corte("CTGCA^G"), 5)
        self.assertEqual(posicao_corte("^GATC"), 0)
        self.assertEqual(posicao_corte("GATC^"), 4)
        self.assertEqual(posicao_corte("gg^cc"), 2)

    def test_posicao_corte_erros(self):
        for site in ("GAATTC", "G^AA^TTC", "G^AATTX", ""):
            with self.subTest(site=site):
                with self.assertRaises(ValueError):
                    posicao_corte(site)
        with self.assertRaises(TypeError):
            posicao_corte(5)

    def test_posicoes_corte_ecori(self):
        seq = "AAGAATTCAAGAATTCTT"
        self.assertEqual(posicoes_corte(seq, "G^AATTC"), [3, 11])

    def test_posicoes_corte_sem_sitio(self):
        self.assertEqual(posicoes_corte("AAAAAA", "G^AATTC"), [])
        self.assertEqual(posicoes_corte("", "G^AATTC"), [])

    def test_posicoes_corte_sitios_sobrepostos(self):
        self.assertEqual(posicoes_corte("AAA", "A^A"), [1, 2])

    def test_cortes_nas_extremidades_sao_ignorados(self):
        self.assertEqual(posicoes_corte("GATCAA", "^GATC"), [])
        self.assertEqual(posicoes_corte("AAGATC", "GATC^"), [])
        self.assertEqual(posicoes_corte("GATCGATCAA", "GATC^"), [4, 8])

    def test_posicoes_corte_com_ambiguidade(self):
        # GTY^RAC reconhece GTCAAC (índice 2) e GTTGAC (índice 10);
        # o corte fica 3 bases depois do início de cada sítio.
        seq = "TTGTCAACTTGTTGACTT"
        self.assertEqual(posicoes_corte(seq, "GTY^RAC"), [5, 13])

    def test_posicoes_corte_minusculas(self):
        self.assertEqual(posicoes_corte("aagaattcaa", "G^AATTC"), [3])

    def test_posicoes_corte_erros(self):
        with self.assertRaises(ValueError):
            posicoes_corte("AAGNATTC", "G^AATTC")
        with self.assertRaises(ValueError):
            posicoes_corte("AAGAATTC", "GAATTC")
        with self.assertRaises(ValueError):
            posicoes_corte("AAGAATTC", "G^AATTX")
        with self.assertRaises(TypeError):
            posicoes_corte(None, "G^AATTC")
        with self.assertRaises(TypeError):
            posicoes_corte("AAGAATTC", None)

    def test_fragmentar_ecori(self):
        seq = "AAGAATTCAAGAATTCTT"
        fragmentos = fragmentar(seq, "G^AATTC")
        self.assertEqual(fragmentos, ["AAG", "AATTCAAG", "AATTCTT"])
        self.assertEqual("".join(fragmentos), seq)

    def test_fragmentar_sem_cortes_devolve_a_sequencia(self):
        self.assertEqual(fragmentar("AAAA", "G^AATTC"), ["AAAA"])
        self.assertEqual(fragmentar("GATCAA", "^GATC"), ["GATCAA"])

    def test_fragmentar_um_simbolo(self):
        self.assertEqual(fragmentar("A", "A^A"), ["A"])

    def test_fragmentar_com_cortes_consecutivos(self):
        self.assertEqual(fragmentar("AAA", "A^A"), ["A", "A", "A"])

    def test_fragmentar_minusculas_devolve_maiusculas(self):
        self.assertEqual(fragmentar("aagaattcaa", "G^AATTC"),
                         ["AAG", "AATTCAA"])

    def test_fragmentar_erros(self):
        with self.assertRaises(ValueError):
            fragmentar("", "G^AATTC")
        with self.assertRaises(ValueError):
            fragmentar("AAXAATTC", "G^AATTC")
        with self.assertRaises(ValueError):
            fragmentar("AAGAATTC", "GAATTC")
        with self.assertRaises(TypeError):
            fragmentar(5, "G^AATTC")

    def test_tabela_de_enzimas_da_literatura(self):
        self.assertEqual(ENZIMAS["EcoRI"], "G^AATTC")
        self.assertEqual(ENZIMAS["HindIII"], "A^AGCTT")
        self.assertEqual(ENZIMAS["SmaI"], "CCC^GGG")
        self.assertEqual(ENZIMAS["PstI"], "CTGCA^G")

    def test_todas_as_enzimas_sao_validas_e_cortam_onde_indicado(self):
        for nome, site in ENZIMAS.items():
            with self.subTest(enzima=nome):
                self.assertEqual(site.count("^"), 1)
                concreto = "".join(IUPAC_DNA[s][0] for s in site if s != "^")
                dna = "TTTT" + concreto + "TTTT"
                fragmentos = fragmentar(dna, site)
                self.assertEqual(len(fragmentos), 2)
                self.assertEqual(len(fragmentos[0]), 4 + posicao_corte(site))
                self.assertEqual("".join(fragmentos), dna)


class TestPWM(unittest.TestCase):
    def test_valores_de_referencia_das_aulas(self):
        p = PWM(SEQS_AULA)
        esperados = {"ACGT": 0.057155921353452224,
                     "AGCT": 0.022862368541380886,
                     "CCCC": 0.004572473708276176}
        for seq, valor in esperados.items():
            with self.subTest(seq=seq):
                self.assertAlmostEqual(p.prob_seq(seq), valor, places=12)

    def test_pseudocontagem_personalizada_das_aulas(self):
        p = PWM(SEQS_AULA_2, pseudocount=0.5)
        esperados = {"ATTG": 0.10633680555555558, "ATCG": 0.04557291666666667,
                     "ATTC": 0.10633680555555558, "ACTC": 0.04557291666666667,
                     "CCCA": 0.00043402777777777775}
        for seq, valor in esperados.items():
            with self.subTest(seq=seq):
                self.assertAlmostEqual(p.prob_seq(seq), valor, places=12)

    def test_cada_coluna_soma_um(self):
        for pseudocount in (0, 0.5, 1, 3):
            p = PWM(SEQS_AULA, pseudocount)
            for coluna in p.pwm:
                with self.subTest(pseudocount=pseudocount):
                    self.assertAlmostEqual(sum(coluna.values()), 1.0)

    def test_sem_pseudocontagem_ha_probabilidades_nulas(self):
        p = PWM(["AC", "AG"], pseudocount=0)
        self.assertEqual(p.pwm[0]["A"], 1.0)
        self.assertEqual(p.pwm[0]["C"], 0.0)
        self.assertEqual(p.prob_seq("AT"), 0.0)

    def test_atributos_e_tamanho(self):
        p = PWM(["acgt", "ACCG"], pseudocount=2, alfabeto="acgt")
        self.assertEqual(p.seqs, ["ACGT", "ACCG"])
        self.assertEqual((p.pseudocount, p.alfabeto), (2, "ACGT"))
        self.assertEqual(len(p), 4)

    def test_repr_mostra_a_matriz(self):
        p = PWM(["AC"])
        self.assertEqual(repr(p), str(p.pwm))

    def test_aceita_tuplo_e_alfabeto_de_proteinas(self):
        p = PWM(("MK", "MR"), alfabeto=AMINOACIDOS)
        self.assertAlmostEqual(p.pwm[0]["M"], 3 / 22)

    def test_motivo_de_um_simbolo_e_uma_sequencia(self):
        p = PWM(["A"])
        self.assertEqual(len(p), 1)
        self.assertAlmostEqual(p.prob_seq("a"), 2 / 5)
        self.assertEqual(p.seq_mais_provavel("CAT"), ["A"])

    def test_prob_seq_com_tamanho_errado(self):
        p = PWM(SEQS_AULA)
        for seq in ("ACG", "ACGTA"):
            with self.subTest(seq=seq):
                with self.assertRaises(ValueError):
                    p.prob_seq(seq)

    def test_prob_seq_com_simbolo_invalido_ou_vazia(self):
        p = PWM(SEQS_AULA)
        with self.assertRaises(ValueError):
            p.prob_seq("ACGN")
        with self.assertRaises(ValueError):
            p.prob_seq("")
        with self.assertRaises(TypeError):
            p.prob_seq(None)

    def test_seq_mais_provavel_exemplos_das_aulas(self):
        p = PWM(SEQS_AULA)
        self.assertEqual(p.seq_mais_provavel("ACATACAGTACA"), ["ACAT"])
        self.assertEqual(p.seq_mais_provavel("TGTGCTGCAGTGCTGATC"),
                         ["TGCT", "CAGT", "TGCT"])

    def test_posicoes_mais_provaveis(self):
        p = PWM(["AC", "AC", "GC"])
        self.assertEqual(p.posicoes_mais_provaveis("TTACGC"), [2])
        p = PWM(SEQS_AULA)
        self.assertEqual(p.posicoes_mais_provaveis("TGTGCTGCAGTGCTGATC"),
                         [2, 7, 10])

    def test_sequencia_do_tamanho_do_motivo(self):
        p = PWM(SEQS_AULA)
        self.assertEqual(p.seq_mais_provavel("acgt"), ["ACGT"])
        self.assertEqual(p.posicoes_mais_provaveis("ACGT"), [0])

    def test_empates_usam_isclose_e_nao_igualdade_exata(self):
        p = PWM(SEQS_ARREDONDAMENTO, pseudocount=0.5)
        seq = "TGAATGCAAAT"
        self.assertNotEqual(p.prob_seq("ATG"), p.prob_seq("TGC"))
        self.assertTrue(math.isclose(p.prob_seq("ATG"), p.prob_seq("TGC")))
        self.assertEqual(p.posicoes_mais_provaveis(seq), [3, 4])
        self.assertEqual(p.seq_mais_provavel(seq), ["ATG", "TGC"])

    def test_probabilidades_pequenas_nao_sao_empates_falsos(self):
        p = PWM(["A" * 30])
        seq = "T" + "A" * 30
        self.assertLess(p.prob_seq("A" * 30), 1e-11)
        self.assertEqual(p.posicoes_mais_provaveis(seq), [1])

    def test_seq_mais_provavel_mais_curta_do_que_o_motivo(self):
        p = PWM(SEQS_AULA)
        with self.assertRaises(ValueError):
            p.seq_mais_provavel("ACG")
        with self.assertRaises(ValueError):
            p.seq_mais_provavel("")
        with self.assertRaises(ValueError):
            p.seq_mais_provavel("ACGTN")
        with self.assertRaises(TypeError):
            p.seq_mais_provavel(None)

    def test_construcao_com_argumentos_invalidos(self):
        with self.assertRaises(TypeError):
            PWM("ACGT")
        with self.assertRaises(TypeError):
            PWM(["ACGT", 5])
        with self.assertRaises(ValueError):
            PWM([])
        with self.assertRaises(ValueError):
            PWM(["ACGT", ""])
        with self.assertRaises(ValueError):
            PWM(["ACGT", "ACG"])
        with self.assertRaises(ValueError):
            PWM(["ACGT", "ACGN"])

    def test_pseudocontagem_invalida(self):
        with self.assertRaises(ValueError):
            PWM(SEQS_AULA, pseudocount=-1)
        for valor in ("1", None, True):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    PWM(SEQS_AULA, pseudocount=valor)

    def test_pseudocontagem_nao_finita(self):
        for valor in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(valor=valor):
                with self.assertRaises(ValueError):
                    PWM(SEQS_AULA, pseudocount=valor)
                with self.assertRaises(ValueError):
                    PSSM(SEQS_AULA, pseudocount=valor)

    def test_alfabeto_invalido(self):
        with self.assertRaises(ValueError):
            PWM(SEQS_AULA, alfabeto="")
        with self.assertRaises(ValueError):
            PWM(SEQS_AULA, alfabeto="ACGG")
        with self.assertRaises(TypeError):
            PWM(SEQS_AULA, alfabeto=["A"])


class TestPSSM(unittest.TestCase):
    def test_valores_de_referencia_das_aulas(self):
        p = PSSM(SEQS_AULA_2)
        esperados = {"ATTG": 3.9068905956085187, "ATCG": 2.9068905956085187,
                     "ATTC": 3.9068905956085187, "ACTC": 2.9068905956085187,
                     "CCCA": -2.0}
        for seq, valor in esperados.items():
            with self.subTest(seq=seq):
                self.assertAlmostEqual(p.score_seq(seq), valor, places=10)

    def test_a_partir_de_um_pwm_das_aulas(self):
        pssm = PSSM(PWM(SEQS_AULA))
        self.assertAlmostEqual(pssm.score_seq("ACCT"), 3.871046779613994,
                               places=10)
        self.assertEqual(pssm.seq_mais_provavel("ACATACAGTACA"), ["ACAT"])

    def test_herda_a_pseudocontagem_do_pwm(self):
        pwm = PWM(SEQS_AULA_2, pseudocount=0.5)
        pssm = PSSM(pwm)
        self.assertEqual(pssm.pseudocount, 0.5)
        self.assertEqual(pssm.pwm, pwm.pwm)
        self.assertEqual(pssm.pssm, PSSM(SEQS_AULA_2, 0.5).pssm)
        self.assertNotEqual(pssm.pssm, PSSM(SEQS_AULA_2).pssm)

    def test_herda_o_alfabeto_do_pwm(self):
        pwm = PWM(["ACGU", "ACGA"], alfabeto="ACGU")
        pssm = PSSM(pwm)
        self.assertEqual(pssm.alfabeto, "ACGU")
        # (2 + 1) / (2 + 4 * 1) = 0.5 e fundo 0.25
        self.assertAlmostEqual(pssm.pssm[0]["A"], math.log2(0.5 / 0.25))

    def test_parametros_explicitos_prevalecem_sobre_o_pwm(self):
        pwm = PWM(SEQS_AULA_2, pseudocount=0.5)
        pssm = PSSM(pwm, pseudocount=2)
        self.assertEqual(pssm.pseudocount, 2)
        self.assertEqual(pssm.pwm, PWM(SEQS_AULA_2, 2).pwm)
        reduzido = PSSM(pwm, alfabeto="ACGT")
        self.assertEqual(reduzido.alfabeto, "ACGT")

    def test_valores_por_omissao_a_partir_de_sequencias(self):
        pssm = PSSM(SEQS_AULA)
        self.assertEqual((pssm.pseudocount, pssm.alfabeto), (1, "ACGT"))
        self.assertIsInstance(pssm, PWM)
        self.assertEqual(len(pssm), 4)

    def test_fundo_uniforme_para_proteinas(self):
        pssm = PSSM(["MK", "MR"], alfabeto=AMINOACIDOS)
        self.assertAlmostEqual(pssm.pssm[0]["M"], math.log2((3 / 22) * 20))

    def test_pontuacao_e_log_da_razao_de_probabilidades(self):
        pwm = PWM(SEQS_AULA)
        pssm = PSSM(pwm)
        for seq in ("ACGT", "CCCC", "TTTT"):
            with self.subTest(seq=seq):
                esperado = math.log2(pwm.prob_seq(seq) * 4 ** len(seq))
                self.assertAlmostEqual(pssm.score_seq(seq), esperado)

    def test_empates_em_todas_as_janelas(self):
        pssm = PSSM(["A", "C", "G", "T"])
        self.assertEqual(pssm.seq_mais_provavel("ACGT"),
                         ["A", "C", "G", "T"])
        self.assertEqual(pssm.posicoes_mais_provaveis("ACGT"), [0, 1, 2, 3])

    def test_tolerancias_distintas_para_pwm_e_pssm(self):
        self.assertEqual(PWM._TOLERANCIA_ABSOLUTA, 0.0)
        self.assertGreater(PSSM._TOLERANCIA_ABSOLUTA, 0.0)

    def test_repr_mostra_as_pontuacoes(self):
        pssm = PSSM(["AC"])
        self.assertEqual(repr(pssm), str(pssm.pssm))

    def test_score_seq_validacoes(self):
        pssm = PSSM(SEQS_AULA)
        with self.assertRaises(ValueError):
            pssm.score_seq("ACG")
        with self.assertRaises(ValueError):
            pssm.score_seq("ACGN")
        with self.assertRaises(ValueError):
            pssm.score_seq("")
        with self.assertRaises(TypeError):
            pssm.score_seq(5)

    def test_pseudocontagem_nula_ou_negativa(self):
        with self.assertRaises(ValueError):
            PSSM(SEQS_AULA, pseudocount=0)
        with self.assertRaises(ValueError):
            PSSM(PWM(SEQS_AULA, pseudocount=0))
        with self.assertRaises(ValueError):
            PSSM(SEQS_AULA, pseudocount=-1)

    def test_argumentos_de_tipo_invalido(self):
        with self.assertRaises(TypeError):
            PSSM(None)
        with self.assertRaises(TypeError):
            PSSM("ACGT")
        for valor in ("1", True):
            with self.subTest(valor=valor):
                with self.assertRaises(TypeError):
                    PSSM(SEQS_AULA, pseudocount=valor)

    def test_sequencias_invalidas_propagam_value_error(self):
        with self.assertRaises(ValueError):
            PSSM(["ACGT", "ACG"])
        with self.assertRaises(ValueError):
            PSSM([])


class TestFuncoesPwmDasAulas(unittest.TestCase):
    def setUp(self):
        self.perfil = pwm(SEQS_AULA_2, pseudocount=0.5)

    def test_pwm_devolve_um_pwm_igual_ao_da_classe(self):
        self.assertIsInstance(self.perfil, PWM)
        self.assertEqual(self.perfil.pwm,
                         PWM(SEQS_AULA_2, pseudocount=0.5).pwm)

    def test_pwm_pseudocontagem_por_omissao_e_a_da_classe(self):
        self.assertEqual(pwm(SEQS_AULA).pwm, PWM(SEQS_AULA).pwm)

    def test_pwm_com_alfabeto_de_proteinas(self):
        perfil = pwm(["AC", "AD"], 1, "ACDE")
        self.assertEqual(perfil.alfabeto, "ACDE")

    def test_matriz_do_exemplo_das_aulas(self):
        primeira = {b: round(v, 2) for b, v in self.perfil.pwm[0].items()}
        self.assertEqual(primeira,
                         {"A": 0.75, "C": 0.08, "G": 0.08, "T": 0.08})

    def test_prob_seq_com_a_assinatura_das_aulas(self):
        # O slide 11 usa probabilidades arredondadas a 2 casas (0.105966);
        # aqui o cálculo é exato: 0.75 * (7/12) * (7/12) * (5/12).
        self.assertAlmostEqual(prob_seq("ATTG", pwm=self.perfil),
                               0.75 * (7 / 12) ** 2 * (5 / 12))
        self.assertAlmostEqual(prob_seq("CCCA", pwm=self.perfil),
                               (1 / 12) * 0.25 * 0.25 * (1 / 12))

    def test_prob_seq_equivale_ao_metodo(self):
        self.assertEqual(prob_seq("ATCG", pwm=self.perfil),
                         self.perfil.prob_seq("ATCG"))

    def test_valores_do_slide_12(self):
        esperados = {"ACCG": 0.01953125, "CCGT": 0.00014467592592592592,
                     "CGTG": 0.0016878858024691357,
                     "GTGA": 0.00033757716049382714}
        for seq, valor in esperados.items():
            with self.subTest(seq=seq):
                self.assertAlmostEqual(prob_seq(seq, pwm=self.perfil), valor)

    def test_seq_mais_provavel_exemplo_do_slide_12(self):
        self.assertEqual(seq_mais_provavel("ACCGTGA", pwm=self.perfil),
                         ["ACCG"])

    def test_seq_mais_provavel_equivale_ao_metodo(self):
        self.assertEqual(seq_mais_provavel("ACATACAGTACA", pwm=self.perfil),
                         self.perfil.seq_mais_provavel("ACATACAGTACA"))

    def test_aceita_um_pssm_como_perfil(self):
        pssm = PSSM(self.perfil)
        self.assertEqual(seq_mais_provavel("ACCGTGA", pwm=pssm),
                         pssm.seq_mais_provavel("ACCGTGA"))
        self.assertAlmostEqual(prob_seq("ATTG", pwm=pssm),
                               prob_seq("ATTG", pwm=self.perfil))

    def test_perfil_com_tipo_invalido(self):
        for invalido in (None, "ACGT", [{"A": 1.0}], 5):
            with self.subTest(perfil=invalido):
                with self.assertRaises(TypeError):
                    prob_seq("ATTG", pwm=invalido)
                with self.assertRaises(TypeError):
                    seq_mais_provavel("ATTG", pwm=invalido)

    def test_erros_da_sequencia_propagam(self):
        with self.assertRaises(ValueError):
            prob_seq("AT", pwm=self.perfil)
        with self.assertRaises(ValueError):
            seq_mais_provavel("AT", pwm=self.perfil)
        with self.assertRaises(TypeError):
            prob_seq(None, pwm=self.perfil)

    def test_erros_de_construcao_propagam(self):
        with self.assertRaises(ValueError):
            pwm([])
        with self.assertRaises(TypeError):
            pwm(SEQS_AULA, pseudocount="1")


if __name__ == "__main__":
    unittest.main()
