"""Demonstração da biblioteca ``bioinf``.

Executar a partir da pasta ``bioinf_portfolio``::

    python exemplos/demo.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from bioinf.alinhamento import (  # noqa: E402
    DotPlot, alinhamento_global, alinhamento_local, alinhamento_multiplo,
    consenso)
from bioinf.filogenia import (  # noqa: E402
    arvore_de_sequencias, matriz_distancias)
from bioinf.matrizes import blosum62, pam250  # noqa: E402
from bioinf.motifs import (  # noqa: E402
    ENZIMAS, PROSITE2re, PSSM, fragmentar, procurar_padrao, procurar_regex,
    prob_seq, pwm, seq_mais_provavel)
from bioinf.sequencias import (  # noqa: E402
    complemento_reverso, encontrar_proteinas, percentagem_gc, traduzir)


def sequencias() -> None:
    """Demonstra operações sobre sequências."""
    dna = "ATGAAATAGCTATTTCAC"
    print("== Sequências ==")
    print("complemento reverso:", complemento_reverso(dna))
    print("%GC:", round(percentagem_gc(dna), 1))
    print("tradução (grelha +1):", traduzir(dna))
    print("proteínas:", encontrar_proteinas(dna))


def alinhamentos() -> None:
    """Demonstra os algoritmos de alinhamento."""
    print("\n== Alinhamento ==")
    print("global :", alinhamento_global("HGWAG", "PHSWG", blosum62))
    print("local  :", alinhamento_local("HGWAG", "PHSWG", blosum62))
    print("PAM250 :", alinhamento_global("HGWAG", "PHSWG", pam250))
    multiplo = alinhamento_multiplo(["HEAG", "HAG", "HEG"], blosum62)
    print("múltiplo:", multiplo, "| consenso:", consenso(multiplo))
    print(DotPlot("ATTAACGATT", "ATTAACGATT"))


def motivos() -> None:
    """Demonstra a procura de motivos e os perfis."""
    print("\n== Motivos ==")
    print("IUPAC  :", procurar_padrao("AATTGATT", "RATT"))
    er = PROSITE2re("N-{P}-[ST]-{P}.")
    print("PROSITE:", er, procurar_regex("MKNASTAAC", er))
    print("EcoRI  :", fragmentar("AAGAATTCAAGAATTCTT", ENZIMAS["EcoRI"]))
    print("regex  :", procurar_regex("AT GC", r"\s"))
    perfil = pwm(["ACGT", "ACCG", "ACCT", "ACGT", "CGAT"])
    print("PWM    :", seq_mais_provavel("ACATACAGTACA", pwm=perfil))
    print("P(ACCT):", round(prob_seq("ACCT", pwm=perfil), 4))
    print("PSSM   :", round(PSSM(perfil).score_seq("ACCT"), 3))


def filogenia() -> None:
    """Demonstra as distâncias e o UPGMA."""
    print("\n== Filogenia ==")
    seqs = {"s1": "CCGTCTACGG", "s2": "CCGATCTAGG", "s3": "CCTCATGTAG",
            "s4": "TCTAAGGAAG", "s5": "ATAAGGGAAG"}
    print("distâncias s1:", matriz_distancias(seqs)["s1"])
    arvore = arvore_de_sequencias(seqs)
    print("Newick :", arvore.newick())
    print("alturas:", arvore.alturas_internas())
    print("d(s1, s3) =", arvore.distancia("s1", "s3"))
    simples = arvore_de_sequencias(seqs, ponderado=False)
    print("WPGMA  :", simples.alturas_internas())


if __name__ == "__main__":
    sequencias()
    alinhamentos()
    motivos()
    filogenia()
