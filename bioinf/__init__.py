"""Biblioteca ``bioinf``: algoritmos de bioinformática (AASB 2026/2027).

Módulos:

* :mod:`bioinf.sequencias`: validação, complemento, transcrição e tradução.
* :mod:`bioinf.matrizes`: matrizes de substituição (BLOSUM62, PAM250).
* :mod:`bioinf.alinhamento`: matriz de pontos, NW, SW e alinhamento múltiplo.
* :mod:`bioinf.motifs`: IUPAC, PROSITE, enzimas de restrição, PWM e PSSM.
* :mod:`bioinf.filogenia`: distâncias, árvores binárias, Newick, UPGMA e WPGMA.
"""

from bioinf import alinhamento, filogenia, matrizes, motifs, sequencias

__all__ = ["alinhamento", "filogenia", "matrizes", "motifs", "sequencias"]
__version__ = "0.5.0"
