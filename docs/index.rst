bioinf: portefólio de algoritmos de bioinformática
==================================================

Biblioteca Python desenvolvida no âmbito da UC **Algoritmos para Análise de
Sequências Biológicas (AASB 2026/2027)**. Reúne, num único pacote
importável, os algoritmos abordados na UC:

* **Sequências** (:mod:`bioinf.sequencias`): validação, complemento,
  transcrição, tradução e proteínas nas seis grelhas de leitura.
* **Matrizes de substituição** (:mod:`bioinf.matrizes`): BLOSUM62, PAM250 e
  carregamento de outras matrizes.
* **Alinhamento** (:mod:`bioinf.alinhamento`): matriz de pontos,
  Needleman-Wunsch, Smith-Waterman e alinhamento múltiplo progressivo.
* **Motivos e padrões** (:mod:`bioinf.motifs`): ambiguidades IUPAC,
  PROSITE, enzimas de restrição, PWM e PSSM (classes e funções).
* **Análise filogenética** (:mod:`bioinf.filogenia`): matriz de distâncias,
  árvore binária enraizada (Newick, caminhos), UPGMA e WPGMA.

.. toctree::
   :maxdepth: 2
   :caption: Conteúdo

   instalacao
   tutorial
   api

Índices
-------

* :ref:`genindex`
* :ref:`modindex`
