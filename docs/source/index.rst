Portefólio de Algoritmos em Bioinformática
===========================================

Documentação do portefólio desenvolvido no âmbito da unidade curricular de
**Algoritmos para Análise de Sequências Biológicas (AASB)** (EEUM).

Este projeto implementa estruturas de dados e algoritmos em Python para manipulação e
tradução de sequências biológicas, procura de motifs, padrões e perfis, alinhamento de
sequências e análise filogenética.

Visão Geral dos Módulos
-----------------------

* **Sequences:** Hierarquia de classes para validação, manipulação e tradução de sequências de DNA, RNA e proteína.
* **Motifs:** Códigos IUB, procura de padrões PROSITE, enzimas de restrição, fragmentação de DNA e matrizes PWM/PSSM.
* **Matrizes:** Matrizes de substituição (BLOSUM62, PAM250 e DNA), validação, carregamento a partir de texto e criação de matrizes simples.
* **Alinhamento:** Matriz de pontos (``DotPlot``), alinhamento global (Needleman-Wunsch), alinhamento local (Smith-Waterman), consenso e alinhamento múltiplo progressivo.
* **Filogenia:** Distância de edição e de alinhamento, matrizes de distâncias, árvores binárias enraizadas (Newick) e algoritmo UPGMA/WPGMA.

.. toctree::
   :maxdepth: 2
   :caption: Conteúdos

   instalacao
   tutorial
   sequences
   motifs
   matrizes
   alinhamento
   filogenia