Tutorial
========

Os exemplos abaixo são executados automaticamente com ``make doctest``.

Sequências
----------

.. doctest::

   >>> from bioinf.sequencias import (
   ...     validar_dna, complemento_reverso, percentagem_gc,
   ...     traduzir, encontrar_proteinas)
   >>> validar_dna("ATGC")
   True
   >>> complemento_reverso("ACGGT")
   'ACCGT'
   >>> percentagem_gc("ATGC")
   50.0
   >>> traduzir("ATGGCCTAA")
   'MA_'
   >>> encontrar_proteinas("ATGAAATAG")
   ['MK']

Todas as funções aceitam maiúsculas e minúsculas, devolvem maiúsculas e
levantam ``TypeError`` (tipo errado) ou ``ValueError`` (símbolos inválidos).
O codão de paragem é representado por ``_``.

Matrizes e alinhamento
----------------------

As matrizes de substituição são dicionários de dicionários;
:data:`bioinf.matrizes.blosum62` e :data:`bioinf.matrizes.pam250` vêm
incluídas. A penalização de gap é um
parâmetro (por omissão, ``-8``) e não faz parte da matriz.

.. doctest::

   >>> from bioinf.matrizes import blosum62, pam250
   >>> from bioinf.alinhamento import (
   ...     alinhamento_global, alinhamento_local,
   ...     alinhamento_multiplo, consenso, DotPlot)
   >>> alinhamento_global("HEAG", "HAG", blosum62)
   ('HEAG', 'H-AG', 10)
   >>> alinhamento_global("HEAG", "HAG", pam250)
   ('HEAG', 'H-AG', 5)
   >>> alinhamento_local("HGWAG", "PHSWG", blosum62)
   ('HGWA', 'HSWG', 19)
   >>> alinhamento_multiplo(["HEAG", "HAG", "HEG"], blosum62)
   ['HEAG', 'H-AG', 'HE-G']
   >>> consenso(["HEAG", "H-AG", "HE-G"])
   'HEAG'
   >>> DotPlot("AT", "TA").mat
   [[False, True], [True, False]]

Para visualizar uma matriz de pontos com janela e rigor (*stringency*):

.. doctest::

   >>> print(DotPlot("ATTAA", "ATTAA", janela=2, rigor=2))  # doctest: +SKIP

Motivos e padrões
-----------------

As posições são índices a partir de 0 e as ocorrências podem sobrepor-se.

.. doctest::

   >>> from bioinf.motifs import (
   ...     procurar_padrao, procurar_regex, PROSITE2re, fragmentar, ENZIMAS,
   ...     PWM, PSSM, pwm, prob_seq, seq_mais_provavel)
   >>> procurar_padrao("AATTGATT", "RATT")
   [(0, 'AATT'), (4, 'GATT')]
   >>> procurar_regex("AT GC", r"\s")
   [(2, ' ')]
   >>> procurar_regex("atg", "(?i)atg")
   [(0, 'ATG')]
   >>> PROSITE2re("N-{P}-[ST]-{P}.")
   'N[^P][ST][^P]'
   >>> fragmentar("AAGAATTCAAGAATTCTT", ENZIMAS["EcoRI"])
   ['AAG', 'AATTCAAG', 'AATTCTT']
   >>> perfil = PWM(["ACGT", "ACCG", "ACCT", "ACGT", "CGAT"])
   >>> perfil.seq_mais_provavel("ACATACAGTACA")
   ['ACAT']
   >>> round(PSSM(perfil).score_seq("ACCT"), 4)
   3.871

A :class:`~bioinf.motifs.PSSM` herda a pseudocontagem e o alfabeto do
:class:`~bioinf.motifs.PWM` de origem, e o fundo (*background*) é uniforme.

As funções :func:`~bioinf.motifs.pwm`, :func:`~bioinf.motifs.prob_seq` e
:func:`~bioinf.motifs.seq_mais_provavel` seguem a assinatura das aulas:

.. doctest::

   >>> P = pwm(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
   >>> seq_mais_provavel("ACCGTGA", pwm=P)
   ['ACCG']
   >>> round(prob_seq("ACCG", pwm=P), 6)
   0.019531

A expressão regular de :func:`~bioinf.motifs.procurar_regex` **não** é
convertida para maiúsculas (só a sequência), pelo que escapes como ``\d`` e
flags como ``(?i)`` funcionam.

Análise filogenética
--------------------

A matriz de distâncias usa a distância de edição por omissão. O
:func:`~bioinf.filogenia.upgma` pondera a distância entre clusters pelo
número de folhas de cada um e devolve uma
:class:`~bioinf.filogenia.Arvore` com alturas. Com ``ponderado=False`` usa a
média simples (WPGMA) do slide 22: no exemplo das aulas a raiz fica a 3.0625
em vez de 3.25, com a mesma topologia.

.. doctest::

   >>> from bioinf.filogenia import matriz_distancias, upgma
   >>> seqs = {"s1": "CCGTCTACGG", "s2": "CCGATCTAGG", "s3": "CCTCATGTAG",
   ...         "s4": "TCTAAGGAAG", "s5": "ATAAGGGAAG"}
   >>> arvore = upgma(matriz_distancias(seqs))
   >>> arvore.newick()
   '((s4:1.5,s5:1.5):1.75,(s3:2.25,(s1:1,s2:1):1.25):1);'
   >>> arvore.alturas_internas()
   [1.0, 1.5, 2.25, 3.25]
   >>> arvore.folhas()
   ['s4', 's5', 's3', 's1', 's2']
   >>> arvore.distancia("s1", "s3")
   4.5
   >>> [no.nome for no in arvore.caminho("s1", "s3")]
   ['s1', None, None, 's3']
   >>> upgma(matriz_distancias(seqs), ponderado=False).alturas_internas()
   [1.0, 1.5, 2.25, 3.0625]
