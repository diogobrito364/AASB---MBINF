Tutorial
========

Sequências Biológicas
---------------------

.. code-block:: python

    from bioinf.Sequences import DNA_SEQ

    dna = DNA_SEQ("atggccatttaa")
    print(dna.reverse_complement())  # TTAAATGGCCAT
    print(dna.gc_content())          # 33.33
    rna = dna.transcribe()           # RNA_SEQ('AUGGCCAUUUAA')
    print(rna.translate())           # PROTEIN_SEQ('MAI*')

Motifs, Padrões e Perfis
------------------------

.. code-block:: python

    from bioinf.Motifs import procurar_padrao, fragmentar_dna, PWM, PSSM

    print(procurar_padrao("AATTTAGTTGAC", "WTT"))
    # [(1, 'ATT'), (2, 'TTT')]

    print(fragmentar_dna("TAAGACTGAAT", "G^AMTV"))
    # ['TAAG', 'ACTGAAT']

    pwm = PWM(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
    print(round(pwm.prob_seq("ATTG"), 4))
    # 0.1063

    pssm = PSSM(pwm)
    print(pssm.seq_mais_provavel("CAATTGTT"))
    # ['ATTG']

Matrizes de Substituição
------------------------

.. code-block:: python

    from bioinf.matrizes import (
        carregar_blosum62,
        carregar_pam250,
        criar_matriz_simples,
        validar_matriz,
    )

    blosum = carregar_blosum62()
    print(blosum["W"]["W"])  # 11

    pam = carregar_pam250()
    print(pam["W"]["W"])     # 17

    simples = criar_matriz_simples("AC", 2, -1)
    print(simples)
    # {'A': {'A': 2, 'C': -1}, 'C': {'A': -1, 'C': 2}}

    validar_matriz(simples)  # Não levanta exceção se for válida

Alinhamento de Sequências
-------------------------

.. code-block:: python

    from bioinf.matrizes import blosum62
    from bioinf.alinhamento import (
        matriz_pontos,
        DotPlot,
        alinhamento_global,
        alinhamento_local,
        consenso,
        alinhamento_multiplo,
        sequencia_aleatoria,
    )

    # Matriz de pontos (dot plot)
    print(matriz_pontos("AT", "TA"))
    # [[False, True], [True, False]]
    print(DotPlot("AT", "TA"))
    #   T A
    # A   *
    # T *  

    # Alinhamento global (Needleman-Wunsch) e local (Smith-Waterman)
    print(alinhamento_global("HEAG", "HAG", blosum62))
    # ('HEAG', 'H-AG', 10)
    print(alinhamento_local("WWHEAGWW", "AAHEAGAA", blosum62))
    # ('HEAG', 'HEAG', 23)

    # Consenso e alinhamento múltiplo progressivo
    print(consenso(["ACGT", "ACGA", "ACCA"]))
    # ACGA
    print(alinhamento_multiplo(["HEAG", "HAG"], blosum62))
    # ['HEAG', 'H-AG']

    # Geração de sequência aleatória reprodutível
    print(sequencia_aleatoria(5, semente=7))

Análise Filogenética
--------------------

.. code-block:: python

    from bioinf.matrizes import blosum62
    from bioinf.filogenia import (
        distancia_edicao,
        distancia_alinhamento,
        matriz_distancias,
        Arvore,
        upgma,
        arvore_de_sequencias,
    )

    # Distâncias entre sequências
    print(distancia_edicao("CCGTCTACGG", "CCGATCTAGG"))  # 2
    print(distancia_alinhamento("HEAG", "HAG", blosum62))  # 1

    # Matriz de distâncias e UPGMA / WPGMA
    seqs = {
        "s1": "CCGTCTACGG",
        "s2": "CCGATCTAGG",
        "s3": "CCTCATGTAG",
        "s4": "TCTAAGGAAG",
        "s5": "ATAAGGGAAG",
    }
    D = matriz_distancias(seqs)
    arvore = upgma(D)
    print(arvore.newick())
    # ((s4:1.5,s5:1.5):1.75,(s3:2.25,(s1:1,s2:1):1.25):1);
    print(arvore.alturas_internas())
    # [1.0, 1.5, 2.25, 3.25]
    print(upgma(D, ponderado=False).alturas_internas())
    # [1.0, 1.5, 2.25, 3.0625]

    # Construção direta a partir das sequências
    print(arvore_de_sequencias({"a": "AAAA", "b": "AAAT", "c": "TTTT"}))
    # Arvore('(c:1.75,(a:0.5,b:0.5):1.25);')

    # Manipulação manual de árvores
    a = Arvore.juntar(Arvore.folha("x"), Arvore.folha("y"), 1.5)
    print(a.newick())               # (x:1.5,y:1.5);
    print(a.distancia("x", "y"))    # 3.0

