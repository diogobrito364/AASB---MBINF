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
