Módulo Motifs
=============

Este módulo disponibiliza funções para procura de padrões com códigos de ambiguidade IUB,
padrões PROSITE e enzimas de restrição, além das classes ``PWM`` e ``PSSM`` para perfis.

.. automodule:: bioinf.Motifs
   :no-members:

Funções
-------

.. autofunction:: bioinf.Motifs.iub_para_regex
.. autofunction:: bioinf.Motifs.procurar_padrao
.. autofunction:: bioinf.Motifs.prosite_para_regex
.. autofunction:: bioinf.Motifs.procurar_prosite
.. autofunction:: bioinf.Motifs.enzima_para_regex
.. autofunction:: bioinf.Motifs.posicoes_corte
.. autofunction:: bioinf.Motifs.fragmentar_dna

Classes
-------

PWM
^^^

.. autoclass:: bioinf.Motifs.PWM
   :members:
   :undoc-members:
   :show-inheritance:

PSSM
^^^^

.. autoclass:: bioinf.Motifs.PSSM
   :members:
   :undoc-members:
   :show-inheritance:
