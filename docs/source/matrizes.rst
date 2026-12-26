Módulo Matrizes
===============

Este módulo disponibiliza matrizes de substituição para alinhamento de sequências
(incluindo ``BLOSUM62``, ``PAM250`` e ``MATRIZ_DNA``), bem como funções para validar,
carregar e criar novas matrizes[cite: 3].

.. automodule:: bioinf.matrizes
   :no-members:

Constantes
----------

.. autodata:: bioinf.matrizes.GAP
.. autodata:: bioinf.matrizes.BLOSUM62
   :no-value:
.. autodata:: bioinf.matrizes.PAM250
   :no-value:
.. autodata:: bioinf.matrizes.MATRIZ_DNA
   :no-value:


Funções
-------

.. autofunction:: bioinf.matrizes.validar_matriz
.. autofunction:: bioinf.matrizes.carregar_matriz
.. autofunction:: bioinf.matrizes.carregar_blosum62
.. autofunction:: bioinf.matrizes.carregar_pam250
.. autofunction:: bioinf.matrizes.criar_matriz_simples
