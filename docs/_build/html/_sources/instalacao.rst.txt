Instalação
==========

A biblioteca usa apenas a biblioteca padrão do Python (3.8 ou superior).
As dependências de desenvolvimento (testes, cobertura, Radon e Sphinx)
estão em ``requirements.txt``.

.. code-block:: bash

   # 1. Descomprimir o projeto e entrar na pasta
   unzip AASB_Portfolio_2627_Gr15.zip
   cd bioinf_portfolio

   # 2. (Opcional) ambiente virtual
   python3 -m venv .venv
   source .venv/bin/activate

   # 3. Dependências de desenvolvimento
   pip install -r requirements.txt

A partir da pasta ``bioinf_portfolio`` o pacote importa-se diretamente:

.. code-block:: python

   from bioinf import sequencias, alinhamento, motifs
   from bioinf.matrizes import blosum62

Testar
------

.. code-block:: bash

   python -m pytest --cov=bioinf --cov-report=term-missing
   python -m unittest discover

Gerar esta documentação
-----------------------

.. code-block:: bash

   cd docs
   make html          # HTML em docs/_build/html/index.html
   make doctest       # executa os exemplos do tutorial
