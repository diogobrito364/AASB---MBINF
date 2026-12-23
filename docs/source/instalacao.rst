Instalação
==========

Requisitos
----------

* Python 3.9 ou superior
* Dependências listadas em ``requirements.txt`` (incluindo ``furo`` para o tema HTML)

Passos
------

1. Descompactar ou clonar o repositório do projeto.
2. Criar e ativar o ambiente virtual/Conda e instalar as dependências::

    pip install -r requirements.txt

Verificação
-----------

Correr os testes unitários e o relatório de cobertura::

    python -m pytest --cov=bioinf --cov-report=term-missing
