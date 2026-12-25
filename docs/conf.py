"""Configuração do Sphinx para a documentação da biblioteca ``bioinf``."""

import os
import sys

# Permite importar o pacote ``bioinf`` (pasta acima de docs/).
sys.path.insert(0, os.path.abspath(".."))

# -- Informação do projeto --
project = "bioinf"
copyright = "2026, Grupo 15 - AASB 2026/2027"
author = "Grupo 15 - AASB 2026/2027"
from bioinf import __version__  # noqa: E402

release = __version__

# -- Configuração geral --
extensions = [
    "sphinx.ext.autodoc",     # documentação a partir das docstrings
    "sphinx.ext.napoleon",    # docstrings em estilo Google (Args/Returns/...)
    "sphinx.ext.viewcode",    # ligações para o código-fonte
    "sphinx.ext.doctest",     # executa os exemplos do tutorial (make doctest)
]

napoleon_google_docstring = True
napoleon_numpy_docstring = False

# Só os blocos ``.. doctest::`` do tutorial são executados; os exemplos das
# docstrings são testados com ``pytest`` (``--doctest-modules``).
doctest_test_doctest_blocks = ""

autodoc_member_order = "bysource"
autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "show-inheritance": True,
}

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]
language = "pt_PT"

# -- Saída HTML --
html_theme = "alabaster"
html_static_path = ["_static"]
