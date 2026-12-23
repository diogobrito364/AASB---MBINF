# Portefólio de Algoritmos em Bioinformática

Biblioteca Python desenvolvida no âmbito da unidade curricular de **Algoritmos para Análise de Sequências Biológicas (AASB)** (EEUM, 2026/2027).

Atualmente inclui os módulos validados para manipulação de sequências biológicas e procura de motifs, padrões e perfis.

## Estrutura do Projeto

```text
bioinf_portfolio/
├── bioinf/
│   ├── __init__.py
│   ├── Sequences.py        # Hierarquia de classes para DNA, RNA e proteínas
│   └── Motifs.py           # Padrões IUB, PROSITE, enzimas de restrição, PWM e PSSM
├── tests/
│   ├── test_Sequences.py
│   └── test_Motifs.py
├── docs/
│   ├── source/             # Ficheiros fonte do Sphinx (conf.py e .rst)
│   ├── _build/html/        # Documentação HTML gerada pelo Sphinx
│   └── htmlcov/            # Relatório HTML de cobertura (coverage.py)
├── radon_cc.json           # Relatório Radon de complexidade ciclomática
├── radon_mi.json           # Relatório Radon de manutenibilidade
├── requirements.txt
├── .gitignore
└── README.md
```

## Módulos Implementados

* **`bioinf.Sequences`:** hierarquia orientada a objetos composta por `BioSequence`, `NucleotideSequence`, `DNA_SEQ`, `RNA_SEQ` e `PROTEIN_SEQ` (validação de alfabeto, contagem de monómeros, procura de motifs, complemento/reverso complementar, conteúdo GC, transcrição, tradução e identificação de proteínas nas 6 grelhas de leitura).
* **`bioinf.Motifs`:** tradução de códigos de ambiguidade IUB e padrões PROSITE para expressões regulares, identificação de sítios de restrição e fragmentação de DNA (`iub_para_regex`, `procurar_padrao`, `prosite_para_regex`, `procurar_prosite`, `enzima_para_regex`, `posicoes_corte`, `fragmentar_dna`), e classes probabilísticas/de pontuação `PWM` e `PSSM`.

*(Adicionar aqui os módulos de alinhamento e filogenia quando forem integrados.)*

## Instalação

Com Python 3.12 (ou 3.9+):

```bash
# Exemplo com Conda
conda activate lbinf
python -m pip install -r requirements.txt
```

```bash
# Alternativa com venv (Linux/macOS)
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Exemplos Rápidos

```python
from bioinf.Sequences import DNA_SEQ
from bioinf.Motifs import procurar_padrao, fragmentar_dna, PWM, PSSM

# Sequências biológicas
dna = DNA_SEQ("ATGGCCATTTAA")
print(dna.reverse_complement())  # TTAAATGGCCAT
print(dna.gc_content())          # 33.33
rna = dna.transcribe()           # RNA_SEQ('AUGGCCAUUUAA')
print(rna.translate())           # PROTEIN_SEQ('MAI*')

# Motifs, restrição e perfis
print(procurar_padrao("AATTTAGTTGAC", "WTT"))      # [(1, 'ATT'), (2, 'TTT')]
print(fragmentar_dna("TAAGACTGAAT", "G^AMTV"))     # ['TAAG', 'ACTGAAT']

pwm = PWM(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
print(round(pwm.prob_seq("ATTG"), 4))              # 0.1063

pssm = PSSM(["AA", "AA", "AA", "CT"], pseudocount=1)
print(pssm.seq_mais_provavel("GTAA"))              # ['AA']
```

## Testes e Cobertura

Executar os testes unitários (`pytest`) e gerar o relatório de cobertura em `docs/htmlcov`:

```bash
python -m pytest --cov=bioinf --cov-context=test --cov-report=term-missing
python -m coverage html --show-contexts -d docs/htmlcov
```

Validar os exemplos das docstrings (`doctest`):

```bash
python -m doctest -v bioinf/Sequences.py bioinf/Motifs.py
```

## Análise de Qualidade (Radon)

```bash
radon cc bioinf/Sequences.py bioinf/Motifs.py -a -s
radon mi bioinf/Sequences.py bioinf/Motifs.py -s
```

Exportar relatórios JSON:

```bash
radon cc bioinf/Sequences.py bioinf/Motifs.py -j -O radon_cc.json
radon mi bioinf/Sequences.py bioinf/Motifs.py -j -O radon_mi.json
```

## Documentação (Sphinx)

Gerar o site HTML a partir da raiz do projeto:

```bash
python -m sphinx -b html docs/source docs/_build/html
```

Depois abre `docs/_build/html/index.html` no browser (no Windows PowerShell: `start docs\_build\html\index.html`).

## Métricas Atuais

| Verificação | Resultado |
| :--- | :--- |
| `pytest --cov` | 254 testes aprovados · 100% cobertura (201 instruções: `Sequences.py` 96, `Motifs.py` 105) |
| `doctest` | 39/39 aprovados (`Sequences.py`: 20/20, `Motifs.py`: 19/19) |
| `radon cc` | Média global **A (3.075)** em 40 blocos (nenhum abaixo de **B**) |
| `radon mi` | `Sequences.py`: **A (48.70)** · `Motifs.py`: **A (50.61)** |

## Autoria

* **Diogo** — `bioinf/Sequences.py` e `bioinf/Motifs.py`
* *(Adicionar restantes elementos do grupo e módulos respetivos na versão final.)*
