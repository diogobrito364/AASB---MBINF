# Portefólio de Algoritmos em Bioinformática

Biblioteca Python desenvolvida no âmbito da unidade curricular de **Algoritmos para Análise de Sequências Biológicas (AASB)** (EEUM, 2026/2027).

Inclui módulos validados para manipulação de sequências biológicas, procura de motifs, padrões e perfis, matrizes de substituição, alinhamento de sequências e análise filogenética.

## Estrutura do Projeto

```text
bioinf_portfolio/
├── bioinf/
│   └── <modulo>.py
├── tests/
│   └── test_<modulo>.py
├── docs/
│   ├── source/             # Ficheiros fonte do Sphinx (conf.py e .rst)
│   ├── build/html/         # Documentação HTML gerada pelo Sphinx
│   └── htmlcov/            # Relatório HTML de cobertura (coverage.py)
├── exemplo/
│   ├── Demostração.ipynb 
├── radon_cc.json           # Relatório Radon de complexidade ciclomática
├── radon_mi.json           # Relatório Radon de manutenibilidade
├── requirements.txt
├── .gitignore
└── README.md
```

## Módulos Implementados

* **`bioinf.Sequences`:** hierarquia orientada a objetos composta por `BioSequence`, `NucleotideSequence`, `DNA_SEQ`, `RNA_SEQ` e `PROTEIN_SEQ` (validação de alfabeto, contagem de monómeros, procura de motifs, complemento/reverso complementar, conteúdo GC, transcrição, tradução e identificação de proteínas nas 6 grelhas de leitura).
* **`bioinf.Motifs`:** tradução de códigos de ambiguidade IUB e padrões PROSITE para expressões regulares, identificação de sítios de restrição e fragmentação de DNA (`iub_para_regex`, `procurar_padrao`, `prosite_para_regex`, `procurar_prosite`, `enzima_para_regex`, `posicoes_corte`, `fragmentar_dna`), e classes probabilísticas/de pontuação `PWM` e `PSSM`.
* **`bioinf.matrizes`:** matrizes de substituição para alinhamento de sequências (`BLOSUM62`, `PAM250` e `MATRIZ_DNA`, seguindo as tabelas do NCBI), constante `GAP`, e funções para validação, carregamento a partir de texto e criação de matrizes simples (`validar_matriz`, `carregar_matriz`, `carregar_blosum62`, `carregar_pam250`, `criar_matriz_simples`)
* **`bioinf.alinhamento`:** matriz de pontos com janela e rigor (`matriz_pontos`, `DotPlot`), alinhamento global Needleman-Wunsch (`alinhamento_global`), alinhamento local Smith-Waterman (`alinhamento_local`), sequência de consenso (`consenso`), alinhamento múltiplo progressivo guiado por consenso (`alinhamento_multiplo`) e geração de sequências aleatórias (`sequencia_aleatoria`)
* **`bioinf.filogenia`:** cálculo de distâncias entre sequências (`distancia_edicao`, `distancia_alinhamento`), matrizes de distâncias simétricas (`matriz_distancias`), representação de árvores binárias enraizadas com suporte a formato Newick (`Arvore`), e construção filogenética por UPGMA/WPGMA (`upgma`, `arvore_de_sequencias`)


## Instalação

```bash
python -m pip install -r requirements.txt
```

## Exemplos 

```python
from bioinf.Sequences import DNA_SEQ
from bioinf.Motifs import procurar_padrao, fragmentar_dna, PWM, PSSM
from bioinf.matrizes import blosum62, criar_matriz_simples
from bioinf.alinhamento import (
    matriz_pontos,
    alinhamento_global,
    alinhamento_local,
    consenso,
    alinhamento_multiplo,
)
from bioinf.filogenia import (
    distancia_edicao,
    matriz_distancias,
    upgma,
    arvore_de_sequencias,
)
```

### Sequências biológicas
```python
dna = DNA_SEQ("ATGGCCATTTAA")
print(dna.reverse_complement())  # TTAAATGGCCAT
print(dna.gc_content())          # 33.33
rna = dna.transcribe()           # RNA_SEQ('AUGGCCAUUUAA')
print(rna.translate())           # PROTEIN_SEQ('MAI*')
```
### Motifs, restrição e perfis
```python
print(procurar_padrao("AATTTAGTTGAC", "WTT"))      # [(1, 'ATT'), (2, 'TTT')]
print(fragmentar_dna("TAAGACTGAAT", "G^AMTV"))     # ['TAAG', 'ACTGAAT']

pwm = PWM(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
print(round(pwm.prob_seq("ATTG"), 4))              # 0.1063

pssm = PSSM(["AA", "AA", "AA", "CT"], pseudocount=1)
print(pssm.seq_mais_provavel("GTAA"))              # ['AA']
```
### Matrizes de substituição
```python
print(blosum62["W"]["W"])                          # 11
simples = criar_matriz_simples("AC", 2, -1)
print(simples["A"]["C"])                           # -1
```
### Alinhamento de sequências
```python
print(matriz_pontos("AT", "TA"))                   # [[False, True], [True, False]]
print(alinhamento_global("HEAG", "HAG", blosum62)) # ('HEAG', 'H-AG', 10)
print(alinhamento_local("WWHEAGWW", "AAHEAGAA", blosum62))  # ('HEAG', 'HEAG', 23)
print(consenso(["ACGT", "ACGA", "ACCA"]))          # ACGA
print(alinhamento_multiplo(["HEAG", "HAG"], blosum62))      # ['HEAG', 'H-AG']
```
### Análise filogenética
```python
print(distancia_edicao("CCGTCTACGG", "CCGATCTAGG"))  # 2
D = matriz_distancias({"a": "ACGT", "b": "ACCT", "c": "AGGT"})
print(upgma(D).newick())
print(arvore_de_sequencias({"a": "AAAA", "b": "AAAT", "c": "TTTT"}))
# Arvore('(c:1.75,(a:0.5,b:0.5):1.25);')
```

## Testes e Cobertura

Executar os testes unitários (`pytest`) e gerar o relatório de cobertura em `docs/htmlcov`:

```bash
python -m pytest --cov=bioinf --cov-context=test --cov-report=term-missing
python -m coverage html --show-contexts -d docs/htmlcov
```
Para abrir o relatório de cobertura no browser (no Windows PowerShell: `start docs\htmlcov\index.html`).

## Análise de Qualidade (Radon)

```bash
radon cc bioinf -a -s
radon mi bioinf -s
```

Exportar relatórios JSON:

```bash
radon cc bioinf -j -O tests/radon_cc.json
radon mi bioinf -j -O tests/radon_mi.json

```

## Documentação (Sphinx)

Gerar o site HTML a partir da raiz do projeto:

```bash
python -m sphinx -b html docs/source docs/build/html
```

Depois abre `docs/_build/html/index.html` no browser (no Windows PowerShell: `start docs\_build\html\index.html`).

## Métricas Atuais

| Verificação | Resultado |
| :--- | :--- |
| `pytest --cov` | 457 testes aprovados · 100% cobertura (692 instruções: `Sequences.py` 96, `Motifs.py` 105, `matrizes.py` 68, `alinhamento.py` 196, `filogenia.py` 227) |
| `radon cc` | Média global **A (3.0)** em 121 blocos (nenhum abaixo de **B**) |
| `radon mi` | `Sequences.py`: **A (48.70)** · `Motifs.py`: **A (50.61)** · `matrizes.py`: **A (66.23)** · `alinhamento.py`: **A (44.83)** · `filogenia.py`: **A (38.93)** |


## Autoria

* **Diogo** — `bioinf/Sequences.py` e `bioinf/Motifs.py`
* **David** - `bioinf/alinhamento.py`, `bioinf/filogenia.py` e `bioinf/matrizes.py`, 
