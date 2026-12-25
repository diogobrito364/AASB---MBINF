# bioinf: portefólio de algoritmos de bioinformática

Biblioteca Python desenvolvida no âmbito da UC **Algoritmos para Análise de
Sequências Biológicas (AASB 2026/2027)**, Mestrado em Bioinformática.

## Conteúdo

| Módulo | Funcionalidades |
|---|---|
| `bioinf/sequencias.py` | validação (DNA/RNA/proteína), complemento e reverso, transcrição, tradução, proteínas nas 6 grelhas |
| `bioinf/matrizes.py` | matrizes de substituição (BLOSUM62, PAM250 e uma matriz de DNA), carregamento de outras matrizes |
| `bioinf/alinhamento.py` | matriz de pontos (janela + rigor), Needleman-Wunsch, Smith-Waterman, alinhamento múltiplo progressivo, consenso |
| `bioinf/motifs.py` | padrões IUPAC, PROSITE → regex, enzimas de restrição (regex, cortes, fragmentação), PWM e PSSM (classes e funções `pwm`, `prob_seq`, `seq_mais_provavel`) |
| `bioinf/filogenia.py` | distância de edição e de alinhamento, matriz de distâncias, árvore binária (altura, folhas, Newick, caminho/distância), UPGMA e WPGMA |

## Instalação

Requer Python 3.8 ou superior. A biblioteca só usa a biblioteca padrão; as
dependências de desenvolvimento estão em `requirements.txt`.

```bash
python3 -m venv .venv && source .venv/bin/activate   # opcional
pip install -r requirements.txt
```

O pacote não é instalado no ambiente Python: `import bioinf` só funciona a
partir da pasta `bioinf_portfolio/`.

## Utilização

```python
from bioinf.matrizes import blosum62, pam250
from bioinf.alinhamento import alinhamento_global
from bioinf.motifs import PROSITE2re, procurar_regex, pwm, seq_mais_provavel

alinhamento_global("HEAG", "HAG", blosum62)        # ('HEAG', 'H-AG', 10)
alinhamento_global("HEAG", "HAG", pam250)          # ('HEAG', 'H-AG', 5)
procurar_regex("MKNASTAAC", PROSITE2re("N-{P}-[ST]-{P}."))  # [(2, 'NAST')]
P = pwm(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
seq_mais_provavel("ACCGTGA", pwm=P)                # ['ACCG']
```

Um exemplo completo está em `exemplos/demo.py`:

```bash
python exemplos/demo.py
```

## Como testar

```bash
python -m pytest --cov=bioinf --cov-report=term-missing   # testes, doctests e cobertura
python -m unittest discover                               # alternativa sem pytest
```

## Qualidade do código (Radon)

```bash
radon cc bioinf -a -s      # complexidade ciclomática
radon mi bioinf -s         # índice de manutenibilidade
radon cc bioinf -a -s -j > relatorios/radon_cc.json
radon mi bioinf -s -j > relatorios/radon_mi.json
```

Os relatórios gerados na entrega estão na pasta `relatorios/`.

## Como gerar a documentação (Sphinx)

```bash
cd docs
make html        # HTML em docs/_build/html/index.html
make doctest     # executa os exemplos do tutorial
```

Sem `make` (por exemplo em Windows), a partir de `bioinf_portfolio/`:

```bash
python -m sphinx -b html docs docs/_build/html
```

## Convenções e decisões assumidas

* Sequências e padrões aceitam maiúsculas e minúsculas; os resultados são
  devolvidos em maiúsculas. Erros de tipo levantam `TypeError` e valores
  inválidos levantam `ValueError`.
* **Gap:** parâmetro linear finito e não positivo (`gap=-8` por omissão); não faz parte
  da matriz de substituição, que nunca contém o símbolo `-`.
* **Desempates** (iguais aos das aulas): diagonal, depois gap em `seq2`, depois
  gap em `seq1`. No Smith-Waterman, usa-se a última célula de pontuação máxima.
* **Alinhamento múltiplo:** heurística progressiva (pressupostos assumidos,
  pois o enunciado só indica «consenso + alinhamento»): as sequências entram
  pela ordem recebida (a ordem pode alterar o resultado); cada uma é alinhada
  por Needleman-Wunsch com o consenso atual, que ignora gaps e desempata por
  ordem alfabética; os gaps novos propagam-se às linhas já alinhadas. Com duas
  sequências coincide com o alinhamento global.
* **Matrizes:** vêm incluídas a BLOSUM62 e a PAM250 (valores do NCBI, 20
  aminoácidos mais B, Z e X, sem gap nem `*`; também como `blosum62` e
  `pam250`, ou com `carregar_pam250()`) e uma matriz de DNA; outras carregam-se
  com `matrizes.carregar_matriz`. A figura da BLOSUM62 dos slides difere do
  NCBI em algumas entradas (por exemplo T-T = 5), pelo que o exemplo de 29
  pontos do slide 17 dá 25 com a BLOSUM62 do NCBI.
* **UPGMA e WPGMA:** por omissão (`ponderado=True`) a distância ao novo
  cluster é ponderada pelo número de folhas
  (`(|A|·d(A,K)+|B|·d(B,K))/(|A|+|B|)`), o UPGMA propriamente dito. Com
  `ponderado=False` usa-se a média simples (WPGMA) do slide 22. No exemplo
  das aulas (`s1` a `s5`) a última fusão dá 6.5 (altura da raiz 3.25) no
  UPGMA e 6.125 (altura 3.0625) no WPGMA; a topologia é a mesma. Alturas =
  metade da distância de fusão; desempate: primeiros clusters da lista; o
  filho da esquerda é o primeiro.
* **Expressões regulares:** `procurar_regex` converte a sequência para
  maiúsculas mas usa a expressão regular tal como foi escrita (por isso
  `\d`, `\b` e `(?i)` funcionam); escreva-a em maiúsculas ou use `(?i)`.
* **PWM:** além das classes `PWM` e `PSSM`, as funções `pwm`, `prob_seq` e
  `seq_mais_provavel` seguem a assinatura das aulas (`prob_seq(seq, pwm=P)`).
  As probabilidades são exatas: o slide 11 usa valores arredondados a 2 casas
  (0.105966 para `ATTG`), que aqui dão 0.106337.
* **Posições** são índices a partir de 0 e as ocorrências de padrões podem
  sobrepor-se. O codão de paragem é representado por `_`.
* **Enzimas de restrição:** só cortes dentro do sítio, na cadeia de cima; cortes
  nas extremidades da sequência não geram fragmentos.
* **PSSM:** fundo uniforme (`1 / len(alfabeto)`), herda a pseudocontagem e o
  alfabeto do PWM de origem; exige pseudocontagem positiva. Empates entre
  subsequências comparam-se com `math.isclose`.
