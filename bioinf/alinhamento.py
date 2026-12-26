"""Alinhamento de sequências biológicas.

Reúne quatro famílias de algoritmos:

* **Matriz de pontos** (:func:`matriz_pontos`, :class:`DotPlot`), com janela
  e rigor (*stringency*).
* **Needleman-Wunsch** (:func:`alinhamento_global`), alinhamento global.
* **Smith-Waterman** (:func:`alinhamento_local`), alinhamento local.
* **Alinhamento múltiplo progressivo** (:func:`alinhamento_multiplo`) e
  :func:`consenso`.

Convenções:

* As sequências são convertidas para maiúsculas e não podem ser vazias.
* As matrizes de substituição são dicionários de dicionários (ver
  :mod:`bioinf.matrizes`); o gap é um parâmetro linear, nunca uma entrada
  da matriz.
* A penalização de gap é um número finito ``<= 0``; um valor positivo, ``nan``
  ou infinito levanta :class:`ValueError`.
* Nos alinhamentos, ``seq1`` ocupa as colunas e ``seq2`` as linhas da matriz
  de programação dinâmica, e os gaps são representados por ``"-"``.
* O alinhamento múltiplo é uma heurística progressiva por consenso, com
  pressupostos assumidos por omissão (ver :func:`alinhamento_multiplo`).
* Critério de desempate (igual ao das aulas): diagonal, depois gap em
  ``seq2``, depois gap em ``seq1``. No alinhamento local, se a pontuação
  máxima ocorrer em várias células, usa-se a última (linha a linha).
"""

import math
import random
from collections import Counter
from typing import Callable, List, Optional, Sequence, Tuple

from bioinf.matrizes import GAP, MatrizSubst, validar_matriz

Alinhamento = Tuple[str, str, float]

# Direções do traceback: D = diagonal, E = esquerda (gap em seq2),
# C = cima (gap em seq1). Cada direção indica o deslocamento (coluna, linha).
_PASSOS = {"D": (1, 1), "E": (1, 0), "C": (0, 1)}

__all__ = [
    "matriz_pontos",
    "DotPlot",
    "alinhamento_global",
    "alinhamento_local",
    "consenso",
    "alinhamento_multiplo",
]


# ---------------------------------------------------------------------------
# Validação
# ---------------------------------------------------------------------------
def _normalizar(seq: object, nome: str) -> str:
    """Garante uma ``str`` não vazia e devolve-a em maiúsculas."""
    if not isinstance(seq, str):
        raise TypeError(
            f"{nome} deve ser uma string, não {type(seq).__name__}."
        )
    if not seq:
        raise ValueError(f"{nome} não pode ser vazia.")
    return seq.upper()


def _validar_gap(gap: object) -> None:
    """Exige um número finito e não positivo para a penalização de gap."""
    if isinstance(gap, bool) or not isinstance(gap, (int, float)):
        raise TypeError("O gap deve ser um número.")
    if not math.isfinite(gap) or gap > 0:
        raise ValueError(
            "A penalização de gap deve ser finita e não positiva."
        )


def _validar_simbolos(seq: str, matriz: MatrizSubst, nome: str) -> None:
    """Exige que todos os símbolos de ``seq`` existam na matriz."""
    desconhecidos = sorted(set(seq) - set(matriz))
    if desconhecidos:
        raise ValueError(
            f"{nome} tem símbolos ausentes da matriz: "
            f"{', '.join(desconhecidos)}."
        )


def _preparar_par(
    seq1: object, seq2: object, matriz: MatrizSubst, gap: object
) -> Tuple[str, str]:
    """Valida os argumentos de um alinhamento par a par."""
    s1 = _normalizar(seq1, "seq1")
    s2 = _normalizar(seq2, "seq2")
    validar_matriz(matriz)
    _validar_gap(gap)
    _validar_simbolos(s1, matriz, "seq1")
    _validar_simbolos(s2, matriz, "seq2")
    return s1, s2


# ---------------------------------------------------------------------------
# Matriz de pontos
# ---------------------------------------------------------------------------
def _validar_janela(n1: int, n2: int, janela: object, rigor: object) -> None:
    """Valida os parâmetros ``janela`` e ``rigor`` da matriz de pontos."""
    for nome, valor in (("janela", janela), ("rigor", rigor)):
        if isinstance(valor, bool) or not isinstance(valor, int):
            raise TypeError(f"{nome} deve ser um inteiro.")
    if not 1 <= janela <= min(n1, n2):
        raise ValueError(
            "A janela deve estar entre 1 e o tamanho da menor sequência."
        )
    if not 1 <= rigor <= janela:
        raise ValueError("O rigor deve estar entre 1 e o tamanho da janela.")


def _janelas(seq: str, tamanho: int) -> List[str]:
    """Todas as subsequências consecutivas com ``tamanho`` símbolos."""
    return [seq[i:i + tamanho] for i in range(len(seq) - tamanho + 1)]


def _coincidencias(janela1: str, janela2: str) -> int:
    """Número de posições iguais entre duas janelas do mesmo tamanho."""
    return sum(a == b for a, b in zip(janela1, janela2))


def matriz_pontos(
    seq1: str, seq2: str, janela: int = 1, rigor: int = 1
) -> List[List[bool]]:
    """Calcula a matriz de pontos de duas sequências.

    Cada célula compara uma janela de ``seq1`` (linha) com uma janela de
    ``seq2`` (coluna) e é ``True`` se tiverem pelo menos ``rigor`` posições
    iguais. A matriz tem ``len(seq1) - janela + 1`` linhas e
    ``len(seq2) - janela + 1`` colunas.

    Args:
        seq1 (str): Sequência das linhas.
        seq2 (str): Sequência das colunas.
        janela (int): Tamanho da janela (*window size*). Default: 1.
        rigor (int): Mínimo de coincidências por janela (*stringency*).
            Default: 1.

    Returns:
        List[List[bool]]: Matriz de pontos (linhas x colunas).

    Raises:
        TypeError: Se as sequências não forem strings ou ``janela``/``rigor``
            não forem inteiros.
        ValueError: Se uma sequência for vazia, a janela exceder a menor
            sequência ou o rigor não estiver entre 1 e a janela.

    Example:
        >>> matriz_pontos("AT", "TA")
        [[False, True], [True, False]]
    """
    s1 = _normalizar(seq1, "seq1")
    s2 = _normalizar(seq2, "seq2")
    _validar_janela(len(s1), len(s2), janela, rigor)
    colunas = _janelas(s2, janela)
    return [
        [_coincidencias(linha, coluna) >= rigor for coluna in colunas]
        for linha in _janelas(s1, janela)
    ]


def _cabecalho_pontos(colunas: List[str], janela: int) -> List[str]:
    """Linhas do cabeçalho: uma por posição da janela, letras espaçadas."""
    prefixo = " " * (janela + 1)
    return [
        prefixo + " ".join(coluna[k] for coluna in colunas)
        for k in range(janela)
    ]


def _linha_pontos(etiqueta: str, celulas: List[bool]) -> str:
    """Uma linha da matriz de pontos com ``*`` nas células verdadeiras."""
    return etiqueta + " " + " ".join("*" if x else " " for x in celulas)


class DotPlot:
    """Matriz de pontos com visualização em texto.

    Attributes:
        seq1 (str): Sequência das linhas (maiúsculas).
        seq2 (str): Sequência das colunas (maiúsculas).
        janela (int): Tamanho da janela.
        rigor (int): Mínimo de coincidências por janela.
        mat (List[List[bool]]): Matriz de pontos.

    Args:
        seq1 (str): Sequência das linhas.
        seq2 (str): Sequência das colunas.
        janela (int): Tamanho da janela. Default: 1.
        rigor (int): Mínimo de coincidências por janela. Default: 1.

    Raises:
        TypeError: Se os argumentos tiverem tipo inválido.
        ValueError: Se as sequências forem vazias ou ``janela``/``rigor``
            forem inválidos (ver :func:`matriz_pontos`).

    Example:
        >>> str(DotPlot("AT", "TA")).splitlines()
        ['  T A', 'A   *', 'T *  ']
    """

    def __init__(self, seq1: str, seq2: str, janela: int = 1, rigor: int = 1):
        self.mat = matriz_pontos(seq1, seq2, janela, rigor)
        self.seq1 = seq1.upper()
        self.seq2 = seq2.upper()
        self.janela = janela
        self.rigor = rigor

    def __str__(self) -> str:
        """Devolve a matriz de pontos como texto (``*`` marca os pontos)."""
        linhas = _janelas(self.seq1, self.janela)
        colunas = _janelas(self.seq2, self.janela)
        corpo = [_linha_pontos(j, row) for j, row in zip(linhas, self.mat)]
        return "\n".join(_cabecalho_pontos(colunas, self.janela) + corpo)

    def __repr__(self) -> str:
        """Representação usada no interpretador: igual a :meth:`__str__`."""
        return str(self)


# ---------------------------------------------------------------------------
# Programação dinâmica (partilhada por NW e SW)
# ---------------------------------------------------------------------------
def _melhor_movimento(
    mat: List[List[float]], lin: int, col: int, subst: float, gap: float
) -> Tuple[float, str]:
    """Melhor pontuação e direção para a célula ``(lin, col)``.

    Em caso de empate, ``max`` devolve a primeira opção: D, depois E, depois C.
    """
    opcoes = (
        (mat[lin - 1][col - 1] + subst, "D"),
        (mat[lin][col - 1] + gap, "E"),
        (mat[lin - 1][col] + gap, "C"),
    )
    return max(opcoes, key=lambda opcao: opcao[0])


def _matrizes_vazias(s1: str, s2: str) -> Tuple[List[list], List[list]]:
    """Matriz de pontuações (zeros) e de traceback (espaços)."""
    colunas, linhas = len(s1) + 1, len(s2) + 1
    mat = [[0] * colunas for _ in range(linhas)]
    trace = [[" "] * colunas for _ in range(linhas)]
    return mat, trace


def _preencher_global(s1: str, s2: str, matriz: MatrizSubst, gap: float):
    """Preenche as matrizes de Needleman-Wunsch (alinhamento global)."""
    mat, trace = _matrizes_vazias(s1, s2)
    for col in range(1, len(s1) + 1):
        mat[0][col] = mat[0][col - 1] + gap
        trace[0][col] = "E"
    for lin in range(1, len(s2) + 1):
        mat[lin][0] = mat[lin - 1][0] + gap
        trace[lin][0] = "C"
    for lin in range(1, len(s2) + 1):
        for col in range(1, len(s1) + 1):
            subst = matriz[s1[col - 1]][s2[lin - 1]]
            mat[lin][col], trace[lin][col] = _melhor_movimento(
                mat, lin, col, subst, gap
            )
    return mat, trace


def _preencher_local(s1: str, s2: str, matriz: MatrizSubst, gap: float):
    """Preenche as matrizes de Smith-Waterman (pontuações nunca negativas)."""
    mat, trace = _matrizes_vazias(s1, s2)
    for lin in range(1, len(s2) + 1):
        for col in range(1, len(s1) + 1):
            subst = matriz[s1[col - 1]][s2[lin - 1]]
            valor, direcao = _melhor_movimento(mat, lin, col, subst, gap)
            if valor > 0:
                mat[lin][col], trace[lin][col] = valor, direcao
    return mat, trace


def _simbolos_do_passo(
    direcao: str, s1: str, s2: str, lin: int, col: int
) -> Tuple[str, str]:
    """Símbolos (ou gaps) que cada sequência contribui num passo."""
    simbolo1 = s1[col - 1] if direcao in "DE" else GAP
    simbolo2 = s2[lin - 1] if direcao in "DC" else GAP
    return simbolo1, simbolo2


def _seguir_caminho(
    s1: str,
    s2: str,
    trace: List[list],
    inicio: Tuple[int, int],
    terminou: Callable[[int, int], bool],
) -> Tuple[str, str]:
    """Reconstrói o alinhamento a partir de ``inicio`` até ``terminou``."""
    lin, col = inicio
    parte1: List[str] = []
    parte2: List[str] = []
    while not terminou(lin, col):
        direcao = trace[lin][col]
        simbolo1, simbolo2 = _simbolos_do_passo(direcao, s1, s2, lin, col)
        parte1.append(simbolo1)
        parte2.append(simbolo2)
        passo_col, passo_lin = _PASSOS[direcao]
        col, lin = col - passo_col, lin - passo_lin
    return "".join(reversed(parte1)), "".join(reversed(parte2))


def _alinhar_global(
    s1: str, s2: str, matriz: MatrizSubst, gap: float
) -> Alinhamento:
    """Needleman-Wunsch sem validação (argumentos já preparados)."""
    mat, trace = _preencher_global(s1, s2, matriz, gap)
    inicio = (len(s2), len(s1))
    alinhado1, alinhado2 = _seguir_caminho(
        s1, s2, trace, inicio, lambda lin, col: lin == 0 and col == 0
    )
    return alinhado1, alinhado2, mat[-1][-1]


def _posicao_maximo(mat: List[List[float]]) -> Tuple[int, int]:
    """Posição da última célula (linha a linha) com a pontuação máxima."""
    melhor, posicao = 0, (0, 0)
    for lin, linha in enumerate(mat):
        for col, valor in enumerate(linha):
            if valor >= melhor:
                melhor, posicao = valor, (lin, col)
    return posicao


def _alinhar_local(
    s1: str, s2: str, matriz: MatrizSubst, gap: float
) -> Alinhamento:
    """Smith-Waterman sem validação (argumentos já preparados)."""
    mat, trace = _preencher_local(s1, s2, matriz, gap)
    lin, col = _posicao_maximo(mat)
    if mat[lin][col] <= 0:
        return "", "", 0
    alinhado1, alinhado2 = _seguir_caminho(
        s1, s2, trace, (lin, col), lambda i, j: mat[i][j] <= 0
    )
    return alinhado1, alinhado2, mat[lin][col]


# ---------------------------------------------------------------------------
# Alinhamento par a par (API pública)
# ---------------------------------------------------------------------------
def alinhamento_global(
    seq1: str, seq2: str, matriz_subst: MatrizSubst, gap: float = -8
) -> Alinhamento:
    """Alinhamento global usando Needleman-Wunsch.

    Args:
        seq1 (str): Primeira sequência.
        seq2 (str): Segunda sequência.
        matriz_subst (dict): Matriz de substituição (dicionário de
            dicionários, sem o símbolo de gap).
        gap (float): Penalização de gap linear (``int`` ou ``float``,
            finito e não positivo). Default: -8.

    Returns:
        tuple: ``(seq1_alinhada, seq2_alinhada, score)``.

    Raises:
        TypeError: Se as sequências não forem strings, a matriz não for um
            dicionário ou o gap não for um número.
        ValueError: Se as sequências forem vazias, tiverem símbolos que não
            constam da matriz, se a matriz for inválida ou o gap for
            positivo ou não finito.

    Example:
        >>> from bioinf.matrizes import blosum62
        >>> alinhamento_global("HEAG", "HAG", blosum62)
        ('HEAG', 'H-AG', 10)
    """
    s1, s2 = _preparar_par(seq1, seq2, matriz_subst, gap)
    return _alinhar_global(s1, s2, matriz_subst, gap)


def alinhamento_local(
    seq1: str, seq2: str, matriz_subst: MatrizSubst, gap: float = -8
) -> Alinhamento:
    """Alinhamento local usando Smith-Waterman.

    Devolve a região de maior pontuação. Se nenhum par de símbolos tiver
    pontuação positiva, devolve ``("", "", 0)``.

    Note:
        Se a pontuação máxima ocorrer em várias células, usa-se a última
        (linha a linha). No exemplo das aulas (``HGWAG`` e ``PHSWG``, duas
        células com 19) obtém-se o segundo dos dois alinhamentos do slide.
        Por isso uma extensão com pontuação 0 na matriz (por exemplo A/C na
        BLOSUM62) passa a fazer parte do alinhamento, sem alterar o score.

    Args:
        seq1 (str): Primeira sequência.
        seq2 (str): Segunda sequência.
        matriz_subst (dict): Matriz de substituição (dicionário de
            dicionários, sem o símbolo de gap).
        gap (float): Penalização de gap linear (``int`` ou ``float``,
            finito e não positivo). Default: -8.

    Returns:
        tuple: ``(seq1_local, seq2_local, score)``.

    Raises:
        TypeError: Se as sequências não forem strings, a matriz não for um
            dicionário ou o gap não for um número.
        ValueError: Se as sequências forem vazias, tiverem símbolos que não
            constam da matriz, se a matriz for inválida ou o gap for
            positivo ou não finito.

    Example:
        >>> from bioinf.matrizes import blosum62
        >>> alinhamento_local("WWHEAGWW", "AAHEAGAA", blosum62)
        ('HEAG', 'HEAG', 23)
        >>> alinhamento_local("HEAGAA", "HEAGCC", blosum62)
        ('HEAGAA', 'HEAGCC', 23)
    """
    s1, s2 = _preparar_par(seq1, seq2, matriz_subst, gap)
    return _alinhar_local(s1, s2, matriz_subst, gap)


# ---------------------------------------------------------------------------
# Alinhamento múltiplo progressivo e consenso
# ---------------------------------------------------------------------------
def _validar_alinhamento(alinhamento: object) -> List[str]:
    """Valida um alinhamento (lista de strings do mesmo tamanho)."""
    if not isinstance(alinhamento, (list, tuple)):
        raise TypeError(
            "O alinhamento deve ser uma lista ou tuplo de strings."
        )
    if not alinhamento:
        raise ValueError("O alinhamento não pode ser vazio.")
    linhas = [_normalizar(linha, f"alinhamento[{i}]")
              for i, linha in enumerate(alinhamento)]
    if len({len(linha) for linha in linhas}) != 1:
        raise ValueError(
            "Todas as sequências do alinhamento devem ter o mesmo tamanho."
        )
    return linhas


def _simbolo_consenso(coluna: Tuple[str, ...]) -> str:
    """Símbolo mais frequente da coluna, sem gaps (empate: alfabético)."""
    contagem = Counter(simbolo for simbolo in coluna if simbolo != GAP)
    if not contagem:
        return GAP
    return min(contagem, key=lambda simbolo: (-contagem[simbolo], simbolo))


def consenso(alinhamento: Sequence[str]) -> str:
    """Calcula a sequência de consenso de um alinhamento múltiplo.

    Em cada coluna escolhe-se o símbolo mais frequente, ignorando gaps. Em
    caso de empate, vence o primeiro por ordem alfabética. Uma coluna só
    com gaps dá ``"-"``.

    Args:
        alinhamento (Sequence[str]): Sequências alinhadas, todas com o mesmo
            tamanho (podem conter ``"-"``).

    Returns:
        str: Consenso, com o mesmo número de colunas que o alinhamento.

    Raises:
        TypeError: Se ``alinhamento`` não for uma lista/tuplo de strings.
        ValueError: Se estiver vazio, tiver sequências vazias ou de
            tamanhos diferentes.

    Example:
        >>> consenso(["ACGT", "ACGA", "ACCA"])
        'ACGA'
        >>> consenso(["A-C", "AGC"])
        'AGC'
    """
    linhas = _validar_alinhamento(alinhamento)
    return "".join(_simbolo_consenso(coluna) for coluna in zip(*linhas))


def _colunas_originais(consenso_alinhado: str) -> List[Optional[int]]:
    """Índice original de cada coluna do consenso alinhado (``None``: gap)."""
    indices: List[Optional[int]] = []
    proxima = 0
    for simbolo in consenso_alinhado:
        if simbolo == GAP:
            indices.append(None)
        else:
            indices.append(proxima)
            proxima += 1
    return indices


def _propagar_gaps(linhas: List[str], consenso_alinhado: str) -> List[str]:
    """Insere nas linhas existentes os gaps que o consenso recebeu."""
    indices = _colunas_originais(consenso_alinhado)
    return [
        "".join(GAP if i is None else linha[i] for i in indices)
        for linha in linhas
    ]


def _adicionar_sequencia(
    alinhado: List[str], seq: str, matriz: MatrizSubst, gap: float
) -> List[str]:
    """Alinha ``seq`` com o consenso e acrescenta-a ao alinhamento."""
    cons_alinhado, seq_alinhada, _ = _alinhar_global(
        consenso(alinhado), seq, matriz, gap
    )
    return _propagar_gaps(alinhado, cons_alinhado) + [seq_alinhada]


def _preparar_multiplo(
    seqs: object, matriz: MatrizSubst, gap: object
) -> List[str]:
    """Valida os argumentos do alinhamento múltiplo e normaliza ``seqs``."""
    if not isinstance(seqs, (list, tuple)):
        raise TypeError("seqs deve ser uma lista ou tuplo de strings.")
    if not seqs:
        raise ValueError("seqs não pode ser vazia.")
    validar_matriz(matriz)
    _validar_gap(gap)
    normalizadas = [_normalizar(s, f"seqs[{i}]") for i, s in enumerate(seqs)]
    for i, seq in enumerate(normalizadas):
        _validar_simbolos(seq, matriz, f"seqs[{i}]")
    return normalizadas


def alinhamento_multiplo(
    seqs: Sequence[str], matriz_subst: MatrizSubst, gap: float = -8
) -> List[str]:
    """Alinhamento múltiplo progressivo, guiado pelo consenso.

    Começa com a primeira sequência. Cada sequência seguinte é alinhada
    (Needleman-Wunsch) com o consenso do alinhamento atual, e os gaps
    introduzidos no consenso são propagados a todas as sequências já
    alinhadas. As sequências são adicionadas pela ordem recebida.

    Note:
        O enunciado só pede «consenso + alinhamento»; os pressupostos
        abaixo foram assumidos por omissão:

        1. As sequências entram pela ordem recebida e a ordem pode alterar
           o resultado (não há árvore guia).
        2. Cada sequência é alinhada, por Needleman-Wunsch, com o consenso
           do alinhamento atual (matriz e gap indicados).
        3. O consenso ignora gaps (ver :func:`consenso`): uma coluna com
           maioria de gaps mantém o símbolo mais frequente; um empate
           entre símbolos resolve-se pela ordem alfabética.
        4. Os desempates do alinhamento são os de
           :func:`alinhamento_global`: diagonal, depois gap em ``seq2``,
           depois gap em ``seq1``.
        5. Os gaps introduzidos no consenso são inseridos em todas as
           sequências já alinhadas.

        É uma heurística: não garante o alinhamento múltiplo ótimo nem usa
        pontuação por coluna (soma de pares). Com duas sequências coincide
        com :func:`alinhamento_global`.

    Args:
        seqs (Sequence[str]): Sequências a alinhar (sem gaps).
        matriz_subst (dict): Matriz de substituição.
        gap (float): Penalização de gap linear (``int`` ou ``float``,
            finito e não positivo). Default: -8.

    Returns:
        List[str]: Sequências alinhadas, na mesma ordem de ``seqs`` e todas
        com o mesmo tamanho.

    Raises:
        TypeError: Se ``seqs`` não for lista/tuplo de strings, a matriz não
            for um dicionário ou o gap não for um número.
        ValueError: Se ``seqs`` for vazia, tiver sequências vazias ou com
            símbolos fora da matriz, se a matriz for inválida ou o gap for
            positivo ou não finito.

    Example:
        >>> from bioinf.matrizes import blosum62
        >>> alinhamento_multiplo(["HEAG", "HAG"], blosum62)
        ['HEAG', 'H-AG']
    """
    normalizadas = _preparar_multiplo(seqs, matriz_subst, gap)
    alinhado = [normalizadas[0]]
    for seq in normalizadas[1:]:
        alinhado = _adicionar_sequencia(alinhado, seq, matriz_subst, gap)
    return alinhado

# ---------------------------------------------------------------------------
# Geração
# ---------------------------------------------------------------------------

def sequencia_aleatoria(
    tamanho: int,
    alfabeto: str = "ACGT",
    semente: Optional[int] = None,
) -> str:
    """Gera uma sequência aleatória.

    Args:
        tamanho (int): Número de símbolos (>= 0).
        alfabeto (str): Símbolos possíveis. Default: ``"ACGT"``.
        semente (Optional[int]): Semente para resultados reprodutíveis.
            Default: ``None`` (sem semente).

    Returns:
        str: Sequência com ``tamanho`` símbolos retirados de ``alfabeto``.

    Raises:
        TypeError: Se ``tamanho`` não for um inteiro.
        ValueError: Se ``tamanho`` for negativo ou ``alfabeto`` vazio.

    Example:
        >>> len(sequencia_aleatoria(12, semente=1))
        12
        >>> a = sequencia_aleatoria(5, semente=7)
        >>> a == sequencia_aleatoria(5, semente=7)
        True
    """
    if isinstance(tamanho, bool) or not isinstance(tamanho, int):
        raise TypeError("O tamanho deve ser um inteiro.")
    if tamanho < 0:
        raise ValueError("O tamanho não pode ser negativo.")
    if not alfabeto:
        raise ValueError("O alfabeto não pode ser vazio.")
    return "".join(random.Random(semente).choices(alfabeto, k=tamanho))
