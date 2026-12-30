"""Alinhamento de sequências biológicas.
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
    if not isinstance(seq, str):
        raise TypeError(
            f"{nome} deve ser uma string, não {type(seq).__name__}."
        )
    if not seq:
        raise ValueError(f"{nome} não pode ser vazia.")
    return seq.upper()


def _validar_gap(gap: object) -> None:
    if isinstance(gap, bool) or not isinstance(gap, (int, float)):
        raise TypeError("O gap deve ser um número.")
    if not math.isfinite(gap) or gap > 0:
        raise ValueError(
            "A penalização de gap deve ser finita e não positiva."
        )


def _validar_simbolos(seq: str, matriz: MatrizSubst, nome: str) -> None:
    desconhecidos = sorted(set(seq) - set(matriz))
    if desconhecidos:
        raise ValueError(
            f"{nome} tem símbolos ausentes da matriz: "
            f"{', '.join(desconhecidos)}."
        )


def _preparar_par(
    seq1: object, seq2: object, matriz: MatrizSubst, gap: object
) -> Tuple[str, str]:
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
    return [seq[i:i + tamanho] for i in range(len(seq) - tamanho + 1)]


def _coincidencias(janela1: str, janela2: str) -> int:
    return sum(a == b for a, b in zip(janela1, janela2))


def matriz_pontos(
    seq1: str, seq2: str, janela: int = 1, rigor: int = 1
) -> List[List[bool]]:
    s1 = _normalizar(seq1, "seq1")
    s2 = _normalizar(seq2, "seq2")
    _validar_janela(len(s1), len(s2), janela, rigor)
    colunas = _janelas(s2, janela)
    return [
        [_coincidencias(linha, coluna) >= rigor for coluna in colunas]
        for linha in _janelas(s1, janela)
    ]


def _cabecalho_pontos(colunas: List[str], janela: int) -> List[str]:
    prefixo = " " * (janela + 1)
    return [
        prefixo + " ".join(coluna[k] for coluna in colunas)
        for k in range(janela)
    ]


def _linha_pontos(etiqueta: str, celulas: List[bool]) -> str:
    return etiqueta + " " + " ".join("*" if x else " " for x in celulas)


class DotPlot:
    
    def __init__(self, seq1: str, seq2: str, janela: int = 1, rigor: int = 1):
        self.mat = matriz_pontos(seq1, seq2, janela, rigor)
        self.seq1 = seq1.upper()
        self.seq2 = seq2.upper()
        self.janela = janela
        self.rigor = rigor

    def __str__(self) -> str:
        linhas = _janelas(self.seq1, self.janela)
        colunas = _janelas(self.seq2, self.janela)
        corpo = [_linha_pontos(j, row) for j, row in zip(linhas, self.mat)]
        return "\n".join(_cabecalho_pontos(colunas, self.janela) + corpo)

    def __repr__(self) -> str:
        return str(self)


# ---------------------------------------------------------------------------
# Programação dinâmica (partilhada por NW e SW)
# ---------------------------------------------------------------------------
def _melhor_movimento(
    mat: List[List[float]], lin: int, col: int, subst: float, gap: float
) -> Tuple[float, str]:
    opcoes = (
        (mat[lin - 1][col - 1] + subst, "D"),
        (mat[lin][col - 1] + gap, "E"),
        (mat[lin - 1][col] + gap, "C"),
    )
    return max(opcoes, key=lambda opcao: opcao[0])


def _matrizes_vazias(s1: str, s2: str) -> Tuple[List[list], List[list]]:
    colunas, linhas = len(s1) + 1, len(s2) + 1
    mat = [[0] * colunas for _ in range(linhas)]
    trace = [[" "] * colunas for _ in range(linhas)]
    return mat, trace


def _preencher_global(s1: str, s2: str, matriz: MatrizSubst, gap: float):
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
    mat, trace = _preencher_global(s1, s2, matriz, gap)
    inicio = (len(s2), len(s1))
    alinhado1, alinhado2 = _seguir_caminho(
        s1, s2, trace, inicio, lambda lin, col: lin == 0 and col == 0
    )
    return alinhado1, alinhado2, mat[-1][-1]


def _posicao_maximo(mat: List[List[float]]) -> Tuple[int, int]:
    melhor, posicao = 0, (0, 0)
    for lin, linha in enumerate(mat):
        for col, valor in enumerate(linha):
            if valor >= melhor:
                melhor, posicao = valor, (lin, col)
    return posicao


def _alinhar_local(
    s1: str, s2: str, matriz: MatrizSubst, gap: float
) -> Alinhamento:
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
    s1, s2 = _preparar_par(seq1, seq2, matriz_subst, gap)
    return _alinhar_global(s1, s2, matriz_subst, gap)


def alinhamento_local(
    seq1: str, seq2: str, matriz_subst: MatrizSubst, gap: float = -8
) -> Alinhamento:
    s1, s2 = _preparar_par(seq1, seq2, matriz_subst, gap)
    return _alinhar_local(s1, s2, matriz_subst, gap)


# ---------------------------------------------------------------------------
# Alinhamento múltiplo progressivo e consenso
# ---------------------------------------------------------------------------
def _validar_alinhamento(alinhamento: object) -> List[str]:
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
    contagem = Counter(simbolo for simbolo in coluna if simbolo != GAP)
    if not contagem:
        return GAP
    return min(contagem, key=lambda simbolo: (-contagem[simbolo], simbolo))


def consenso(alinhamento: Sequence[str]) -> str:
    linhas = _validar_alinhamento(alinhamento)
    return "".join(_simbolo_consenso(coluna) for coluna in zip(*linhas))


def _colunas_originais(consenso_alinhado: str) -> List[Optional[int]]:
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
    indices = _colunas_originais(consenso_alinhado)
    return [
        "".join(GAP if i is None else linha[i] for i in indices)
        for linha in linhas
    ]


def _adicionar_sequencia(
    alinhado: List[str], seq: str, matriz: MatrizSubst, gap: float
) -> List[str]:
    cons_alinhado, seq_alinhada, _ = _alinhar_global(
        consenso(alinhado), seq, matriz, gap
    )
    return _propagar_gaps(alinhado, cons_alinhado) + [seq_alinhada]


def _preparar_multiplo(
    seqs: object, matriz: MatrizSubst, gap: object
) -> List[str]:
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
    if isinstance(tamanho, bool) or not isinstance(tamanho, int):
        raise TypeError("O tamanho deve ser um inteiro.")
    if tamanho < 0:
        raise ValueError("O tamanho não pode ser negativo.")
    if not alfabeto:
        raise ValueError("O alfabeto não pode ser vazio.")
    return "".join(random.Random(semente).choices(alfabeto, k=tamanho))
