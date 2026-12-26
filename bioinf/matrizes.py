"""Matrizes de substituição para alinhamento de sequências.

Uma matriz de substituição é um dicionário de dicionários
``matriz[a][b] -> pontuação``, quadrado e simétrico, sobre um alfabeto de
símbolos de uma letra.

A penalização de gap **não** faz parte da matriz: é um parâmetro dos
algoritmos de alinhamento. Por isso o símbolo de gap (:data:`GAP`) não pode
constar das matrizes.

A biblioteca inclui a **BLOSUM62** e a **PAM250** (20 aminoácidos mais B, Z e
X, sem gap nem símbolo de paragem) e uma matriz de DNA. Os valores da
BLOSUM62 e da PAM250 seguem as tabelas do NCBI. A figura da BLOSUM62 dos
slides das aulas difere em algumas entradas (por exemplo, T-T vale 5 no
NCBI), por isso não deve ser usada como referência numérica. Outras matrizes
carregam-se a partir do seu texto com :func:`carregar_matriz`.
"""

import math
from typing import Dict, List

MatrizSubst = Dict[str, Dict[str, int]]

GAP = "-"

_TEXTO_BLOSUM62 = """
    A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X
A   4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0
R  -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1
N  -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1
D  -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1
C   0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2
Q  -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1
E  -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1
G   0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1
H  -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1
I  -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1
L  -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1
K  -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1
M  -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1
F  -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1
P  -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2
S   1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0
T   0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0
W  -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2
Y  -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1
V   0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1
B  -2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1
Z  -1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1
X   0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1"""

_TEXTO_PAM250 = """
    A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X
A   2 -2  0  0 -2  0  0  1 -1 -1 -2 -1 -1 -3  1  1  1 -6 -3  0  0  0  0
R  -2  6  0 -1 -4  1 -1 -3  2 -2 -3  3  0 -4  0  0 -1  2 -4 -2 -1  0 -1
N   0  0  2  2 -4  1  1  0  2 -2 -3  1 -2 -3  0  1  0 -4 -2 -2  2  1  0
D   0 -1  2  4 -5  2  3  1  1 -2 -4  0 -3 -6 -1  0  0 -7 -4 -2  3  3 -1
C  -2 -4 -4 -5 12 -5 -5 -3 -3 -2 -6 -5 -5 -4 -3  0 -2 -8  0 -2 -4 -5 -3
Q   0  1  1  2 -5  4  2 -1  3 -2 -2  1 -1 -5  0 -1 -1 -5 -4 -2  1  3 -1
E   0 -1  1  3 -5  2  4  0  1 -2 -3  0 -2 -5 -1  0  0 -7 -4 -2  3  3 -1
G   1 -3  0  1 -3 -1  0  5 -2 -3 -4 -2 -3 -5  0  1  0 -7 -5 -1  0  0 -1
H  -1  2  2  1 -3  3  1 -2  6 -2 -2  0 -2 -2  0 -1 -1 -3  0 -2  1  2 -1
I  -1 -2 -2 -2 -2 -2 -2 -3 -2  5  2 -2  2  1 -2 -1  0 -5 -1  4 -2 -2 -1
L  -2 -3 -3 -4 -6 -2 -3 -4 -2  2  6 -3  4  2 -3 -3 -2 -2 -1  2 -3 -3 -1
K  -1  3  1  0 -5  1  0 -2  0 -2 -3  5  0 -5 -1  0  0 -3 -4 -2  1  0 -1
M  -1  0 -2 -3 -5 -1 -2 -3 -2  2  4  0  6  0 -2 -2 -1 -4 -2  2 -2 -2 -1
F  -3 -4 -3 -6 -4 -5 -5 -5 -2  1  2 -5  0  9 -5 -3 -3  0  7 -1 -4 -5 -2
P   1  0  0 -1 -3  0 -1  0  0 -2 -3 -1 -2 -5  6  1  0 -6 -5 -1 -1  0 -1
S   1  0  1  0  0 -1  0  1 -1 -1 -3  0 -2 -3  1  2  1 -2 -3 -1  0  0  0
T   1 -1  0  0 -2 -1  0  0 -1  0 -2  0 -1 -3  0  1  3 -5 -3  0  0 -1  0
W  -6  2 -4 -7 -8 -5 -7 -7 -3 -5 -2 -3 -4  0 -6 -2 -5 17  0 -6 -5 -6 -4
Y  -3 -4 -2 -4  0 -4 -4 -5  0 -1 -1 -4 -2  7 -5 -3 -3  0 10 -2 -3 -4 -2
V   0 -2 -2 -2 -2 -2 -2 -1 -2  4  2 -2  2 -1 -1 -1  0 -6 -2  4 -2 -2 -1
B   0 -1  2  3 -4  1  3  0  1 -2 -3  1 -2 -4 -1  0  0 -5 -3 -2  3  2 -1
Z   0  0  1  3 -5  3  3  0  2 -2 -3  0 -2 -5  0  0 -1 -6 -4 -2  2  3 -1
X   0 -1  0 -1 -3 -1 -1 -1 -1 -1 -1 -1 -1 -2 -1  0  0 -4 -2 -1 -1 -1 -1"""

_TEXTO_MATRIZ_DNA = """
   A  C  G  T
A  5 -1 -2 -1
C -1  5 -3 -2
G -2 -3  5 -1
T -1 -2 -1  5
"""

__all__ = [
    "GAP",
    "BLOSUM62",
    "blosum62",
    "PAM250",
    "pam250",
    "MATRIZ_DNA",
    "carregar_matriz",
    "carregar_blosum62",
    "carregar_pam250",
    "criar_matriz_simples",
    "validar_matriz",
]


def _ler_linha(linha: List[str], cabecalho: List[str]) -> Dict[str, int]:
    """Converte uma linha ``simbolo v1 v2 ...`` num dicionário de inteiros."""
    simbolo, *valores = linha
    if len(valores) != len(cabecalho):
        raise ValueError(
            f"A linha '{simbolo}' tem {len(valores)} valores, "
            f"esperados {len(cabecalho)}."
        )
    try:
        numeros = [int(valor) for valor in valores]
    except ValueError:
        raise ValueError(
            f"A linha '{simbolo}' contém valores não inteiros."
        ) from None
    return dict(zip(cabecalho, numeros))


def _primeira_assimetria(matriz: MatrizSubst):
    """Devolve o primeiro par ``(a, b)`` com ``m[a][b] != m[b][a]``."""
    return next(
        (
            (a, b)
            for a in matriz
            for b in matriz
            if matriz[a][b] != matriz[b][a]
        ),
        None,
    )


def _numero_finito(valor: object) -> bool:
    """Indica se ``valor`` é um número finito (``bool`` não conta)."""
    return (isinstance(valor, (int, float)) and not isinstance(valor, bool)
            and math.isfinite(valor))


def _validar_linha(simbolo: object, linha: object, simbolos: set) -> None:
    """Valida o símbolo, as colunas e os valores de uma linha."""
    if not isinstance(simbolo, str) or len(simbolo) != 1:
        raise ValueError(f"Símbolo inválido na matriz: {simbolo!r}.")
    if not isinstance(linha, dict) or set(linha) != simbolos:
        raise ValueError(
            f"A linha '{simbolo}' não tem as mesmas colunas que a matriz."
        )
    if not all(map(_numero_finito, linha.values())):
        raise ValueError(f"A linha '{simbolo}' tem valores não numéricos.")


def validar_matriz(matriz: MatrizSubst) -> None:
    """Verifica que a matriz é quadrada e simétrica (dict de dicts).

    Args:
        matriz (dict): Matriz de substituição ``matriz[a][b] -> pontuação``.

    Returns:
        None: Não devolve nada; levanta uma exceção se a matriz for inválida.

    Raises:
        TypeError: Se ``matriz`` não for um dicionário.
        ValueError: Se estiver vazia, contiver o símbolo de gap, tiver
            símbolos que não sejam uma letra, não for quadrada, tiver valores
            que não sejam números finitos ou não for simétrica.

    Example:
        >>> validar_matriz({"A": {"A": 1}})
        >>> validar_matriz({"A": {"A": 1, "-": 0}, "-": {"A": 0, "-": 0}})
        Traceback (most recent call last):
            ...
        ValueError: A matriz não pode conter o símbolo de gap '-'.
    """
    if not isinstance(matriz, dict):
        raise TypeError("A matriz de substituição deve ser um dicionário.")
    if not matriz:
        raise ValueError("A matriz de substituição não pode ser vazia.")
    if GAP in matriz:
        raise ValueError(f"A matriz não pode conter o símbolo de gap '{GAP}'.")
    simbolos = set(matriz)
    for simbolo, linha in matriz.items():
        _validar_linha(simbolo, linha, simbolos)
    if _primeira_assimetria(matriz) is not None:
        raise ValueError("A matriz de substituição não é simétrica.")


def carregar_matriz(texto: str) -> MatrizSubst:
    """Lê uma matriz de substituição a partir de texto tabular.

    A primeira linha não vazia é o cabeçalho (símbolos separados por
    espaços); cada linha seguinte começa pelo símbolo e traz um inteiro por
    coluna.

    Args:
        texto (str): Tabela em texto, com uma linha de cabeçalho.

    Returns:
        dict: Matriz ``matriz[a][b] -> int``.

    Raises:
        TypeError: Se ``texto`` não for uma string.
        ValueError: Se o texto não tiver cabeçalho e linhas, se alguma linha
            tiver o número errado de valores ou valores não inteiros, ou se
            a matriz resultante for inválida (ver :func:`validar_matriz`).

    Example:
        >>> carregar_matriz("  A  C\\nA  1 -1\\nC -1  1")["A"]["C"]
        -1
    """
    if not isinstance(texto, str):
        raise TypeError("O texto da matriz deve ser uma string.")
    linhas = [linha.split() for linha in texto.splitlines() if linha.strip()]
    if len(linhas) < 2:
        raise ValueError(
            "A matriz precisa de cabeçalho e de pelo menos uma linha."
        )
    cabecalho, *corpo = linhas
    matriz = {linha[0]: _ler_linha(linha, cabecalho) for linha in corpo}
    validar_matriz(matriz)
    return matriz


def carregar_blosum62() -> MatrizSubst:
    """Devolve uma cópia nova da matriz BLOSUM62 (23 símbolos, sem gap).

    Returns:
        dict: Matriz ``BLOSUM62[a][b] -> int`` com os 20 aminoácidos e B, Z, X.

    Example:
        >>> carregar_blosum62()["W"]["W"]
        11
    """
    return carregar_matriz(_TEXTO_BLOSUM62)


def carregar_pam250() -> MatrizSubst:
    """Devolve uma cópia nova da matriz PAM250 (23 símbolos, sem gap).

    Returns:
        dict: Matriz ``PAM250[a][b] -> int`` com os 20 aminoácidos e B, Z, X.

    Example:
        >>> carregar_pam250()["W"]["W"]
        17
    """
    return carregar_matriz(_TEXTO_PAM250)


def criar_matriz_simples(
    alfabeto: str, acerto: int = 1, erro: int = -1
) -> MatrizSubst:
    """Cria uma matriz com pontuação fixa para acertos e para erros.

    Args:
        alfabeto (str): Símbolos distintos (por exemplo ``"ACGT"``);
            é convertido para maiúsculas.
        acerto (int): Pontuação de dois símbolos iguais. Default: 1.
        erro (int): Pontuação de dois símbolos diferentes. Default: -1.

    Returns:
        dict: Matriz de substituição simétrica.

    Raises:
        TypeError: Se ``alfabeto`` não for uma string.
        ValueError: Se o alfabeto for vazio, tiver símbolos repetidos ou
            contiver o símbolo de gap.

    Example:
        >>> criar_matriz_simples("AC", 2, -1)
        {'A': {'A': 2, 'C': -1}, 'C': {'A': -1, 'C': 2}}
    """
    if not isinstance(alfabeto, str):
        raise TypeError("O alfabeto deve ser uma string.")
    alfabeto = alfabeto.upper()
    if len(set(alfabeto)) != len(alfabeto):
        raise ValueError("O alfabeto não pode ter símbolos repetidos.")
    matriz = {
        a: {b: acerto if a == b else erro for b in alfabeto} for a in alfabeto
    }
    validar_matriz(matriz)
    return matriz


BLOSUM62: MatrizSubst = carregar_blosum62()
blosum62 = BLOSUM62  # nome usado nos exemplos do enunciado

PAM250: MatrizSubst = carregar_pam250()
pam250 = PAM250  # alias em minúsculas, como blosum62

#: Matriz de substituição para DNA (A, C, G, T).
MATRIZ_DNA: MatrizSubst = carregar_matriz(_TEXTO_MATRIZ_DNA)
