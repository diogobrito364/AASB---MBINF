"""Matrizes de substituição para alinhamento de sequências.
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
    return (isinstance(valor, (int, float)) and not isinstance(valor, bool)
            and math.isfinite(valor))


def _validar_linha(simbolo: object, linha: object, simbolos: set) -> None:
    if not isinstance(simbolo, str) or len(simbolo) != 1:
        raise ValueError(f"Símbolo inválido na matriz: {simbolo!r}.")
    if not isinstance(linha, dict) or set(linha) != simbolos:
        raise ValueError(
            f"A linha '{simbolo}' não tem as mesmas colunas que a matriz."
        )
    if not all(map(_numero_finito, linha.values())):
        raise ValueError(f"A linha '{simbolo}' tem valores não numéricos.")


def validar_matriz(matriz: MatrizSubst) -> None:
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
    return carregar_matriz(_TEXTO_BLOSUM62)


def carregar_pam250() -> MatrizSubst:
    return carregar_matriz(_TEXTO_PAM250)


def criar_matriz_simples(
    alfabeto: str, acerto: int = 1, erro: int = -1
) -> MatrizSubst:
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
