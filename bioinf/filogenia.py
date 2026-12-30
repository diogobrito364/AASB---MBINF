"""Análise filogenética: distâncias, árvores binárias e UPGMA.
"""

import math
import re
from itertools import combinations, takewhile
from typing import Callable, Dict, List, Mapping, Optional, Tuple, Union

from bioinf.alinhamento import alinhamento_global
from bioinf.matrizes import MatrizSubst

MatrizDist = Dict[str, Dict[str, float]]
Estrutura = Union[str, tuple]

_NOME_INVALIDO = re.compile(r"[\s(),:;\[\]']")
_TOLERANCIA_RELATIVA = 1e-9
_TOLERANCIA_ABSOLUTA = 1e-12

__all__ = [
    "distancia_edicao",
    "distancia_alinhamento",
    "matriz_distancias",
    "Arvore",
    "upgma",
    "arvore_de_sequencias",
]


# ---------------------------------------------------------------------------
# Validação
# ---------------------------------------------------------------------------
def _validar_nome(nome: object, contexto: str = "O nome") -> str:
    if not isinstance(nome, str):
        raise TypeError(
            f"{contexto} deve ser uma string, não {type(nome).__name__}."
        )
    if not nome or _NOME_INVALIDO.search(nome):
        raise ValueError(
            f"{contexto} é vazio ou tem carateres reservados do Newick: "
            f"{nome!r}."
        )
    return nome


def _validar_numero(valor: object, descricao: str) -> float:
    if isinstance(valor, bool) or not isinstance(valor, (int, float)):
        raise TypeError(f"{descricao} deve ser um número.")
    if not math.isfinite(valor) or valor < 0:
        raise ValueError(f"{descricao} deve ser finito e não negativo.")
    return valor


def _normalizar_seq(seq: object, nome: str) -> str:
    if not isinstance(seq, str):
        raise TypeError(
            f"{nome} deve ser uma string, não {type(seq).__name__}."
        )
    if not seq:
        raise ValueError(f"{nome} não pode ser vazia.")
    return seq.upper()


def _quase_iguais(a: float, b: float) -> bool:
    return math.isclose(
        a, b, rel_tol=_TOLERANCIA_RELATIVA, abs_tol=_TOLERANCIA_ABSOLUTA
    )


# ---------------------------------------------------------------------------
# Distâncias entre sequências
# ---------------------------------------------------------------------------
def _linha_seguinte(
    anterior: List[float], simbolo: str, seq2: str, subst: float, indel: float
) -> List[float]:
    atual = [anterior[0] + indel]
    for j, outro in enumerate(seq2, 1):
        troca = 0 if simbolo == outro else subst
        atual.append(min(
            anterior[j - 1] + troca,   # substituição (ou igualdade)
            anterior[j] + indel,       # remoção
            atual[j - 1] + indel,      # inserção
        ))
    return atual


def distancia_edicao(
    seq1: str, seq2: str, custo_subst: float = 1, custo_indel: float = 1
) -> float:
    s1 = _normalizar_seq(seq1, "seq1")
    s2 = _normalizar_seq(seq2, "seq2")
    subst = _validar_numero(custo_subst, "custo_subst")
    indel = _validar_numero(custo_indel, "custo_indel")
    linha = [j * indel for j in range(len(s2) + 1)]
    for simbolo in s1:
        linha = _linha_seguinte(linha, simbolo, s2, subst, indel)
    return linha[-1]


def distancia_alinhamento(
    seq1: str, seq2: str, matriz_subst: MatrizSubst, gap: float = -8
) -> int:
    alinhada1, alinhada2, _ = alinhamento_global(
        seq1, seq2, matriz_subst, gap
    )
    return sum(x != y for x, y in zip(alinhada1, alinhada2))


def _validar_sequencias(seqs: object) -> Dict[str, str]:
    if not isinstance(seqs, Mapping):
        raise TypeError("seqs deve ser um dicionário nome -> sequência.")
    if len(seqs) < 2:
        raise ValueError("São precisas pelo menos duas sequências.")
    return {
        _validar_nome(nome): _normalizar_seq(seq, f"A sequência '{nome}'")
        for nome, seq in seqs.items()
    }


def matriz_distancias(
    seqs: Mapping[str, str],
    distancia: Callable[[str, str], float] = distancia_edicao,
) -> MatrizDist:
    if not callable(distancia):
        raise TypeError("distancia deve ser uma função.")
    validas = _validar_sequencias(seqs)
    matriz: MatrizDist = {nome: {} for nome in validas}
    for a, b in combinations(validas, 2):
        valor = _validar_numero(
            distancia(validas[a], validas[b]), f"A distância {a}-{b}"
        )
        matriz[a][b] = matriz[b][a] = valor
    return matriz


# ---------------------------------------------------------------------------
# Árvore binária enraizada
# ---------------------------------------------------------------------------
def _formatar(valor: float) -> str:
    return format(valor, ".10g")


def _validar_filhos(esquerda: object, direita: object) -> None:
    for filho in (esquerda, direita):
        if not isinstance(filho, Arvore):
            raise TypeError(
                "Um nó interno precisa de dois filhos do tipo Arvore."
            )
    repetidas = set(esquerda.folhas()) & set(direita.folhas())
    if repetidas:
        raise ValueError(
            f"Folhas repetidas na árvore: {', '.join(sorted(repetidas))}."
        )


def _altura_do_no(altura: object, esquerda: "Arvore", direita: "Arvore"):
    valor = _validar_numero(altura, "A altura")
    minimo = max(esquerda.altura, direita.altura)
    if valor >= minimo:
        return valor
    if _quase_iguais(valor, minimo):
        return minimo
    raise ValueError("A altura de um nó não pode ser inferior à dos filhos.")


class Arvore:
    def __init__(
        self,
        nome: Optional[str] = None,
        esquerda: Optional["Arvore"] = None,
        direita: Optional["Arvore"] = None,
        altura: float = 0,
    ):
        if esquerda is None and direita is None:
            self._iniciar_folha(nome, altura)
        else:
            self._iniciar_no(nome, esquerda, direita, altura)

    def _iniciar_folha(self, nome: object, altura: object) -> None:
        self.nome = _validar_nome(nome, "O nome da folha")
        if _validar_numero(altura, "A altura") != 0:
            raise ValueError("Uma folha tem altura 0.")
        self.esquerda = self.direita = None
        self.altura = 0.0
        self._n_folhas = 1

    def _iniciar_no(self, nome, esquerda, direita, altura) -> None:
        if nome is not None:
            raise ValueError("Um nó interno não tem nome.")
        _validar_filhos(esquerda, direita)
        self.nome = None
        self.esquerda, self.direita = esquerda, direita
        self.altura = float(_altura_do_no(altura, esquerda, direita))
        self._n_folhas = esquerda.n_folhas + direita.n_folhas

    @classmethod
    def folha(cls, nome: str) -> "Arvore":
        return cls(nome=nome)

    @classmethod
    def juntar(
        cls, esquerda: "Arvore", direita: "Arvore", altura: float
    ) -> "Arvore":
        return cls(esquerda=esquerda, direita=direita, altura=altura)

    def e_folha(self) -> bool:
        return self.esquerda is None

    @property
    def n_folhas(self) -> int:
        return self._n_folhas

    def folhas(self) -> List[str]:
        nomes: List[str] = []
        pilha = [self]
        while pilha:
            no = pilha.pop()
            if no.e_folha():
                nomes.append(no.nome)
            else:
                pilha.extend((no.direita, no.esquerda))
        return nomes

    def alturas_internas(self) -> List[float]:
        alturas: List[float] = []
        pilha = [self]
        while pilha:
            no = pilha.pop()
            if not no.e_folha():
                alturas.append(no.altura)
                pilha.extend((no.esquerda, no.direita))
        return sorted(alturas)

    def como_tuplo(self) -> Estrutura:
        if self.e_folha():
            return self.nome
        return (self.esquerda.como_tuplo(), self.direita.como_tuplo())

    def _newick_no(self) -> str:
        if self.e_folha():
            return self.nome
        partes = [
            f"{filho._newick_no()}:{_formatar(self.altura - filho.altura)}"
            for filho in (self.esquerda, self.direita)
        ]
        return "(" + ",".join(partes) + ")"

    def newick(self) -> str:
        return self._newick_no() + ";"

    def _caminho_da_raiz(self, nome: object) -> List["Arvore"]:
        _validar_nome(nome, "O nome da folha")
        pilha = [(self, [self])]
        while pilha:
            no, caminho = pilha.pop()
            if no.e_folha() and no.nome == nome:
                return caminho
            if not no.e_folha():
                for filho in (no.direita, no.esquerda):
                    pilha.append((filho, caminho + [filho]))
        raise ValueError(f"A folha {nome!r} não existe na árvore.")

    def caminho(self, folha_a: str, folha_b: str) -> List["Arvore"]:
        da_raiz_a = self._caminho_da_raiz(folha_a)
        da_raiz_b = self._caminho_da_raiz(folha_b)
        comuns = sum(1 for _ in takewhile(
            lambda par: par[0] is par[1], zip(da_raiz_a, da_raiz_b)
        ))
        subida = list(reversed(da_raiz_a[comuns - 1:]))
        return subida + da_raiz_b[comuns:]

    def distancia(self, folha_a: str, folha_b: str) -> float:
        no_a = self.caminho(folha_a, folha_b)
        return float(sum(
            abs(x.altura - y.altura) for x, y in zip(no_a, no_a[1:])
        ))

    def __repr__(self) -> str:
        return f"Arvore({self.newick()!r})"


# ---------------------------------------------------------------------------
# UPGMA
# ---------------------------------------------------------------------------
def _linha_de_distancias(nome: str, linha: object, nomes: List[str]):
    if not isinstance(linha, Mapping):
        raise TypeError(f"A linha '{nome}' da matriz deve ser um dicionário.")
    limpa = {
        outro: _validar_numero(valor, f"A distância {nome}-{outro}")
        for outro, valor in linha.items() if outro != nome
    }
    if set(limpa) != set(nomes) - {nome}:
        raise ValueError(
            f"A linha '{nome}' não tem distâncias para todos os outros taxa."
        )
    if linha.get(nome, 0) != 0:
        raise ValueError(f"A distância de '{nome}' a si própria deve ser 0.")
    return limpa


def _validar_matriz(matriz: object) -> Tuple[List[str], MatrizDist]:
    if not isinstance(matriz, Mapping):
        raise TypeError("A matriz de distâncias deve ser um dicionário.")
    if len(matriz) < 2:
        raise ValueError("São precisos pelo menos dois taxa.")
    nomes = [_validar_nome(nome, "O nome do taxon") for nome in matriz]
    limpa = {n: _linha_de_distancias(n, matriz[n], nomes) for n in nomes}
    for a, b in combinations(nomes, 2):
        if not _quase_iguais(limpa[a][b], limpa[b][a]):
            raise ValueError(f"A matriz não é simétrica em ({a}, {b}).")
    return nomes, limpa


def _estado_inicial(nomes: List[str], dist: MatrizDist):
    ids = {nome: i for i, nome in enumerate(nomes)}
    arvores = {ids[nome]: Arvore.folha(nome) for nome in nomes}
    matriz = {
        ids[a]: {ids[b]: d for b, d in linha.items()}
        for a, linha in dist.items()
    }
    return list(arvores), arvores, matriz


def _par_mais_proximo(ativos: List[int], matriz) -> Tuple[int, int]:
    pares = list(combinations(ativos, 2))
    menor = min(matriz[i][j] for i, j in pares)
    return next(
        (i, j) for i, j in pares if _quase_iguais(matriz[i][j], menor)
    )


def _remover(cluster: int, ativos: List[int], arvores, matriz) -> None:
    ativos.remove(cluster)
    del arvores[cluster]
    del matriz[cluster]
    for linha in matriz.values():
        linha.pop(cluster, None)


def _fundir(
    ativos: List[int], arvores, matriz, i: int, j: int, ponderado: bool
) -> None:
    ni, nj = arvores[i].n_folhas, arvores[j].n_folhas
    if not ponderado:
        ni = nj = 1
    novo = max(matriz) + 1
    arvores[novo] = Arvore.juntar(arvores[i], arvores[j], matriz[i][j] / 2)
    matriz[novo] = {}
    for k in ativos:
        if k not in (i, j):
            media = (ni * matriz[i][k] + nj * matriz[j][k]) / (ni + nj)
            matriz[novo][k] = matriz[k][novo] = media
    _remover(i, ativos, arvores, matriz)
    _remover(j, ativos, arvores, matriz)
    ativos.append(novo)


def _exigir_booleano(valor: object, nome: str) -> bool:
    if not isinstance(valor, bool):
        raise TypeError(
            f"{nome} deve ser um bool, não {type(valor).__name__}."
        )
    return valor


def upgma(matriz: MatrizDist, ponderado: bool = True) -> Arvore:
    _exigir_booleano(ponderado, "ponderado")
    nomes, dist = _validar_matriz(matriz)
    ativos, arvores, indexada = _estado_inicial(nomes, dist)
    while len(ativos) > 1:
        i, j = _par_mais_proximo(ativos, indexada)
        _fundir(ativos, arvores, indexada, i, j, ponderado)
    return arvores[ativos[0]]


def arvore_de_sequencias(
    seqs: Mapping[str, str],
    distancia: Callable[[str, str], float] = distancia_edicao,
    ponderado: bool = True,
) -> Arvore:
    return upgma(matriz_distancias(seqs, distancia), ponderado)
