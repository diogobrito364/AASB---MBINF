"""Análise filogenética: distâncias, árvores binárias e UPGMA.

O módulo reúne:

* **Distâncias entre sequências**: distância de edição
  (:func:`distancia_edicao`) e distância derivada do alinhamento global
  (:func:`distancia_alinhamento`), e a matriz de distâncias
  (:func:`matriz_distancias`).
* **Árvore binária enraizada** (:class:`Arvore`), com altura, folhas,
  formato Newick e caminho/distância entre folhas.
* **UPGMA** (:func:`upgma`), com a distância entre clusters ponderada pelo
  número de folhas de cada um, e a variante **WPGMA** (média simples, como
  no slide 22 das aulas) com ``ponderado=False``.

Convenções:

* Os nomes das sequências (folhas) não podem ser vazios nem conter
  espaços ou os caracteres ``( ) , : ; [ ] '``, reservados pelo Newick.
* As sequências são convertidas para maiúsculas e não podem ser vazias.
* Uma matriz de distâncias é um dicionário de dicionários simétrico
  ``D[a][b]``, com valores finitos e não negativos; a diagonal pode faltar
  ou ser 0.
* Num nó interno criado por :func:`upgma`, a altura é metade da distância
  a que os clusters se fundem; as folhas têm altura 0.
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
    """Exige um nome de folha válido (não vazio e seguro para Newick)."""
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
    """Exige um número real finito e não negativo (``bool`` não é aceite)."""
    if isinstance(valor, bool) or not isinstance(valor, (int, float)):
        raise TypeError(f"{descricao} deve ser um número.")
    if not math.isfinite(valor) or valor < 0:
        raise ValueError(f"{descricao} deve ser finito e não negativo.")
    return valor


def _normalizar_seq(seq: object, nome: str) -> str:
    """Garante uma ``str`` não vazia e devolve-a em maiúsculas."""
    if not isinstance(seq, str):
        raise TypeError(
            f"{nome} deve ser uma string, não {type(seq).__name__}."
        )
    if not seq:
        raise ValueError(f"{nome} não pode ser vazia.")
    return seq.upper()


def _quase_iguais(a: float, b: float) -> bool:
    """Compara dois valores com tolerância (erros de arredondamento)."""
    return math.isclose(
        a, b, rel_tol=_TOLERANCIA_RELATIVA, abs_tol=_TOLERANCIA_ABSOLUTA
    )


# ---------------------------------------------------------------------------
# Distâncias entre sequências
# ---------------------------------------------------------------------------
def _linha_seguinte(
    anterior: List[float], simbolo: str, seq2: str, subst: float, indel: float
) -> List[float]:
    """Calcula uma linha da programação dinâmica da distância de edição."""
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
    """Calcula a distância de edição (Levenshtein) entre duas sequências.

    É o custo mínimo de transformar ``seq1`` em ``seq2`` com substituições,
    inserções e remoções. Com os custos por omissão (1 e 1) é a distância
    usada nas aulas.

    Args:
        seq1 (str): Primeira sequência (não vazia).
        seq2 (str): Segunda sequência (não vazia).
        custo_subst (float): Custo de uma substituição. Default: 1.
        custo_indel (float): Custo de uma inserção ou remoção. Default: 1.

    Returns:
        float: Distância mínima (``int`` se os custos forem inteiros).

    Raises:
        TypeError: Se as sequências não forem strings ou os custos não
            forem números.
        ValueError: Se uma sequência for vazia ou um custo for negativo
            ou não finito.

    Example:
        >>> distancia_edicao("CCGTCTACGG", "CCGATCTAGG")
        2
        >>> distancia_edicao("KITTEN", "SITTING")
        3
    """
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
    """Distância derivada do alinhamento global de duas sequências.

    Faz-se o alinhamento global (Needleman-Wunsch) e conta-se o número de
    colunas em que os símbolos diferem (substituições e gaps).

    Note:
        Se houver vários alinhamentos ótimos, o resultado depende do critério
        de desempate de :func:`bioinf.alinhamento.alinhamento_global`.

    Args:
        seq1 (str): Primeira sequência.
        seq2 (str): Segunda sequência.
        matriz_subst (dict): Matriz de substituição (ver
            :mod:`bioinf.matrizes`).
        gap (float): Penalização de gap linear (``int`` ou ``float``,
            finito e não positivo). Default: -8.

    Returns:
        int: Número de colunas diferentes no alinhamento.

    Raises:
        TypeError: Se os argumentos tiverem tipo inválido.
        ValueError: Se as sequências forem vazias ou tiverem símbolos fora
            da matriz, ou se a matriz ou o gap forem inválidos.

    Example:
        >>> from bioinf.matrizes import blosum62
        >>> distancia_alinhamento("HEAG", "HAG", blosum62)
        1
    """
    alinhada1, alinhada2, _ = alinhamento_global(
        seq1, seq2, matriz_subst, gap
    )
    return sum(x != y for x, y in zip(alinhada1, alinhada2))


def _validar_sequencias(seqs: object) -> Dict[str, str]:
    """Valida o dicionário nome -> sequência (pelo menos duas sequências)."""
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
    """Calcula a matriz de distâncias entre todas as sequências.

    A matriz é simétrica por construção (cada par é calculado uma só vez) e
    não inclui a diagonal.

    Args:
        seqs (Mapping[str, str]): Sequências indexadas pelo nome (pelo menos
            duas).
        distancia (Callable): Função ``f(seq_a, seq_b) -> número`` com as
            sequências em maiúsculas. Default: :func:`distancia_edicao`.

    Returns:
        Dict[str, Dict[str, float]]: ``matriz[a][b]`` para ``a != b``.

    Raises:
        TypeError: Se ``seqs`` não for um dicionário, se ``distancia`` não
            for chamável ou devolver algo que não seja um número, ou se os
            nomes ou as sequências não forem strings.
        ValueError: Se houver menos de duas sequências, nomes inválidos,
            sequências vazias ou distâncias negativas ou não finitas.

    Example:
        >>> D = matriz_distancias({"a": "ACGT", "b": "ACCT", "c": "AGGT"})
        >>> D["a"]["b"], D["b"]["c"]
        (1, 2)
    """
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
    """Formata um comprimento de ramo (até 10 algarismos significativos)."""
    return format(valor, ".10g")


def _validar_filhos(esquerda: object, direita: object) -> None:
    """Exige dois filhos do tipo :class:`Arvore` com folhas distintas."""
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
    """Valida a altura de um nó interno (nunca abaixo da dos filhos)."""
    valor = _validar_numero(altura, "A altura")
    minimo = max(esquerda.altura, direita.altura)
    if valor >= minimo:
        return valor
    if _quase_iguais(valor, minimo):
        return minimo
    raise ValueError("A altura de um nó não pode ser inferior à dos filhos.")


class Arvore:
    """Nó de uma árvore binária enraizada, com alturas (ultramétrica).

    Uma **folha** tem nome e altura 0. Um **nó interno** tem dois filhos e
    uma altura não inferior à dos filhos; o comprimento do ramo para cada
    filho é a diferença de alturas. A própria raiz representa a árvore.

    Attributes:
        nome (Optional[str]): Nome da folha (``None`` nos nós internos).
        esquerda (Optional[Arvore]): Filho da esquerda.
        direita (Optional[Arvore]): Filho da direita.
        altura (float): Altura do nó.

    Args:
        nome (Optional[str]): Nome, só para folhas.
        esquerda (Optional[Arvore]): Filho da esquerda, só para nós internos.
        direita (Optional[Arvore]): Filho da direita, só para nós internos.
        altura (float): Altura do nó (0 nas folhas). Default: 0.

    Raises:
        TypeError: Se o nome não for uma string, os filhos não forem
            :class:`Arvore` (ou faltar um deles) ou a altura não for um
            número.
        ValueError: Se uma folha tiver nome inválido ou altura diferente de
            0, se um nó interno tiver nome, se a altura for negativa ou
            inferior à dos filhos, ou se houver folhas repetidas.

    Example:
        >>> a = Arvore.juntar(Arvore.folha("x"), Arvore.folha("y"), 1.5)
        >>> a.newick()
        '(x:1.5,y:1.5);'
        >>> a.distancia("x", "y")
        3.0
    """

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
        """Inicializa uma folha (altura 0)."""
        self.nome = _validar_nome(nome, "O nome da folha")
        if _validar_numero(altura, "A altura") != 0:
            raise ValueError("Uma folha tem altura 0.")
        self.esquerda = self.direita = None
        self.altura = 0.0
        self._n_folhas = 1

    def _iniciar_no(self, nome, esquerda, direita, altura) -> None:
        """Inicializa um nó interno com dois filhos."""
        if nome is not None:
            raise ValueError("Um nó interno não tem nome.")
        _validar_filhos(esquerda, direita)
        self.nome = None
        self.esquerda, self.direita = esquerda, direita
        self.altura = float(_altura_do_no(altura, esquerda, direita))
        self._n_folhas = esquerda.n_folhas + direita.n_folhas

    @classmethod
    def folha(cls, nome: str) -> "Arvore":
        """Cria uma folha.

        Args:
            nome (str): Nome da folha (ver as convenções do módulo).

        Returns:
            Arvore: Folha com altura 0.

        Raises:
            TypeError: Se ``nome`` não for uma string.
            ValueError: Se ``nome`` for vazio ou tiver carateres reservados.

        Example:
            >>> Arvore.folha("s1").newick()
            's1;'
        """
        return cls(nome=nome)

    @classmethod
    def juntar(
        cls, esquerda: "Arvore", direita: "Arvore", altura: float
    ) -> "Arvore":
        """Cria um nó interno que une duas árvores.

        Args:
            esquerda (Arvore): Filho da esquerda.
            direita (Arvore): Filho da direita.
            altura (float): Altura do novo nó (>= à dos filhos).

        Returns:
            Arvore: Nó interno.

        Raises:
            TypeError: Se os filhos não forem :class:`Arvore` ou a altura
                não for um número.
            ValueError: Se a altura for negativa ou inferior à dos filhos,
                ou se as árvores partilharem folhas.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.altura
            1.0
        """
        return cls(esquerda=esquerda, direita=direita, altura=altura)

    def e_folha(self) -> bool:
        """Indica se o nó é uma folha.

        Returns:
            bool: ``True`` para folhas.

        Example:
            >>> Arvore.folha("a").e_folha()
            True
        """
        return self.esquerda is None

    @property
    def n_folhas(self) -> int:
        """Número de folhas da (sub)árvore.

        Returns:
            int: Número de folhas (1 numa folha).

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.n_folhas
            2
        """
        return self._n_folhas

    def folhas(self) -> List[str]:
        """Nomes das folhas, da esquerda para a direita.

        Returns:
            List[str]: Nomes das folhas.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.folhas()
            ['a', 'b']
        """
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
        """Alturas dos nós internos, por ordem crescente.

        Returns:
            List[float]: Alturas (lista vazia numa folha).

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.alturas_internas()
            [1.0]
        """
        alturas: List[float] = []
        pilha = [self]
        while pilha:
            no = pilha.pop()
            if not no.e_folha():
                alturas.append(no.altura)
                pilha.extend((no.esquerda, no.direita))
        return sorted(alturas)

    def como_tuplo(self) -> Estrutura:
        """Estrutura aninhada de tuplos, como nas aulas.

        Returns:
            Union[str, tuple]: Nome (folha) ou par ``(esquerda, direita)``.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.como_tuplo()
            ('a', 'b')
        """
        if self.e_folha():
            return self.nome
        return (self.esquerda.como_tuplo(), self.direita.como_tuplo())

    def _newick_no(self) -> str:
        """Newick do nó, sem ponto e vírgula final."""
        if self.e_folha():
            return self.nome
        partes = [
            f"{filho._newick_no()}:{_formatar(self.altura - filho.altura)}"
            for filho in (self.esquerda, self.direita)
        ]
        return "(" + ",".join(partes) + ")"

    def newick(self) -> str:
        """Representação em formato Newick, com comprimentos de ramo.

        O comprimento de cada ramo é a diferença de alturas entre o pai e
        o filho, com até 10 algarismos significativos. A raiz não tem ramo.

        Note:
            A implementação é recursiva: árvores com mais de cerca de 900
            níveis excedem o limite de recursão do Python.

        Returns:
            str: Texto Newick terminado em ``;``.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> a.newick()
            '(a:1,b:1);'
        """
        return self._newick_no() + ";"

    def _caminho_da_raiz(self, nome: object) -> List["Arvore"]:
        """Nós desde esta raiz até à folha ``nome`` (inclusive)."""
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
        """Nós do caminho entre duas folhas, passando pelo seu ancestral.

        Args:
            folha_a (str): Nome da primeira folha.
            folha_b (str): Nome da segunda folha.

        Returns:
            List[Arvore]: Nós de ``folha_a`` até ``folha_b``; se forem a
            mesma folha, só essa folha.

        Raises:
            TypeError: Se um nome não for uma string.
            ValueError: Se um nome for inválido ou não existir na árvore.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 1)
            >>> [no.nome for no in a.caminho("a", "b")]
            ['a', None, 'b']
        """
        da_raiz_a = self._caminho_da_raiz(folha_a)
        da_raiz_b = self._caminho_da_raiz(folha_b)
        comuns = sum(1 for _ in takewhile(
            lambda par: par[0] is par[1], zip(da_raiz_a, da_raiz_b)
        ))
        subida = list(reversed(da_raiz_a[comuns - 1:]))
        return subida + da_raiz_b[comuns:]

    def distancia(self, folha_a: str, folha_b: str) -> float:
        """Distância entre duas folhas (soma dos ramos do caminho).

        Numa árvore ultramétrica é o dobro da altura do ancestral comum.

        Args:
            folha_a (str): Nome da primeira folha.
            folha_b (str): Nome da segunda folha.

        Returns:
            float: Comprimento do caminho (0 se for a mesma folha).

        Raises:
            TypeError: Se um nome não for uma string.
            ValueError: Se um nome for inválido ou não existir na árvore.

        Example:
            >>> a = Arvore.juntar(Arvore.folha("a"), Arvore.folha("b"), 2)
            >>> a.distancia("a", "b")
            4.0
        """
        no_a = self.caminho(folha_a, folha_b)
        return float(sum(
            abs(x.altura - y.altura) for x, y in zip(no_a, no_a[1:])
        ))

    def __repr__(self) -> str:
        """Representação: o Newick da árvore."""
        return f"Arvore({self.newick()!r})"


# ---------------------------------------------------------------------------
# UPGMA
# ---------------------------------------------------------------------------
def _linha_de_distancias(nome: str, linha: object, nomes: List[str]):
    """Valida e limpa a linha de um taxon (sem a diagonal)."""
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
    """Valida a matriz de distâncias e devolve nomes e linhas limpas."""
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
    """Cria as folhas e a matriz indexada por números inteiros."""
    ids = {nome: i for i, nome in enumerate(nomes)}
    arvores = {ids[nome]: Arvore.folha(nome) for nome in nomes}
    matriz = {
        ids[a]: {ids[b]: d for b, d in linha.items()}
        for a, linha in dist.items()
    }
    return list(arvores), arvores, matriz


def _par_mais_proximo(ativos: List[int], matriz) -> Tuple[int, int]:
    """Par de clusters mais próximo (o primeiro, em caso de empate)."""
    pares = list(combinations(ativos, 2))
    menor = min(matriz[i][j] for i, j in pares)
    return next(
        (i, j) for i, j in pares if _quase_iguais(matriz[i][j], menor)
    )


def _remover(cluster: int, ativos: List[int], arvores, matriz) -> None:
    """Retira um cluster do estado do algoritmo."""
    ativos.remove(cluster)
    del arvores[cluster]
    del matriz[cluster]
    for linha in matriz.values():
        linha.pop(cluster, None)


def _fundir(
    ativos: List[int], arvores, matriz, i: int, j: int, ponderado: bool
) -> None:
    """Funde os clusters ``i`` e ``j`` e atualiza as distâncias.

    Com ``ponderado`` (UPGMA) os pesos são os números de folhas dos
    clusters; sem ele (WPGMA) os dois pesos são iguais.
    """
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
    """Exige um ``bool`` (os inteiros 0 e 1 não são aceites)."""
    if not isinstance(valor, bool):
        raise TypeError(
            f"{nome} deve ser um bool, não {type(valor).__name__}."
        )
    return valor


def upgma(matriz: MatrizDist, ponderado: bool = True) -> Arvore:
    """Constrói a árvore filogenética pelo método UPGMA (ou WPGMA).

    Em cada passo fundem-se os dois clusters mais próximos. Com
    ``ponderado=True`` (UPGMA, por omissão) a distância do novo cluster
    ``A+B`` a cada outro cluster ``K`` é a média ponderada pelo número de
    folhas de cada um, ou seja, a média das distâncias entre todos os pares
    de folhas:

    ``d(A+B, K) = (|A| * d(A, K) + |B| * d(B, K)) / (|A| + |B|)``

    Com ``ponderado=False`` (WPGMA) usa-se a média simples
    ``(d(A, K) + d(B, K)) / 2``, que é a que o slide 22 das aulas aplica. As
    duas variantes só diferem quando os clusters fundidos têm tamanhos
    diferentes e coincidem em matrizes ultramétricas. A altura do nó criado é
    metade da distância de fusão.

    Note:
        Na matriz do exemplo das aulas (``s1`` a ``s5``) a última fusão
        ocorre a 6.5 (altura 3.25) com ``ponderado=True`` e a 6.125 (altura
        3.0625) com ``ponderado=False``; a topologia é a mesma.
        Critério de desempate: fundem-se os primeiros clusters da lista (as
        folhas pela ordem da matriz, os clusters novos no fim), com
        tolerância de arredondamento. O filho da esquerda é o primeiro.

    Args:
        matriz (Dict[str, Dict[str, float]]): Matriz de distâncias simétrica
            (ver :func:`matriz_distancias`); a diagonal pode faltar ou ser 0.
            Não é modificada.
        ponderado (bool): ``True`` para o UPGMA ponderado pelo número de
            folhas; ``False`` para a média simples (WPGMA). Default: ``True``.

    Returns:
        Arvore: Raiz da árvore binária enraizada.

    Raises:
        TypeError: Se a matriz ou as suas linhas não forem dicionários, se
            os nomes ou as distâncias tiverem tipo inválido, ou se
            ``ponderado`` não for um ``bool``.
        ValueError: Se houver menos de dois taxa, nomes inválidos, linhas
            incompletas, distâncias negativas ou não finitas, matriz
            assimétrica ou diagonal não nula.

    Example:
        >>> D = matriz_distancias({"s1": "CCGTCTACGG", "s2": "CCGATCTAGG",
        ...                        "s3": "CCTCATGTAG", "s4": "TCTAAGGAAG",
        ...                        "s5": "ATAAGGGAAG"})
        >>> arvore = upgma(D)
        >>> arvore.newick()
        '((s4:1.5,s5:1.5):1.75,(s3:2.25,(s1:1,s2:1):1.25):1);'
        >>> arvore.alturas_internas()
        [1.0, 1.5, 2.25, 3.25]
        >>> upgma(D, ponderado=False).alturas_internas()
        [1.0, 1.5, 2.25, 3.0625]
    """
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
    """Constrói a árvore UPGMA diretamente a partir das sequências.

    Equivale a ``upgma(matriz_distancias(seqs, distancia), ponderado)``.

    Args:
        seqs (Mapping[str, str]): Sequências indexadas pelo nome.
        distancia (Callable): Função de distância entre duas sequências.
            Default: :func:`distancia_edicao`.
        ponderado (bool): ``True`` para UPGMA, ``False`` para WPGMA (ver
            :func:`upgma`). Default: ``True``.

    Returns:
        Arvore: Raiz da árvore.

    Raises:
        TypeError: Ver :func:`matriz_distancias` e :func:`upgma`.
        ValueError: Ver :func:`matriz_distancias` e :func:`upgma`.

    Example:
        >>> arvore_de_sequencias({"a": "AAAA", "b": "AAAT", "c": "TTTT"})
        Arvore('(c:1.75,(a:0.5,b:0.5):1.25);')
    """
    return upgma(matriz_distancias(seqs, distancia), ponderado)
