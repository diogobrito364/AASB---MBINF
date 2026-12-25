"""Manipulação e análise elementar de sequências biológicas.

Este módulo reúne as operações básicas sobre sequências de DNA, RNA e
proteínas: limpeza, validação, composição, complemento, transcrição,
tradução e procura de proteínas nas seis grelhas de leitura.

Convenções (válidas para todo o módulo):

* Maiúsculas e minúsculas são aceites; os resultados são sempre devolvidos
  em **maiúsculas**.
* Argumentos que não são ``str`` levantam :class:`TypeError`.
* Símbolos fora do alfabeto esperado levantam :class:`ValueError`, exceto nas
  funções ``validar_*``, que devolvem ``bool``.
* A sequência vazia é válida (verdade vácua) e é aceite por todas as funções.
* O codão de paragem é representado por :data:`CODAO_STOP` (``"_"``), tal como
  no ``prots.py`` e nas expressões regulares usadas nas aulas.
"""

import random
import re
from collections import Counter
from typing import Dict, FrozenSet, List, Optional

#: Nucleótidos de DNA.
ALFABETO_DNA: FrozenSet[str] = frozenset("ACGT")
#: Nucleótidos de RNA.
ALFABETO_RNA: FrozenSet[str] = frozenset("ACGU")
#: Os 20 aminoácidos canónicos.
ALFABETO_PROTEINA: FrozenSet[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOS_PROTEINA: FrozenSet[str] = frozenset("BXZ")

CODAO_STOP = "_"

# Tabela genética padrão (NCBI, tabela 1), na ordem T, C, A, G em cada posição.
_AMINOACIDOS = (
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
)
_TAB_COMPLEMENTO = str.maketrans("ACGT", "TGCA")
_RE_PROTEINA = re.compile(
    f"M[^{re.escape(CODAO_STOP)}]*(?={re.escape(CODAO_STOP)})"
)


def _construir_codigo_genetico() -> Dict[str, str]:
    """Constrói o dicionário codão -> aminoácido (stop = ``CODAO_STOP``)."""
    bases = "TCAG"
    codoes = (a + b + c for a in bases for b in bases for c in bases)
    return dict(zip(codoes, _AMINOACIDOS.replace("*", CODAO_STOP)))


#: Código genético padrão: codão -> aminoácido (stop = ``CODAO_STOP``).
CODIGO_GENETICO: Dict[str, str] = _construir_codigo_genetico()


# ---------------------------------------------------------------------------
# Auxiliares privados
# ---------------------------------------------------------------------------
def _como_texto(seq: object) -> str:
    """Verifica que ``seq`` é uma ``str`` e devolve-a em maiúsculas."""
    if not isinstance(seq, str):
        raise TypeError(
            f"A sequência deve ser uma string, não {type(seq).__name__}."
        )
    return seq.upper()


def _exigir_alfabeto(seq: object, alfabeto: FrozenSet[str], tipo: str) -> str:
    """Devolve ``seq`` em maiúsculas, ou levanta ``ValueError`` se inválida."""
    texto = _como_texto(seq)
    invalidos = sorted(set(texto) - alfabeto)
    if invalidos:
        raise ValueError(
            f"Símbolos inválidos para {tipo}: {', '.join(invalidos)}."
        )
    return texto


def _exigir_nucleico(seq: object) -> str:
    """Aceita DNA ou RNA (sem misturar T e U); devolve maiúsculas."""
    texto = _como_texto(seq)
    simbolos = set(texto)
    if simbolos <= ALFABETO_DNA or simbolos <= ALFABETO_RNA:
        return texto
    raise ValueError("A sequência não é DNA nem RNA válidos.")


# ---------------------------------------------------------------------------
# Limpeza e validação
# ---------------------------------------------------------------------------
def limpar_sequencia(texto: str) -> str:
    """Remove espaços, mudanças de linha e dígitos e converte para maiúsculas.

    Útil para sequências copiadas de bases de dados (blocos de 10 letras,
    numeração à esquerda, etc.).

    Args:
        texto (str): Texto bruto com a sequência.

    Returns:
        str: Sequência sem separadores, em maiúsculas.

    Raises:
        TypeError: Se ``texto`` não for uma string.

    Example:
        >>> limpar_sequencia("1 atagcagg\\n11 aactacaa")
        'ATAGCAGGAACTACAA'
    """
    return re.sub(r"[\s\d]+", "", _como_texto(texto))


def validar_dna(seq: str) -> bool:
    """Indica se a sequência contém apenas nucleótidos de DNA (A, C, G, T).

    Args:
        seq (str): Sequência a validar (maiúsculas ou minúsculas).

    Returns:
        bool: ``True`` se válida (a sequência vazia é válida).

    Raises:
        TypeError: Se ``seq`` não for uma string.

    Example:
        >>> validar_dna("aTGC")
        True
        >>> validar_dna("ATGU")
        False
    """
    return set(_como_texto(seq)) <= ALFABETO_DNA


def validar_rna(seq: str) -> bool:
    """Indica se a sequência contém apenas nucleótidos de RNA (A, C, G, U).

    Args:
        seq (str): Sequência a validar (maiúsculas ou minúsculas).

    Returns:
        bool: ``True`` se válida (a sequência vazia é válida).

    Raises:
        TypeError: Se ``seq`` não for uma string.

    Example:
        >>> validar_rna("ACGU")
        True
        >>> validar_rna("ACGT")
        False
    """
    return set(_como_texto(seq)) <= ALFABETO_RNA


def validar_proteina(seq: str, permitir_ambiguos: bool = False) -> bool:
    """Indica se a sequência usa apenas os 20 aminoácidos canónicos.

    Nota: sequências como ``"ACG"`` são simultaneamente válidas como DNA,
    RNA e proteína; o tipo não pode ser inferido só pelo alfabeto.

    Args:
        seq (str): Sequência a validar (maiúsculas ou minúsculas).
        permitir_ambiguos (bool): Se ``True``, aceita também B, Z e X.
            Default: ``False``.

    Returns:
        bool: ``True`` se válida (a sequência vazia é válida).

    Raises:
        TypeError: Se ``seq`` não for uma string.

    Example:
        >>> validar_proteina("MKV")
        True
        >>> validar_proteina("MKB"), validar_proteina("MKB", True)
        (False, True)
    """
    alfabeto = ALFABETO_PROTEINA
    if permitir_ambiguos:
        alfabeto = alfabeto | AMBIGUOS_PROTEINA
    return set(_como_texto(seq)) <= alfabeto


# ---------------------------------------------------------------------------
# Composição
# ---------------------------------------------------------------------------
def contar_nucleotidos(seq: str) -> Dict[str, int]:
    """Conta cada nucleótido de uma sequência de DNA.

    Devolve sempre as quatro chaves, mesmo quando a contagem é zero.

    Args:
        seq (str): Sequência de DNA.

    Returns:
        Dict[str, int]: Contagens para ``A``, ``C``, ``G`` e ``T``.

    Raises:
        TypeError: Se ``seq`` não for uma string.
        ValueError: Se ``seq`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> contar_nucleotidos("AATTCC")
        {'A': 2, 'C': 2, 'G': 0, 'T': 2}
    """
    contagem = Counter(_exigir_alfabeto(seq, ALFABETO_DNA, "DNA"))
    return {base: contagem[base] for base in "ACGT"}


def percentagem_gc(seq: str) -> float:
    """Calcula a percentagem de G e C numa sequência de DNA ou RNA.

    Args:
        seq (str): Sequência de DNA ou RNA.

    Returns:
        float: Valor entre 0 e 100. Devolve ``0.0`` para a sequência vazia.

    Raises:
        TypeError: Se ``seq`` não for uma string.
        ValueError: Se ``seq`` não for DNA nem RNA válidos.

    Example:
        >>> percentagem_gc("ATGC")
        50.0
        >>> percentagem_gc("")
        0.0
    """
    texto = _exigir_nucleico(seq)
    if not texto:
        return 0.0
    return 100.0 * (texto.count("G") + texto.count("C")) / len(texto)


# ---------------------------------------------------------------------------
# Complemento e reverso
# ---------------------------------------------------------------------------
def complemento(seq: str) -> str:
    """Devolve o complemento de uma sequência de DNA (A<->T, C<->G).

    Args:
        seq (str): Sequência de DNA.

    Returns:
        str: Sequência complementar, na mesma ordem de leitura.

    Raises:
        TypeError: Se ``seq`` não for uma string.
        ValueError: Se ``seq`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> complemento("ATGC")
        'TACG'
    """
    texto = _exigir_alfabeto(seq, ALFABETO_DNA, "DNA")
    return texto.translate(_TAB_COMPLEMENTO)


def reverso(seq: str) -> str:
    """Inverte a ordem de uma sequência (qualquer tipo), em maiúsculas.

    Args:
        seq (str): Sequência de DNA, RNA ou proteína.

    Returns:
        str: Sequência lida do fim para o início.

    Raises:
        TypeError: Se ``seq`` não for uma string.

    Example:
        >>> reverso("atgc")
        'CGTA'
    """
    return _como_texto(seq)[::-1]


def complemento_reverso(seq: str) -> str:
    """Devolve o complemento reverso (cadeia oposta, lida de 5' para 3').

    Args:
        seq (str): Sequência de DNA.

    Returns:
        str: Complemento reverso.

    Raises:
        TypeError: Se ``seq`` não for uma string.
        ValueError: Se ``seq`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> complemento_reverso("ACGGT")
        'ACCGT'
    """
    return complemento(seq)[::-1]


# ---------------------------------------------------------------------------
# Transcrição
# ---------------------------------------------------------------------------
def transcrever(dna: str) -> str:
    """Transcreve a cadeia codificante de DNA para RNA (T -> U).

    Assume que ``dna`` é a cadeia codificante (igual ao mRNA), como na
    ficha das aulas. Para partir da cadeia molde, usar
    :func:`transcrever_de_molde`.

    Args:
        dna (str): Cadeia codificante de DNA.

    Returns:
        str: Sequência de RNA.

    Raises:
        TypeError: Se ``dna`` não for uma string.
        ValueError: Se ``dna`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> transcrever("aaTTaGt")
        'AAUUAGU'
    """
    return _exigir_alfabeto(dna, ALFABETO_DNA, "DNA").replace("T", "U")


def transcrever_de_molde(molde: str) -> str:
    """Transcreve a partir da cadeia molde (3'->5' lida de 5' para 3').

    O RNA produzido é o complemento reverso do molde, com U no lugar de T.

    Args:
        molde (str): Cadeia molde de DNA.

    Returns:
        str: Sequência de RNA.

    Raises:
        TypeError: Se ``molde`` não for uma string.
        ValueError: Se ``molde`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> transcrever_de_molde("TCAT")
        'AUGA'
    """
    return complemento_reverso(molde).replace("T", "U")


def retrotranscrever(rna: str) -> str:
    """Converte RNA em DNA (U -> T).

    Args:
        rna (str): Sequência de RNA.

    Returns:
        str: Sequência de DNA.

    Raises:
        TypeError: Se ``rna`` não for uma string.
        ValueError: Se ``rna`` contiver símbolos que não sejam A, C, G, U.

    Example:
        >>> retrotranscrever("AUGC")
        'ATGC'
    """
    return _exigir_alfabeto(rna, ALFABETO_RNA, "RNA").replace("U", "T")


# ---------------------------------------------------------------------------
# Tradução e proteínas
# ---------------------------------------------------------------------------
def dividir_codoes(dna: str, fase: int = 0) -> List[str]:
    """Divide o DNA em codões consecutivos a partir de uma fase de leitura.

    Um fragmento final com menos de três bases é ignorado.

    Args:
        dna (str): Sequência de DNA.
        fase (int): Deslocamento inicial (0, 1 ou 2). Default: 0.

    Returns:
        List[str]: Lista de codões (cada um com 3 bases).

    Raises:
        TypeError: Se ``dna`` não for uma string.
        ValueError: Se ``dna`` for inválido ou ``fase`` não estiver em 0-2.

    Example:
        >>> dividir_codoes("ATGGCCA")
        ['ATG', 'GCC']
        >>> dividir_codoes("ATGGCCA", fase=1)
        ['TGG', 'CCA']
    """
    texto = _exigir_alfabeto(dna, ALFABETO_DNA, "DNA")
    if fase not in (0, 1, 2):
        raise ValueError(f"A fase deve ser 0, 1 ou 2, recebido {fase!r}.")
    texto = texto[fase:]
    return [texto[i:i + 3] for i in range(0, len(texto) - 2, 3)]


def traduzir(dna: str, fase: int = 0, parar_no_stop: bool = False) -> str:
    """Traduz DNA em aminoácidos com o código genético padrão.

    Args:
        dna (str): Sequência de DNA (cadeia codificante).
        fase (int): Grelha de leitura (0, 1 ou 2). Default: 0.
        parar_no_stop (bool): Se ``True``, termina no primeiro codão de
            paragem (que não é incluído). Default: ``False``.

    Returns:
        str: Sequência de aminoácidos; os codões de paragem aparecem como
        :data:`CODAO_STOP` quando ``parar_no_stop`` é ``False``.

    Raises:
        TypeError: Se ``dna`` não for uma string.
        ValueError: Se ``dna`` for inválido ou ``fase`` não estiver em 0-2.

    Example:
        >>> traduzir("ATGGCCTAA")
        'MA_'
        >>> traduzir("ATGGCCTAAGGG", parar_no_stop=True)
        'MA'
    """
    aminoacidos = []
    for codao in dividir_codoes(dna, fase):
        aminoacido = CODIGO_GENETICO[codao]
        if parar_no_stop and aminoacido == CODAO_STOP:
            break
        aminoacidos.append(aminoacido)
    return "".join(aminoacidos)


def traduzir_seis_grelhas(dna: str) -> Dict[str, str]:
    """Traduz as seis grelhas de leitura (3 diretas e 3 reversas).

    Args:
        dna (str): Sequência de DNA.

    Returns:
        Dict[str, str]: Dicionário com chaves ``"+1"``, ``"+2"``, ``"+3"``,
        ``"-1"``, ``"-2"`` e ``"-3"``.

    Raises:
        TypeError: Se ``dna`` não for uma string.
        ValueError: Se ``dna`` contiver símbolos que não sejam A, C, G, T.

    Example:
        >>> traduzir_seis_grelhas("ATGAAATAG")["+1"]
        'MK_'
    """
    direta = _exigir_alfabeto(dna, ALFABETO_DNA, "DNA")
    cadeias = {"+": direta, "-": complemento_reverso(direta)}
    return {
        f"{sinal}{fase + 1}": traduzir(cadeia, fase)
        for sinal, cadeia in cadeias.items()
        for fase in range(3)
    }


def encontrar_proteinas(dna: str, comprimento_minimo: int = 1) -> List[str]:
    """Encontra as proteínas (ORFs M...stop) nas seis grelhas de leitura.

    Em cada grelha, uma proteína começa no primeiro ``M`` a seguir a uma
    paragem (ou ao início) e termina no codão de paragem seguinte. ORFs sem
    codão de paragem são descartadas. Resultados repetidos são eliminados.

    Args:
        dna (str): Sequência de DNA.
        comprimento_minimo (int): Tamanho mínimo da proteína em aminoácidos.
            Default: 1.

    Returns:
        List[str]: Proteínas ordenadas por comprimento decrescente e, em
        caso de empate, por ordem alfabética.

    Raises:
        TypeError: Se ``dna`` não for uma string.
        ValueError: Se ``dna`` for inválido ou ``comprimento_minimo < 1``.

    Example:
        >>> encontrar_proteinas("ATGAAATAG")
        ['MK']
    """
    if comprimento_minimo < 1:
        raise ValueError("O comprimento mínimo deve ser pelo menos 1.")
    proteinas = set()
    for aminoacidos in traduzir_seis_grelhas(dna).values():
        proteinas.update(_RE_PROTEINA.findall(aminoacidos))
    selecionadas = [p for p in proteinas if len(p) >= comprimento_minimo]
    return sorted(selecionadas, key=lambda p: (-len(p), p))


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
