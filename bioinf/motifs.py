"""Motivos e padrões em sequências biológicas.

O módulo reúne quatro grupos de funcionalidades:

* **Procura de padrões** com ambiguidades IUPAC de DNA
  (:func:`iupac2re`, :func:`procurar_padrao`, :func:`procurar_regex`).
* **Padrões PROSITE** convertidos em expressões regulares
  (:func:`PROSITE2re`).
* **Enzimas de restrição**: expressão regular, posições de corte e
  fragmentação (:func:`enzyme2re`, :func:`posicoes_corte`,
  :func:`fragmentar`).
* **Modelos probabilísticos** de motivos (:class:`PWM`, :class:`PSSM`), com
  as funções :func:`pwm`, :func:`prob_seq` e :func:`seq_mais_provavel` ao
  estilo das aulas.

Convenções:

* As sequências e os padrões IUPAC/PROSITE são convertidos para maiúsculas;
  as expressões regulares de :func:`procurar_regex` **não** são alteradas.
* As posições são índices a partir de 0.
* Por omissão, as ocorrências podem **sobrepor-se** (como em
  ``(?=(padrao))``), por exemplo ``AA`` ocorre duas vezes em ``AAA``.
* Os sítios de restrição só consideram cortes **dentro** do sítio e na cadeia
  de cima; um corte nas extremidades da sequência não gera fragmentos.
* O fundo (*background*) do :class:`PSSM` é uniforme, ``1 / len(alfabeto)``,
  como nas aulas.
"""

import math
import re
from typing import Dict, List, Optional, Sequence, Tuple

from bioinf.sequencias import validar_dna

#: Códigos IUPAC de DNA e as bases que cada um representa.
IUPAC_DNA: Dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

#: Os 20 aminoácidos canónicos, em código de uma letra.
AMINOACIDOS: str = "ACDEFGHIKLMNPQRSTVWY"

ENZIMAS: Dict[str, str] = {
    "EcoRI": "G^AATTC", "BamHI": "G^GATCC", "HindIII": "A^AGCTT",
    "SmaI": "CCC^GGG", "NotI": "GC^GGCCGC", "XhoI": "C^TCGAG",
    "PstI": "CTGCA^G", "SalI": "G^TCGAC", "KpnI": "GGTAC^C",
    "SacI": "GAGCT^C", "EcoRV": "GAT^ATC", "HaeIII": "GG^CC",
    "AluI": "AG^CT", "TaqI": "T^CGA", "MspI": "C^CGG",
    "NcoI": "C^CATGG", "NdeI": "CA^TATG", "XbaI": "T^CTAGA",
    "SpeI": "A^CTAGT", "BglII": "A^GATCT", "ApaI": "GGGCC^C",
    "ClaI": "AT^CGAT", "HincII": "GTY^RAC", "MboI": "^GATC",
}

_ANCORAS = {"<": "^", ">": "$"}
_RE_ELEMENTO_PROSITE = re.compile(
    r"(?P<base>[A-Z]|\[[A-Z<>]+\]|\{[A-Z]+\})"
    r"(?:\((?P<minimo>\d+)(?:,(?P<maximo>\d+))?\))?"
)
_TOLERANCIA_RELATIVA = 1e-9

__all__ = [
    "IUPAC_DNA", "AMINOACIDOS",
    "ENZIMAS", "iupac2re", "procurar_regex", "procurar_padrao",
    "PROSITE2re", "enzyme2re", "posicao_corte", "posicoes_corte",
    "fragmentar", "PWM", "PSSM", "pwm", "prob_seq", "seq_mais_provavel",
]


# ---------------------------------------------------------------------------
# Auxiliares
# ---------------------------------------------------------------------------
def _exigir_texto(valor: object, nome: str) -> str:
    """Garante uma ``str`` e devolve-a tal como foi recebida."""
    if not isinstance(valor, str):
        raise TypeError(
            f"{nome} deve ser uma string, não {type(valor).__name__}."
        )
    return valor


def _como_texto(valor: object, nome: str) -> str:
    """Garante uma ``str`` e devolve-a em maiúsculas."""
    return _exigir_texto(valor, nome).upper()


def _texto_nao_vazio(valor: object, nome: str) -> str:
    """Como :func:`_como_texto`, mas rejeita a string vazia."""
    texto = _como_texto(valor, nome)
    if not texto:
        raise ValueError(f"{nome} não pode ser vazio.")
    return texto


def _compilar(regex: str) -> "re.Pattern[str]":
    """Compila uma expressão regular, convertendo erros em ``ValueError``."""
    try:
        return re.compile(regex)
    except re.error as erro:
        raise ValueError(f"Expressão regular inválida: {erro}.") from None


# ---------------------------------------------------------------------------
# Padrões com ambiguidades IUPAC
# ---------------------------------------------------------------------------
def iupac2re(padrao: str) -> str:
    """Converte um padrão de DNA com códigos IUPAC numa expressão regular.

    Args:
        padrao (str): Padrão com símbolos IUPAC (A, C, G, T, R, Y, S, W, K,
            M, B, D, H, V, N), em maiúsculas ou minúsculas.

    Returns:
        str: Expressão regular equivalente (``R`` vira ``[AG]``, etc.).

    Raises:
        TypeError: Se ``padrao`` não for uma string.
        ValueError: Se o padrão for vazio ou tiver símbolos não IUPAC.

    Example:
        >>> iupac2re("GTYRAC")
        'GT[CT][AG]AC'
    """
    texto = _texto_nao_vazio(padrao, "O padrão")
    invalidos = sorted(set(texto) - set(IUPAC_DNA))
    if invalidos:
        raise ValueError(
            f"Símbolos IUPAC inválidos: {', '.join(invalidos)}."
        )
    classes = (IUPAC_DNA[s] for s in texto)
    return "".join(b if len(b) == 1 else f"[{b}]" for b in classes)


def _ocorrencias_sobrepostas(
    er: "re.Pattern[str]", texto: str
) -> List[Tuple[int, str]]:
    """Todas as ocorrências de ``er`` em ``texto``, mesmo sobrepostas.

    Continua a procura uma posição depois do início de cada ocorrência.
    Como a expressão não é embrulhada noutra, preservam-se as suas flags
    (por exemplo ``(?i)``) e âncoras.
    """
    ocorrencias: List[Tuple[int, str]] = []
    posicao = 0
    while posicao <= len(texto):
        encontrada = er.search(texto, posicao)
        if encontrada is None:
            break
        ocorrencias.append((encontrada.start(), encontrada.group()))
        posicao = encontrada.start() + 1
    return ocorrencias


def procurar_regex(
    seq: str, regex: str, sobrepostas: bool = True
) -> List[Tuple[int, str]]:
    """Procura todas as ocorrências de uma expressão regular numa sequência.

    A sequência é convertida para maiúsculas, mas a expressão regular é
    usada **tal como foi escrita**: escapes como ``\\d`` ou ``\\b`` e flags
    como ``(?i)`` mantêm o seu significado. Como a sequência fica em
    maiúsculas, escreva a expressão em maiúsculas ou use ``(?i)``.

    Args:
        seq (str): Sequência onde procurar (convertida para maiúsculas).
        regex (str): Expressão regular (não é alterada).
        sobrepostas (bool): Se ``True``, devolve também ocorrências que se
            sobrepõem. Default: ``True``.

    Returns:
        List[Tuple[int, str]]: Pares ``(posição inicial, texto encontrado)``,
        por ordem crescente. Lista vazia se não houver ocorrências.

    Raises:
        TypeError: Se ``seq`` ou ``regex`` não forem strings.
        ValueError: Se ``regex`` for vazia ou inválida.

    Example:
        >>> procurar_regex("AAA", "AA")
        [(0, 'AA'), (1, 'AA')]
        >>> procurar_regex("AAA", "AA", sobrepostas=False)
        [(0, 'AA')]
        >>> procurar_regex("AT GC", r"\\s")
        [(2, ' ')]
        >>> procurar_regex("atg", "(?i)atg")
        [(0, 'ATG')]
    """
    texto = _como_texto(seq, "A sequência")
    expressao = _exigir_texto(regex, "A expressão regular")
    if not expressao:
        raise ValueError("A expressão regular não pode ser vazia.")
    er = _compilar(expressao)
    if sobrepostas:
        return _ocorrencias_sobrepostas(er, texto)
    return [(m.start(), m.group()) for m in er.finditer(texto)]


def procurar_padrao(
    seq: str, padrao: str, sobrepostas: bool = True
) -> List[Tuple[int, str]]:
    """Procura um padrão de DNA com ambiguidades IUPAC numa sequência.

    Args:
        seq (str): Sequência de DNA.
        padrao (str): Padrão com símbolos IUPAC (ver :func:`iupac2re`).
        sobrepostas (bool): Se ``True``, aceita ocorrências sobrepostas.
            Default: ``True``.

    Returns:
        List[Tuple[int, str]]: Pares ``(posição inicial, texto encontrado)``.

    Raises:
        TypeError: Se ``seq`` ou ``padrao`` não forem strings.
        ValueError: Se o padrão for vazio ou tiver símbolos não IUPAC.

    Example:
        >>> procurar_padrao("AATTGATT", "RATT")
        [(0, 'AATT'), (4, 'GATT')]
    """
    return procurar_regex(seq, iupac2re(padrao), sobrepostas)


# ---------------------------------------------------------------------------
# PROSITE -> expressão regular
# ---------------------------------------------------------------------------
def _validar_aminoacidos(letras: str, elemento: str) -> str:
    """Exige letras de aminoácidos (não vazias) num elemento PROSITE."""
    invalidas = sorted(set(letras) - set(AMINOACIDOS))
    if not letras or invalidas:
        raise ValueError(f"Aminoácidos inválidos em {elemento!r}.")
    return letras


def _classe2re(conteudo: str, elemento: str) -> str:
    """Converte o interior de ``[...]``; ``<`` e ``>`` viram ``^`` e ``$``."""
    ancoras = [_ANCORAS[c] for c in "<>" if c in conteudo]
    letras = conteudo.replace("<", "").replace(">", "")
    classe = f"[{_validar_aminoacidos(letras, elemento)}]"
    return f"(?:{'|'.join([classe] + ancoras)})" if ancoras else classe


def _base2re(base: str, elemento: str) -> str:
    """Converte a parte base de um elemento PROSITE."""
    if base == "X":
        return "."
    if base[0] == "[":
        return _classe2re(base[1:-1], elemento)
    if base[0] == "{":
        return f"[^{_validar_aminoacidos(base[1:-1], elemento)}]"
    return _validar_aminoacidos(base, elemento)


def _repeticao2re(minimo: Optional[str], maximo: Optional[str]) -> str:
    """Converte ``(n)`` ou ``(n,m)`` no quantificador ``{n}`` ou ``{n,m}``."""
    if minimo is None:
        return ""
    if maximo is None:
        return f"{{{int(minimo)}}}"
    if int(maximo) < int(minimo) or int(maximo) < 1:
        raise ValueError(f"Intervalo inválido ({minimo},{maximo}).")
    return f"{{{int(minimo)},{int(maximo)}}}"


def _elemento2re(elemento: str) -> str:
    """Converte um elemento PROSITE (ex.: ``x(2,4)``, ``[ST]``, ``{P}``)."""
    partes = _RE_ELEMENTO_PROSITE.fullmatch(elemento)
    if partes is None:
        raise ValueError(f"Elemento PROSITE inválido: {elemento!r}.")
    base = _base2re(partes["base"], elemento)
    return base + _repeticao2re(partes["minimo"], partes["maximo"])


def _separar_ancoras(texto: str) -> Tuple[bool, str, bool]:
    """Separa as âncoras ``<`` (início) e ``>`` (fim) do corpo do padrão."""
    inicio = texto.startswith("<")
    corpo = texto[1:] if inicio else texto
    fim = corpo.endswith(">")
    return inicio, corpo[:-1] if fim else corpo, fim


def PROSITE2re(padrao: str) -> str:  # noqa: N802 (nome em maiúsculas)
    """Converte um padrão PROSITE numa expressão regular.

    Regras: ``x`` é qualquer aminoácido (``.``); ``[ST]`` é um de vários;
    ``{P}`` é qualquer exceto os listados (``[^P]``); ``(n)`` e ``(n,m)``
    são repetições; ``<`` e ``>`` são as âncoras N- e C-terminal (``^`` e
    ``$``), e ``[G>]`` significa «G ou fim da sequência». O ponto final do
    padrão é opcional.

    Args:
        padrao (str): Padrão PROSITE, com elementos separados por ``-``.

    Returns:
        str: Expressão regular (em maiúsculas).

    Raises:
        TypeError: Se ``padrao`` não for uma string.
        ValueError: Se o padrão for vazio ou tiver elementos, aminoácidos ou
            repetições inválidos.

    Example:
        >>> PROSITE2re("N-{P}-[ST]-{P}.")
        'N[^P][ST][^P]'
        >>> PROSITE2re("<M-x(2,3)-[LI]>")
        '^M.{2,3}[LI]$'
    """
    texto = _texto_nao_vazio(padrao, "O padrão PROSITE").strip()
    if texto.endswith("."):
        texto = texto[:-1]
    inicio, texto, fim = _separar_ancoras(texto)
    if not texto:
        raise ValueError("O padrão PROSITE não tem elementos.")
    corpo = "".join(_elemento2re(e) for e in texto.split("-"))
    return ("^" if inicio else "") + corpo + ("$" if fim else "")


# ---------------------------------------------------------------------------
# Enzimas de restrição
# ---------------------------------------------------------------------------
def _separar_corte(site: str) -> Tuple[str, int]:
    """Separa o sítio do marcador ``^``; o deslocamento é -1 se não houver."""
    texto = _texto_nao_vazio(site, "O sítio de restrição")
    if texto.count("^") > 1:
        raise ValueError("O sítio de restrição só pode ter um '^'.")
    return texto.replace("^", ""), texto.find("^")


def enzyme2re(site: str) -> str:
    """Converte o sítio de uma enzima de restrição numa expressão regular.

    O marcador de corte ``^`` é removido e os códigos IUPAC são expandidos.

    Args:
        site (str): Sítio com ``^`` opcional, por exemplo ``"G^AATTC"``.

    Returns:
        str: Expressão regular do sítio de reconhecimento.

    Raises:
        TypeError: Se ``site`` não for uma string.
        ValueError: Se for vazio, tiver mais de um ``^`` ou símbolos não
            IUPAC.

    Example:
        >>> enzyme2re("G^AATTC")
        'GAATTC'
        >>> enzyme2re("GTY^RAC")
        'GT[CT][AG]AC'
    """
    return iupac2re(_separar_corte(site)[0])


def posicao_corte(site: str) -> int:
    """Devolve o deslocamento do corte dentro do sítio de reconhecimento.

    Args:
        site (str): Sítio com exatamente um ``^``.

    Returns:
        int: Número de bases antes do ``^`` (0 a ``len(sítio)``).

    Raises:
        TypeError: Se ``site`` não for uma string.
        ValueError: Se não tiver exatamente um ``^`` ou for inválido.

    Example:
        >>> posicao_corte("G^AATTC")
        1
        >>> posicao_corte("CTGCA^G")
        5
    """
    padrao, deslocamento = _separar_corte(site)
    iupac2re(padrao)
    if deslocamento < 0:
        raise ValueError("O sítio de restrição não indica o corte com '^'.")
    return deslocamento


def _como_dna(seq: object) -> str:
    """Garante DNA válido (A, C, G, T) e devolve-o em maiúsculas."""
    texto = _como_texto(seq, "A sequência")
    if not validar_dna(texto):
        raise ValueError("A sequência não é DNA válido (A, C, G, T).")
    return texto


def posicoes_corte(seq: str, site: str) -> List[int]:
    """Calcula as posições de corte de uma enzima numa sequência de DNA.

    Uma posição ``p`` significa que o corte ocorre entre ``seq[p - 1]`` e
    ``seq[p]``. Consideram-se sítios sobrepostos. Cortes nas extremidades
    (``p == 0`` ou ``p == len(seq)``) são ignorados, pois não separam
    nenhum fragmento.

    Args:
        seq (str): Sequência de DNA.
        site (str): Sítio com exatamente um ``^`` (ver :data:`ENZIMAS`).

    Returns:
        List[int]: Posições de corte, ordenadas e sem repetições.

    Raises:
        TypeError: Se ``seq`` ou ``site`` não forem strings.
        ValueError: Se ``seq`` não for DNA, ou o sítio for inválido ou sem
            ``^``.

    Example:
        >>> posicoes_corte("AAGAATTCAAGAATTCTT", "G^AATTC")
        [3, 11]
    """
    deslocamento = posicao_corte(site)
    texto = _como_dna(seq)
    ocorrencias = procurar_regex(texto, enzyme2re(site))
    cortes = {inicio + deslocamento for inicio, _ in ocorrencias}
    return sorted(c for c in cortes if 0 < c < len(texto))


def fragmentar(seq: str, site: str) -> List[str]:
    """Fragmenta uma sequência de DNA nos cortes de uma enzima.

    Args:
        seq (str): Sequência de DNA (não vazia).
        site (str): Sítio com exatamente um ``^`` (ver :data:`ENZIMAS`).

    Returns:
        List[str]: Fragmentos pela ordem original; a sua concatenação
        reproduz a sequência. Sem cortes, devolve ``[seq]``.

    Raises:
        TypeError: Se ``seq`` ou ``site`` não forem strings.
        ValueError: Se ``seq`` for vazia ou não for DNA, ou o sítio for
            inválido ou sem ``^``.

    Example:
        >>> fragmentar("AAGAATTCAAGAATTCTT", "G^AATTC")
        ['AAG', 'AATTCAAG', 'AATTCTT']
    """
    texto = _como_dna(seq)
    if not texto:
        raise ValueError("A sequência não pode ser vazia.")
    limites = [0] + posicoes_corte(texto, site) + [len(texto)]
    return [texto[a:b] for a, b in zip(limites, limites[1:])]


# ---------------------------------------------------------------------------
# PWM e PSSM
# ---------------------------------------------------------------------------
def _validar_alfabeto(alfabeto: object) -> str:
    """Exige um alfabeto não vazio e sem símbolos repetidos."""
    texto = _texto_nao_vazio(alfabeto, "O alfabeto")
    if len(set(texto)) != len(texto):
        raise ValueError("O alfabeto não pode ter símbolos repetidos.")
    return texto


def _validar_pseudocount(pseudocount: object) -> float:
    """Exige um número finito e não negativo (``bool`` não é aceite)."""
    if isinstance(pseudocount, bool) or not isinstance(
        pseudocount, (int, float)
    ):
        raise TypeError("A pseudocontagem deve ser um número.")
    if not math.isfinite(pseudocount) or pseudocount < 0:
        raise ValueError("A pseudocontagem deve ser finita e não negativa.")
    return pseudocount


def _validar_motivos(seqs: object, alfabeto: str) -> List[str]:
    """Valida as sequências do motivo: mesmo tamanho e símbolos do alfabeto."""
    if not isinstance(seqs, (list, tuple)):
        raise TypeError("seqs deve ser uma lista ou tuplo de strings.")
    if not seqs:
        raise ValueError("seqs não pode ser vazia.")
    motivos = [_texto_nao_vazio(s, f"seqs[{i}]") for i, s in enumerate(seqs)]
    if len({len(m) for m in motivos}) != 1:
        raise ValueError("Todas as sequências devem ter o mesmo tamanho.")
    for i, motivo in enumerate(motivos):
        _validar_simbolos(motivo, alfabeto, f"seqs[{i}]")
    return motivos


def _validar_simbolos(seq: str, alfabeto: str, nome: str) -> None:
    """Exige que todos os símbolos de ``seq`` pertençam ao alfabeto."""
    invalidos = sorted(set(seq) - set(alfabeto))
    if invalidos:
        raise ValueError(
            f"{nome} tem símbolos fora do alfabeto: {', '.join(invalidos)}."
        )


def _frequencias(
    coluna: Tuple[str, ...], alfabeto: str, pseudocount: float
) -> Dict[str, float]:
    """Probabilidades de cada símbolo numa coluna, com pseudocontagem."""
    total = len(coluna) + len(alfabeto) * pseudocount
    return {b: (coluna.count(b) + pseudocount) / total for b in alfabeto}


class PWM:
    """Matriz de pesos de posição (*Position Weight Matrix*).

    Cada coluna guarda a probabilidade de cada símbolo, calculada como
    ``(contagem + pseudocontagem) / (n + len(alfabeto) * pseudocontagem)``.

    Attributes:
        seqs (List[str]): Sequências do motivo, em maiúsculas.
        pseudocount (float): Pseudocontagem usada.
        alfabeto (str): Símbolos possíveis.
        pwm (List[Dict[str, float]]): Uma probabilidade por símbolo e por
            coluna.

    Args:
        seqs (Sequence[str]): Sequências alinhadas do motivo, todas com o
            mesmo tamanho.
        pseudocount (float): Pseudocontagem (finita, >= 0). Default: 1.
        alfabeto (str): Símbolos possíveis. Default: ``"ACGT"``.

    Raises:
        TypeError: Se ``seqs`` não for lista/tuplo de strings ou a
            pseudocontagem não for um número.
        ValueError: Se ``seqs`` for vazia, tiver tamanhos diferentes ou
            símbolos fora do alfabeto, se o alfabeto for vazio ou repetir
            símbolos, ou se a pseudocontagem for negativa ou não finita.

    Example:
        >>> p = PWM(["ACGT", "ACCG", "ACCT", "ACGT", "CGAT"])
        >>> len(p)
        4
        >>> round(p.prob_seq("ACGT"), 6)
        0.057156
    """

    _TOLERANCIA_ABSOLUTA = 0.0

    def __init__(
        self,
        seqs: Sequence[str],
        pseudocount: float = 1,
        alfabeto: str = "ACGT",
    ):
        self.alfabeto = _validar_alfabeto(alfabeto)
        self.pseudocount = _validar_pseudocount(pseudocount)
        self.seqs = _validar_motivos(seqs, self.alfabeto)
        self.pwm = [
            _frequencias(coluna, self.alfabeto, self.pseudocount)
            for coluna in zip(*self.seqs)
        ]

    def __len__(self) -> int:
        """Tamanho do motivo (número de colunas)."""
        return len(self.pwm)

    def __repr__(self) -> str:
        """Representação: a matriz de probabilidades."""
        return str(self.pwm)

    def _preparar(self, seq: object, minimo: int, exato: bool) -> str:
        """Valida uma sequência a avaliar e devolve-a em maiúsculas."""
        texto = _texto_nao_vazio(seq, "A sequência")
        _validar_simbolos(texto, self.alfabeto, "A sequência")
        if exato and len(texto) != len(self):
            raise ValueError(
                f"A sequência tem {len(texto)} símbolos; o motivo tem "
                f"{len(self)}."
            )
        if len(texto) < minimo:
            raise ValueError(
                f"A sequência tem {len(texto)} símbolos, menos do que o "
                f"motivo ({minimo})."
            )
        return texto

    def prob_seq(self, seq: str) -> float:
        """Probabilidade de uma sequência segundo o motivo.

        Args:
            seq (str): Sequência com o mesmo tamanho que o motivo.

        Returns:
            float: Produto das probabilidades de cada posição.

        Raises:
            TypeError: Se ``seq`` não for uma string.
            ValueError: Se ``seq`` for vazia, tiver tamanho diferente do
                motivo ou símbolos fora do alfabeto.

        Example:
            >>> p = PWM(["AC", "AG"])
            >>> round(p.prob_seq("AC"), 4)
            0.1667
        """
        texto = self._preparar(seq, len(self), True)
        return math.prod(col[s] for s, col in zip(texto, self.pwm))

    def _valor(self, subsequencia: str) -> float:
        """Valor usado para ordenar subsequências (aqui, a probabilidade)."""
        return self.prob_seq(subsequencia)

    def posicoes_mais_provaveis(self, seq: str) -> List[int]:
        """Posições das subsequências de maior valor numa sequência.

        As subsequências têm o tamanho do motivo. Valores iguais, na
        prática, comparam-se com :func:`math.isclose`, para que erros de
        arredondamento não separem empates verdadeiros.

        Args:
            seq (str): Sequência com pelo menos o tamanho do motivo.

        Returns:
            List[int]: Posições iniciais (a partir de 0), por ordem.

        Raises:
            TypeError: Se ``seq`` não for uma string.
            ValueError: Se ``seq`` for mais curta do que o motivo, vazia ou
                tiver símbolos fora do alfabeto.

        Example:
            >>> p = PWM(["AC", "AC", "GC"])
            >>> p.posicoes_mais_provaveis("TTACGC")
            [2]
        """
        texto = self._preparar(seq, len(self), False)
        tamanho = len(self)
        valores = [
            self._valor(texto[i:i + tamanho])
            for i in range(len(texto) - tamanho + 1)
        ]
        melhor = max(valores)
        return [
            i for i, v in enumerate(valores)
            if math.isclose(v, melhor, rel_tol=_TOLERANCIA_RELATIVA,
                            abs_tol=self._TOLERANCIA_ABSOLUTA)
        ]

    def seq_mais_provavel(self, seq: str) -> List[str]:
        """Subsequências mais prováveis de uma sequência.

        Devolve todas as que empatam no valor máximo (como nas aulas), pela
        ordem em que aparecem, incluindo repetições em posições diferentes.

        Args:
            seq (str): Sequência com pelo menos o tamanho do motivo.

        Returns:
            List[str]: Subsequências de maior probabilidade.

        Raises:
            TypeError: Se ``seq`` não for uma string.
            ValueError: Se ``seq`` for mais curta do que o motivo, vazia ou
                tiver símbolos fora do alfabeto.

        Example:
            >>> p = PWM(["ACGT", "ACCG", "ACCT", "ACGT", "CGAT"])
            >>> p.seq_mais_provavel("ACATACAGTACA")
            ['ACAT']
        """
        texto = _como_texto(seq, "A sequência")
        tamanho = len(self)
        posicoes = self.posicoes_mais_provaveis(texto)
        return [texto[i:i + tamanho] for i in posicoes]


class PSSM(PWM):
    """Matriz de pontuação de posição (*Position-Specific Scoring Matrix*).

    Cada entrada é o logaritmo de razão de probabilidades
    ``log2(p / fundo)``, com fundo uniforme ``1 / len(alfabeto)``.

    A pseudocontagem e o alfabeto são **herdados** quando a origem é um
    :class:`PWM`, a menos que se indiquem explicitamente.

    Attributes:
        pssm (List[Dict[str, float]]): Pontuação por símbolo e por coluna.
        pwm (List[Dict[str, float]]): Probabilidades (herdado de
            :class:`PWM`).

    Args:
        origem (Union[PWM, Sequence[str]]): Um :class:`PWM` ou as
            sequências do motivo.
        pseudocount (Optional[float]): Pseudocontagem (> 0). Se ``None``,
            herda a do :class:`PWM` ou usa 1.
        alfabeto (Optional[str]): Símbolos possíveis. Se ``None``, herda o
            do :class:`PWM` ou usa ``"ACGT"``.

    Raises:
        TypeError: Se a origem ou a pseudocontagem tiverem tipo inválido.
        ValueError: Se a pseudocontagem for zero ou negativa (o logaritmo
            de probabilidades nulas não existe), ou por qualquer razão
            descrita em :class:`PWM`.

    Example:
        >>> p = PWM(["AT", "AT", "AC"], pseudocount=0.5)
        >>> PSSM(p).pseudocount
        0.5
        >>> round(PSSM(p).score_seq("AT"), 4)
        2.4854
    """

    _TOLERANCIA_ABSOLUTA = 1e-12

    def __init__(
        self,
        origem,
        pseudocount: Optional[float] = None,
        alfabeto: Optional[str] = None,
    ):
        seqs, pseudocount, alfabeto = self._resolver_origem(
            origem, pseudocount, alfabeto
        )
        if _validar_pseudocount(pseudocount) == 0:
            raise ValueError("A pseudocontagem de uma PSSM deve ser positiva.")
        super().__init__(seqs, pseudocount, alfabeto)
        fundo = 1 / len(self.alfabeto)
        self.pssm = [
            {b: math.log2(p / fundo) for b, p in coluna.items()}
            for coluna in self.pwm
        ]

    @staticmethod
    def _resolver_origem(origem, pseudocount, alfabeto):
        """Obtém sequências, pseudocontagem e alfabeto (herdados do PWM)."""
        if isinstance(origem, PWM):
            pseudocount = (
                origem.pseudocount if pseudocount is None else pseudocount
            )
            alfabeto = origem.alfabeto if alfabeto is None else alfabeto
            return origem.seqs, pseudocount, alfabeto
        pseudocount = 1 if pseudocount is None else pseudocount
        return origem, pseudocount, "ACGT" if alfabeto is None else alfabeto

    def __repr__(self) -> str:
        """Representação: a matriz de pontuações."""
        return str(self.pssm)

    def score_seq(self, seq: str) -> float:
        """Pontuação de uma sequência (soma das pontuações por posição).

        Args:
            seq (str): Sequência com o mesmo tamanho que o motivo.

        Returns:
            float: Pontuação log-odds em bits.

        Raises:
            TypeError: Se ``seq`` não for uma string.
            ValueError: Se ``seq`` for vazia, tiver tamanho diferente do
                motivo ou símbolos fora do alfabeto.

        Example:
            >>> p = PSSM(["ATTG", "ATCG", "ATTC", "ACTC"])
            >>> round(p.score_seq("ATTG"), 4)
            3.9069
        """
        texto = self._preparar(seq, len(self), True)
        return sum(col[s] for s, col in zip(texto, self.pssm))

    def _valor(self, subsequencia: str) -> float:
        """Valor usado para ordenar subsequências (aqui, a pontuação)."""
        return self.score_seq(subsequencia)


# ---------------------------------------------------------------------------
# Funções ao estilo das aulas (envolvem as classes PWM e PSSM)
# ---------------------------------------------------------------------------
def _exigir_perfil(perfil: object) -> PWM:
    """Exige um :class:`PWM` (ou :class:`PSSM`) e devolve-o."""
    if not isinstance(perfil, PWM):
        raise TypeError(
            f"pwm deve ser um PWM ou PSSM, não {type(perfil).__name__}."
        )
    return perfil


def pwm(
    seqs: Sequence[str], pseudocount: float = 1, alfabeto: str = "ACGT"
) -> PWM:
    """Constrói um :class:`PWM` (função ao estilo das aulas).

    Equivale a ``PWM(seqs, pseudocount, alfabeto)``.

    Args:
        seqs (Sequence[str]): Sequências alinhadas do motivo, todas com o
            mesmo tamanho.
        pseudocount (float): Pseudocontagem (>= 0). Default: 1.
        alfabeto (str): Símbolos possíveis. Default: ``"ACGT"``.

    Returns:
        PWM: Matriz de pesos de posição.

    Raises:
        TypeError: Se ``seqs`` não for lista/tuplo de strings ou a
            pseudocontagem não for um número.
        ValueError: Ver :class:`PWM`.

    Example:
        >>> P = pwm(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
        >>> round(P.pwm[0]["A"], 2)
        0.75
    """
    return PWM(seqs, pseudocount, alfabeto)


def prob_seq(seq: str, pwm: PWM) -> float:
    """Probabilidade de uma sequência ser gerada por um perfil.

    Equivale a ``pwm.prob_seq(seq)``; o parâmetro chama-se ``pwm`` como
    nas aulas (``prob_seq("ATTG", pwm=P)``).

    Args:
        seq (str): Sequência com o mesmo tamanho que o motivo.
        pwm (PWM): Perfil (um :class:`PWM` ou um :class:`PSSM`).

    Returns:
        float: Produto das probabilidades de cada posição.

    Raises:
        TypeError: Se ``seq`` não for uma string ou ``pwm`` não for um
            perfil.
        ValueError: Se ``seq`` for vazia, tiver tamanho diferente do motivo
            ou símbolos fora do alfabeto.

    Example:
        >>> P = pwm(["AC", "AG"])
        >>> round(prob_seq("AC", pwm=P), 4)
        0.1667
    """
    return _exigir_perfil(pwm).prob_seq(seq)


def seq_mais_provavel(seq: str, pwm: PWM) -> List[str]:
    """Subsequências mais prováveis de uma sequência segundo um perfil.

    Equivale a ``pwm.seq_mais_provavel(seq)``; devolve todas as que
    empatam no valor máximo (num :class:`PSSM`, a pontuação).

    Args:
        seq (str): Sequência com pelo menos o tamanho do motivo.
        pwm (PWM): Perfil (um :class:`PWM` ou um :class:`PSSM`).

    Returns:
        List[str]: Subsequências de maior valor, pela ordem de aparição.

    Raises:
        TypeError: Se ``seq`` não for uma string ou ``pwm`` não for um
            perfil.
        ValueError: Se ``seq`` for mais curta do que o motivo, vazia ou
            tiver símbolos fora do alfabeto.

    Example:
        >>> P = pwm(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
        >>> seq_mais_provavel("ACCGTGA", pwm=P)
        ['ACCG']
    """
    return _exigir_perfil(pwm).seq_mais_provavel(seq)
