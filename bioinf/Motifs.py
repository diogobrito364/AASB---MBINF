from math import log2
import re

# Tabela de códigos de ambiguidade IUB para DNA
CODIGOS_IUB = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[GA]",
    "Y": "[CT]",
    "M": "[AC]",
    "K": "[GT]",
    "S": "[GC]",
    "W": "[AT]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}


def iub_para_regex(padrao):
    """
    Converte um padrão de DNA com códigos IUB para expressão regular.

    Args:
        padrao (str): Padrão de DNA (ex: 'ARY').

    Returns:
        str: Expressão regular equivalente.

    Raises:
        ValueError: Se o padrão estiver vazio ou contiver bases inválidas.

    Example:
        >>> iub_para_regex("ARY")
        'A[GA][CT]'
    """
    if not padrao:
        raise ValueError("O padrão não pode estar vazio.")
    try:
        return "".join(CODIGOS_IUB[base] for base in padrao.upper())
    except KeyError as erro:
        raise ValueError(f"Base inválida no padrão: {erro}") from erro


def procurar_padrao(seq, padrao):
    """
    Procura um padrão de DNA numa sequência (incluindo sobreposições).

    Args:
        seq (str): Sequência de DNA onde pesquisar.
        padrao (str): Padrão a procurar (ex: 'WTT' ou 'ATG').

    Returns:
        list[tuple[int, str]]: Lista de tuplos (posição_inicial, substring),
            com índices baseados em 0.

    Raises:
        ValueError: Se a sequência ou o padrão forem vazios ou inválidos.

    Example:
        >>> procurar_padrao("AATTTAGTTGAC", "WTT")
        [(1, 'ATT'), (2, 'TTT')]
    """
    if not seq or not padrao:
        raise ValueError("A sequência e o padrão não podem estar vazios.")

    regex = iub_para_regex(padrao)
    padrao_sobreposto = f"(?=({regex}))"

    return [
        (m.start(), m.group(1))
        for m in re.finditer(padrao_sobreposto, seq.upper())
    ]


def prosite_para_regex(padrao):
    """Converte um padrão determinístico PROSITE numa expressão regular.

    Args:
        padrao (str): Padrão PROSITE (ex: '[AC]-x-V-x(4)-{ED}').

    Returns:
        str: Expressão regular equivalente.

    Raises:
        ValueError: Se o padrão PROSITE estiver vazio.

    Example:
        >>> prosite_para_regex("[AC]-x-V-x(4)-{ED}")
        '[AC].V.{4}[^ED]'
    """
    if not padrao or not padrao.strip():
        raise ValueError("O padrão PROSITE não pode estar vazio.")

    regex = padrao.replace("-", "").replace(" ", "")
    regex = regex.replace("<", "^").replace(">", "$")
    regex = regex.replace("x", ".").replace("X", ".")
    regex = regex.replace("{", "[^").replace("}", "]")
    regex = regex.replace("(", "{").replace(")", "}")
    return regex


def procurar_prosite(seq, padrao):
    """Procura ocorrências de um padrão PROSITE numa sequência proteica.

    Args:
        seq (str): Sequência de aminoácidos onde pesquisar.
        padrao (str): Padrão no formato PROSITE.

    Returns:
        list[tuple[int, str]]: Lista de tuplos (posição_inicial, substring),
            com índices baseados em 0.

    Raises:
        ValueError: Se a sequência ou o padrão forem vazios ou inválidos.

    Example:
        >>> procurar_prosite("MAVVVVTED", "[AC]-x-V-x(2)-{ED}")
        [(1, 'AVVVVT')]
    """
    if not seq or not padrao:
        raise ValueError("A sequência e o padrão não podem estar vazios.")

    regex = prosite_para_regex(padrao)

    try:
        padrao_compilado = re.compile(f"(?=({regex}))")
    except re.error as erro:
        raise ValueError(f"Padrão PROSITE inválido: {padrao}") from erro

    return [
        (m.start(), m.group(1))
        for m in padrao_compilado.finditer(seq.upper())
    ]


def enzima_para_regex(enzima):
    """Converte o padrão de uma enzima de restrição para regex e índice de corte.

    Args:
        enzima (str): Padrão da enzima com '^' a indicar o corte (ex: 'G^AMTV').

    Returns:
        tuple[str, int]: Expressão regular e deslocamento do corte.

    Raises:
        ValueError: Se o padrão estiver vazio ou não contiver exatamente um '^'.

    Example:
        >>> enzima_para_regex("G^AMTV")
        ('GA[AC]T[ACG]', 1)
    """
    if not enzima or enzima.count("^") != 1:
        raise ValueError("O padrão da enzima deve conter exatamente um '^'.")

    pos_corte = enzima.index("^")
    padrao_limpo = enzima.replace("^", "")
    regex = iub_para_regex(padrao_limpo)
    return regex, pos_corte


def posicoes_corte(seq, enzima):
    """Calcula os índices onde uma enzima de restrição corta uma sequência.

    Args:
        seq (str): Sequência de DNA a analisar.
        enzima (str): Padrão da enzima de restrição (ex: 'G^AMTV').

    Returns:
        list[int]: Lista ordenada com as posições exatas de corte.

    Raises:
        ValueError: Se a sequência ou a enzima forem vazias ou inválidas.

    Example:
        >>> posicoes_corte("TAAGACTGAAT", "G^AMTV")
        [4]
    """
    if not seq:
        raise ValueError("A sequência de DNA não pode estar vazia.")

    regex, deslocamento = enzima_para_regex(enzima)
    cortes = [
        m.start() + deslocamento
        for m in re.finditer(f"(?=({regex}))", seq.upper())
    ]
    return sorted(set(cortes))


def fragmentar_dna(seq, enzima):
    """Corta uma sequência de DNA nos locais de restrição e devolve os fragmentos.

    Args:
        seq (str): Sequência de DNA a fragmentar.
        enzima (str): Padrão da enzima de restrição (ex: 'G^AMTV').

    Returns:
        list[str]: Lista de fragmentos resultantes da digestão (em maiúsculas).

    Raises:
        ValueError: Se a sequência ou a enzima forem vazias ou inválidas.

    Example:
        >>> fragmentar_dna("TAAGACTGAAT", "G^AMTV")
        ['TAAG', 'ACTGAAT']
    """
    seq_upper = seq.upper()
    cortes = posicoes_corte(seq_upper, enzima)
    pontos = sorted(set([0] + cortes + [len(seq_upper)]))
    return [seq_upper[i:j] for i, j in zip(pontos, pontos[1:])]


class PWM:
    """
     Representa uma Position Weight Matrix (PWM) para perfis probabilísticos.

    Args:
        seqs (list[str]): Lista de sequências alinhadas do mesmo tamanho.
        pseudocount (float): Valor de pseudocontagem. Default: 1.
        alfabet (str): Carateres válidos do alfabeto. Default: "ACGT".

    Raises:
        ValueError: Se a lista estiver vazia, contiver strings vazias,
            tamanhos diferentes ou pseudocontagem negativa.

    Example:
        >>> p = PWM(["AA", "AA", "AA", "CT"], pseudocount=1)
        >>> p.prob_seq("AA")
        0.25
    """
    def __init__(self, seqs, pseudocount=1, alfabet="ACGT"):
        """Constrói uma PWM a partir de sequências alinhadas do mesmo tamanho."""
        if not seqs or not seqs[0] or len({len(s) for s in seqs}) != 1:
            raise ValueError(
                "As sequências devem ser não vazias e ter o mesmo tamanho."
            )
        if pseudocount < 0:
            raise ValueError("A pseudocontagem não pode ser negativa.")

        self.seqs = [s.upper() for s in seqs]
        self.pseudocount = pseudocount
        self.alfabet = alfabet.upper()
        n = len(self.seqs)
        b_len = len(self.alfabet)

        self.pwm = [
            {
                b: (col.count(b) + pseudocount) / (n + b_len * pseudocount)
                for b in self.alfabet
            }
            for col in zip(*self.seqs)
        ]

    def _validar_seq(self, seq, exato=True):
        """Valida o tamanho e os carateres de uma sequência face ao perfil."""
        seq = seq.upper()
        if exato and len(seq) != len(self.pwm):
            raise ValueError("A sequência tem de ter o mesmo tamanho do motif.")
        if not exato and len(seq) < len(self.pwm):
            raise ValueError("A sequência é mais curta do que o motif.")
        if any(base not in self.alfabet for base in seq):
            raise ValueError("A sequência contém carateres fora do alfabeto.")
        return seq

    def prob_seq(self, seq):
        """Calcula a probabilidade de uma sequência ser gerada pela PWM.

        Args:
            seq (str): Sequência com o mesmo comprimento do motif.

        Returns:
            float: Probabilidade calculada pelo produto das posições.

        Raises:
            ValueError: Se o tamanho ou o alfabeto da sequência forem inválidos.

        Example:
            >>> p = PWM(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
            >>> round(p.prob_seq("ATTG"), 4)
            0.1063
        """
        seq = self._validar_seq(seq, exato=True)
        prob = 1.0
        for base, col in zip(seq, self.pwm):
            prob *= col[base]
        return prob

    def seq_mais_provavel(self, seq):
        """Encontra a(s) subsequência(s) com maior probabilidade segundo a PWM.

        Args:
            seq (str): Sequência onde procurar o motif.

        Returns:
            list[str]: Lista com a(s) subsequência(s) mais provável(is).

        Raises:
            ValueError: Se a sequência for mais curta que o motif ou inválida.

        Example:
            >>> p = PWM(["ATTG", "ATCG", "ATTC", "ACTC"], pseudocount=0.5)
            >>> p.seq_mais_provavel("CAATTGTT")
            ['ATTG']
        """
        seq = self._validar_seq(seq, exato=False)
        sz = len(self.pwm)
        probs = [
            (seq[p : p + sz], self.prob_seq(seq[p : p + sz]))
            for p in range(len(seq) - sz + 1)
        ]
        best_prob = max(p for _, p in probs)
        return [s for s, p in probs if p == best_prob]


    def __repr__(self):
        return str(self.pwm)

class PSSM(PWM):
    """Representa uma Position Specific Scoring Matrix (PSSM) em log2-odds.

    Args:
        arg (list[str] | PWM): Lista de sequências alinhadas ou objeto PWM.
        pseudocount (float): Pseudocontagem (ignorada se arg for PWM).
            Default: 1.
        alfabet (str): Alfabeto (ignorado se arg for PWM). Default: "ACGT".

    Raises:
        ValueError: Se os argumentos para construir o perfil forem inválidos.

    Example:
        >>> pssm = PSSM(["AA", "AA", "AA", "CT"], pseudocount=1)
        >>> pssm.score_seq("AA")
        2.0
    """

    def __init__(self, arg, pseudocount=1, alfabet="ACGT"):
        """Constrói uma PSSM a partir de uma lista de sequências ou de uma PWM."""
        if isinstance(arg, PWM):
            super().__init__(arg.seqs, arg.pseudocount, arg.alfabet)
        else:
            super().__init__(arg, pseudocount, alfabet)

        bg = 1 / len(self.alfabet)
        self.pssm = [
            {b: log2(v / bg) if v > 0 else float("-inf") for b, v in col.items()}
            for col in self.pwm
        ]

    def score_seq(self, seq):
        """Calcula o score log-odds de uma sequência segundo a PSSM.

        Args:
            seq (str): Sequência com o mesmo comprimento do motif.

        Returns:
            float: Soma dos scores de cada posição.

        Raises:
            ValueError: Se o tamanho ou o alfabeto da sequência forem inválidos.

        Example:
            >>> pssm = PSSM(["AA", "AA", "AA", "CT"], pseudocount=1)
            >>> pssm.score_seq("CT")
            0.0
        """
        seq = self._validar_seq(seq, exato=True)
        return sum(col[base] for base, col in zip(seq, self.pssm))

    def seq_mais_provavel(self, seq):
        """Encontra a(s) subsequência(s) com maior score segundo a PSSM.

        Args:
            seq (str): Sequência onde procurar o motif.

        Returns:
            list[str]: Lista com a(s) subsequência(s) de score máximo.

        Raises:
            ValueError: Se a sequência for mais curta que o motif ou inválida.

        Example:
            >>> pssm = PSSM(["AA", "AA", "AA", "CT"], pseudocount=1)
            >>> pssm.seq_mais_provavel("GTAA")
            ['AA']
        """
        seq = self._validar_seq(seq, exato=False)
        sz = len(self.pssm)
        scores = [
            (seq[p : p + sz], self.score_seq(seq[p : p + sz]))
            for p in range(len(seq) - sz + 1)
        ]
        best_score = max(sc for _, sc in scores)
        return [s for s, sc in scores if sc == best_score]

    def __repr__(self):
        return str(self.pssm)
    