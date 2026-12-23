from __future__ import annotations
class BioSequence:
    """Classe base que representa uma sequência biológica genérica (DNA, RNA ou proteína).

    Attributes:
        VALID_ALPHABET (str): Carateres válidos permitidos para o tipo de sequência.
        SEQ_TYPE (str): Nome do tipo de sequência biológica.
        sequence (str): Sequência biológica validada em maiúsculas.
    """
    VALID_ALPHABET: str = ""
    SEQ_TYPE: str = "Biological"

    def __init__(self, sequence: str) -> None:
        """Inicializa uma instância de BioSequence após validar o tipo e os carateres permitidos.

        Args:
            sequence (str): Sequência biológica (insensível a maiúsculas/minúsculas).

        Raises:
            TypeError: Se a sequência não for uma string.
            ValueError: Se a sequência contiver carateres fora de VALID_ALPHABET.

        Example:
            >>> DNA_SEQ("atcg").sequence
            'ATCG'
        """
        if not isinstance(sequence, str):
            raise TypeError(f"The {self.SEQ_TYPE} sequence must be a string.")

        upper_seq = sequence.upper()
        for character in upper_seq:
            if character not in self.VALID_ALPHABET:
                raise ValueError(f"Invalid character '{character}' for {self.SEQ_TYPE} sequence.")

        self.sequence = upper_seq

    def __str__(self) -> str:
        """Devolve uma representação textual legível da sequência.

        Returns:
            str: Descrição legível com o tipo e a sequência.

        Example:
            >>> str(DNA_SEQ("ATCG"))
            'DNA sequence: ATCG'
        """
        return f"{self.SEQ_TYPE} sequence: {self.sequence}"

    def __repr__(self) -> str:
        """Devolve uma representação inequívoca da instância para depuração.

        Returns:
            str: Representação no formato ``NomeClasse('SEQUENCIA')``.

        Example:
            >>> repr(DNA_SEQ("ATCG"))
            "DNA_SEQ('ATCG')"
        """
        return f"{type(self).__name__}('{self.sequence}')"

    def __len__(self) -> int:
        """Devolve o comprimento da sequência.

        Returns:
            int: Número de monómeros (nucleótidos ou aminoácidos) na sequência.

        Example:
            >>> len(DNA_SEQ("ATCG"))
            4
        """
        return len(self.sequence)

    def monomer_counts(self) -> dict[str, int]:
        """Conta a frequência de cada monómero válido (nucleótido ou aminoácido) na sequência.

        Returns:
            dict[str, int]: Dicionário que mapeia cada caráter de VALID_ALPHABET à respetiva contagem.

        Example:
            >>> DNA_SEQ("AATTTCCCG").monomer_counts()
            {'A': 2, 'T': 3, 'C': 3, 'G': 1}
        """
        return {character: self.sequence.count(character) for character in self.VALID_ALPHABET}

    def find_motif(self, motif: str) -> list[int]:
        """Encontra todos os índices iniciais (base 0) de um motif, incluindo sobreposições.

        Args:
            motif (str): Padrão de subsequência a procurar (insensível a maiúsculas/minúsculas).

        Returns:
            list[int]: Índices iniciais (base 0) onde o motif ocorre.

        Raises:
            TypeError: Se o motif não for uma string.
            ValueError: Se o motif estiver vazio ou contiver carateres inválidos.

        Example:
            >>> DNA_SEQ("ATATATA").find_motif("ATA")
            [0, 2, 4]
        """
        if not isinstance(motif, str):
            raise TypeError("Motif must be a string.")
        if not motif:
            raise ValueError("Motif cannot be empty.")

        validated_motif = type(self)(motif).sequence
        positions = []
        step = len(validated_motif)

        for i in range(len(self.sequence) - step + 1):
            if self.sequence[i : i + step] == validated_motif:
                positions.append(i)
        return positions

class NucleotideSequence(BioSequence):
    """Classe base intermédia para sequências de ácidos nucleicos (DNA e RNA).

    Attributes:
        COMPLEMENT_DICTIONARY (dict[str, str]): Mapa de emparelhamento entre bases complementares.
    """
    COMPLEMENT_DICTIONARY: dict[str, str] = {}

    def complement(self) -> str:
        """Gera a cadeia complementar de ácido nucleico.

        Returns:
            str: Sequência complementar.

        Example:
            >>> DNA_SEQ("ATGC").complement()
            'TACG'
        """
        return "".join([self.COMPLEMENT_DICTIONARY[base] for base in self.sequence])

    def reverse_complement(self) -> str:
        """Gera o complemento inverso da cadeia de ácido nucleico.

        Returns:
            str: Sequência complementar invertida.

        Example:
            >>> DNA_SEQ("ATGC").reverse_complement()
            'GCAT'
        """
        return "".join([self.COMPLEMENT_DICTIONARY[base] for base in self.sequence[::-1]])

    def gc_content(self) -> float:
        """Calcula a percentagem de bases G e C na sequência de ácido nucleico.

        Returns:
            float: Percentagem de bases G e C (0.0 a 100.0). Devolve 0.0 se estiver vazia.

        Example:
            >>> DNA_SEQ("ATGCG").gc_content()
            60.0
        """
        if not self.sequence:
            return 0.0

        counts = self.monomer_counts()
        gc_count = counts["G"] + counts["C"]
        return round((gc_count / len(self.sequence)) * 100, 2)

class DNA_SEQ(NucleotideSequence):
    """Representa uma sequência de DNA e fornece métodos para a manipular e traduzir.

    Attributes:
        VALID_ALPHABET (str): Bases válidas de DNA ('ATCG').
        SEQ_TYPE (str): Tipo da sequência ('DNA').
        COMPLEMENT_DICTIONARY (dict[str, str]): Dicionário de complementaridade de DNA.
        TRANSLATION_DICTIONARY (dict[str, str]): Tabela padrão de tradução de codões para aminoácidos.
        sequence (str): Sequência de DNA validada em maiúsculas.

    Example:
        >>> DNA_SEQ("atgc").gc_content()
        50.0
    """

    VALID_ALPHABET = "ATCG"
    SEQ_TYPE = "DNA"
    COMPLEMENT_DICTIONARY = {"A": "T", "T": "A", "C": "G", "G": "C"}

    TRANSLATION_DICTIONARY = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }      

    def transcribe(self) -> "RNA_SEQ":
        """Transcreve a sequência de DNA para um objeto RNA_SEQ (substitui T por U).

        Returns:
            RNA_SEQ: Instância de sequência de RNA correspondente.

        Example:
            >>> DNA_SEQ("ATGGCCATT").transcribe()
            RNA_SEQ('AUGGCCAUU')
        """
        return RNA_SEQ(self.sequence.replace("T", "U"))

    def sequence_to_codons(self) -> list[str]:
        """Divide a sequência de DNA numa lista de codões de 3 nucleótidos.

        Returns:
            list[str]: Lista de strings de codões com 3 carateres (codões finais incompletos são ignorados).

        Example:
            >>> DNA_SEQ("ATGGCCAT").sequence_to_codons()
            ['ATG', 'GCC']
        """

        codons = [
            self.sequence[i:i+3]
            for i in range(0, len(self.sequence), 3)
            if len(self.sequence[i:i+3]) == 3
        ]

        return codons
     
    def codons_to_aminoacids(self) -> list[str]:
        """Traduz a sequência de DNA (grelha +1) para os aminoácidos correspondentes.

        Returns:
            list[str]: Lista de símbolos de aminoácidos de uma letra ('*' representa um codão stop).

        Example:
            >>> DNA_SEQ("ATGGCCATTTAA").codons_to_aminoacids()
            ['M', 'A', 'I', '*']
        """
        codons = self.sequence_to_codons()
        aminoacids = [self.TRANSLATION_DICTIONARY[codon] for codon in codons]
        return aminoacids
    
    def reading_frames(self) -> list[list[str]]:
        """Traduz a sequência de DNA nas três grelhas de leitura diretas.

        Returns:
            list[list[str]]: Lista com 3 listas de símbolos de aminoácidos (grelhas +1, +2 e +3).

        Example:
            >>> DNA_SEQ("ATGGCCATT").reading_frames()
            [['M', 'A', 'I'], ['W', 'P'], ['G', 'H']]
        """
        
        ORF = [DNA_SEQ(self.sequence[p:]).codons_to_aminoacids() for p in range(3)]
        return ORF

    def aminoacids_to_proteins(self) -> list[str]:  
        """Extrai sequências proteicas completas (do codão de início 'M' ao stop '*') na grelha +1.

        Caso surja outro codão 'M' antes do codão stop, mantém a leitura desde o primeiro 'M'.

        Returns:
            list[str]: Lista de strings de proteínas iniciadas em 'M' e terminadas em '*'.

        Example:
            >>> DNA_SEQ("ATGGCTTAAATGGTGTAG").aminoacids_to_proteins()
            ['MA*', 'MV*']
        """
        amino = self.codons_to_aminoacids()
        in_prot = False
        prots = []
        prot = ""

        for aa in amino:
            if aa == "M":
                in_prot = True
            if aa == "*" and in_prot:
                in_prot = False
                prot += aa
                prots.append(prot)
                prot = ""
            elif in_prot:
                prot += aa

        return prots

    def all_proteins(self) -> list[str]:
        """Encontra todas as proteínas únicas nas 6 grelhas de leitura (direta e complemento inverso).

        Returns:
            list[str]: Strings de proteínas únicas ordenadas por comprimento decrescente e depois alfabeticamente.

        Example:
            >>> DNA_SEQ("ATGGCTTAATTACAT").all_proteins()
            ['MA*', 'M*']
        """
        sequences = [self.sequence, self.reverse_complement()]
        prots = []

        for seq in sequences:
            for p in range(3):
                prots += DNA_SEQ(seq[p:]).aminoacids_to_proteins()

        return sorted(set(prots), key=lambda x: (-len(x), x))

class RNA_SEQ(NucleotideSequence):
    """Representa uma sequência de RNA e fornece métodos para a manipular e traduzir.

    Attributes:
        VALID_ALPHABET (str): Bases válidas de RNA ('AUCG').
        SEQ_TYPE (str): Tipo da sequência ('RNA').
        COMPLEMENT_DICTIONARY (dict[str, str]): Dicionário de complementaridade de RNA.
        sequence (str): Sequência de RNA validada em maiúsculas.

    Example:
        >>> RNA_SEQ("augc").sequence
        'AUGC'
    """

    VALID_ALPHABET = "AUCG"
    SEQ_TYPE = "RNA"
    COMPLEMENT_DICTIONARY = {"A": "U", "U": "A", "C": "G", "G": "C"}

    def reverse_transcribe(self) -> DNA_SEQ:
        """Converte a sequência de RNA de volta num objeto DNA_SEQ (substitui U por T).

        Returns:
            DNA_SEQ: Instância de sequência de DNA correspondente.

        Example:
            >>> RNA_SEQ("AUGGCCAUU").reverse_transcribe()
            DNA_SEQ('ATGGCCATT')
        """
        return DNA_SEQ(self.sequence.replace("U", "T"))

    def translate(self) -> "PROTEIN_SEQ":
        """Traduz a sequência de RNA (grelha +1) numa instância de PROTEIN_SEQ.

        Returns:
            PROTEIN_SEQ: Sequência proteica resultante (codões finais incompletos são ignorados).

        Example:
            >>> RNA_SEQ("AUGGCCAUUUAA").translate()
            PROTEIN_SEQ('MAI*')
        """
        aminoacids = self.reverse_transcribe().codons_to_aminoacids()
        return PROTEIN_SEQ("".join(aminoacids))

class PROTEIN_SEQ(BioSequence):
    """Representa uma sequência proteica (polipéptido).

    Attributes:
        VALID_ALPHABET (str): Aminoácidos padrão válidos e codão stop ('*').
        SEQ_TYPE (str): Tipo da sequência ('Protein').
        sequence (str): Sequência de aminoácidos validada em maiúsculas.

    Example:
        >>> PROTEIN_SEQ("mala").sequence
        'MALA'
    """

    VALID_ALPHABET = "ACDEFGHIKLMNPQRSTVWY*"
    SEQ_TYPE = "Protein"
