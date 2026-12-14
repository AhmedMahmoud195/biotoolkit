"""Lab 2: transcription, translation, mutation classification, PCR, and restriction digest."""

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def transcribe(dna: str) -> str:
    """Transcribe a DNA sequence to uppercase mRNA by replacing T with U."""
    return dna.upper().replace("T", "U")


def translate(mrna: str) -> str:
    """Translate an mRNA or DNA sequence starting at the first AUG/ATG up to the first stop codon.

    Returns "" if no start codon is found; ignores incomplete trailing codons.
    """
    dna = mrna.upper().replace("U", "T")
    start = dna.find("ATG")
    if start == -1:
        return ""
    out = []
    for i in range(start, len(dna) - 2, 3):
        aa = CODON_TABLE.get(dna[i:i + 3], "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig: str, mut: str) -> str:
    """Classify the mutation from orig to mut as Frameshift, Silent, Nonsense, or Missense."""
    orig_u, mut_u = orig.upper(), mut.upper()
    po, pm = translate(orig_u), translate(mut_u)
    if len(orig_u) != len(mut_u) and (len(mut_u) - len(orig_u)) % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    """Return the number of DNA copies after `cycles` PCR cycles at `efficiency`."""
    if cycles < 0:
        raise ValueError("cycles must be non-negative")
    return float((1.0 + efficiency) ** cycles)


def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    """Return the minimum number of PCR cycles required to reach at least `target` copies."""
    if target <= 1:
        return 0
    if efficiency <= 0:
        raise ValueError("efficiency must be positive when target > 1")
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq: str, site: str, cut_offset: int = 1) -> list[str]:
    """Simulate a restriction digest of seq at `site`, cutting at 0-based `cut_offset` inside each site.

    Returns the resulting fragment strings in order ([] for empty seq; [seq] if site is empty or absent).
    """
    s = seq.upper()
    pat = site.upper()
    if not s:
        return []
    if not pat:
        return [s]

    cuts: list[int] = []
    start = s.find(pat)
    while start != -1:
        cut_pos = max(0, min(len(s), start + cut_offset))
        cuts.append(cut_pos)
        start = s.find(pat, start + 1)

    pieces: list[str] = []
    prev = 0
    for c in cuts + [len(s)]:
        pieces.append(s[prev:c])
        prev = c
    return pieces


def copy_sequential(s: str, n: int) -> tuple[list[str], int]:
    """Create 2**n copies of string s sequentially and return (copies, operation_count)."""
    if n < 0:
        raise ValueError("n must be non-negative")
    count = 2 ** n
    return [s for _ in range(count)], count


def copy_doubling(s: str, n: int) -> tuple[list[str], int]:
    """Create 2**n copies of string s by repeated doubling and return (copies, rounds)."""
    if n < 0:
        raise ValueError("n must be non-negative")
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n