"""Lab 6: median string search (brute-force and branch-and-bound)."""

from itertools import product

ALPHABET = "ACGT"


def hamming(a: str, b: str) -> int:
    """Return the Hamming distance between two equal-length strings (case-insensitive)."""
    return sum(x != y for x, y in zip(a.upper(), b.upper()))


def total_distance(w: str, dna: list[str]) -> int:
    """Return the sum of minimum Hamming distances from pattern w across all sequences in dna."""
    w_u = w.upper()
    l = len(w_u)
    if l == 0:
        return 0
    return sum(
        min(hamming(w_u, s_u[i:i + l]) for i in range(len(s_u) - l + 1))
        for s in dna
        if len(s) >= l
        for s_u in (s.upper(),)
    )


def brute_force_median(dna: list[str], l: int) -> tuple[str, int]:
    """Exhaustively find the length-l median string and its total distance.

    Edge cases:
    - Empty dna, l <= 0, or l > shortest sequence length: returns ("", 0).
    """
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return "", 0
    dna_u = [s.upper() for s in dna]
    best = min(
        ("".join(w) for w in product(ALPHABET, repeat=l)),
        key=lambda w: total_distance(w, dna_u),
    )
    return best, total_distance(best, dna_u)


def nearest_windows(v: str, dna: list[str]) -> list[int]:
    """Return the 1-based start position of the closest length-len(v) window in each sequence.

    Returns 0 for any sequence shorter than len(v) or if v is empty.
    """
    v_u = v.upper()
    l = len(v_u)
    out: list[int] = []
    for s in dna:
        s_u = s.upper()
        if l == 0 or len(s_u) < l:
            out.append(0)
            continue
        d = [hamming(v_u, s_u[i:i + l]) for i in range(len(s_u) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list[str], l: int) -> tuple[str, int, int, int]:
    """Branch-and-bound median string search.

    Returns (best_pattern, best_distance, vertices_visited, leaves_examined).
    Edge cases:
    - Empty dna, l <= 0, or l > shortest sequence length: returns ("", 0, 0, 0).
    """
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return "", 0, 0, 0
    dna_u = [s.upper() for s in dna]
    best: list = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(p: str) -> None:
        visited[0] += 1
        if p and total_distance(p, dna_u) >= best[1]:
            return
        if len(p) == l:
            leaves[0] += 1
            best[0], best[1] = p, total_distance(p, dna_u)
            return
        for c in ALPHABET:
            visit(p + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]