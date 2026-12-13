"""Lab 6: median string search. nearest_windows returns 1-based start positions."""

from itertools import product

ALPHABET = "ACGT"


def hamming(a: str, b: str) -> int:
    """Return the Hamming distance between a and b (compared over the shorter length)."""
    return sum(x != y for x, y in zip(a, b))


def total_distance(w: str, dna: list) -> int:
    """Return the sum over sequences of the minimum Hamming distance between w and any window.

    Edge cases: sequences shorter than len(w) contribute 0; empty w or empty dna returns 0.
    """
    l = len(w)
    if l == 0:
        return 0
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1))
               for s in dna if len(s) >= l)


def brute_force_median(dna: list, l: int) -> tuple:
    """Return (best_word, distance) over all 4**l words. Returns ("", 0) if l <= 0 or dna is empty."""
    if l <= 0 or not dna:
        return "", 0
    best = min(("".join(w) for w in product(ALPHABET, repeat=l)),
               key=lambda w: total_distance(w, dna))
    return best, total_distance(best, dna)


def nearest_windows(v: str, dna: list) -> list:
    """Return, for each sequence, the 1-based start of the window closest to v (first on ties).

    A sequence shorter than len(v) gives 0.
    """
    l, out = len(v), []
    for s in dna:
        if l == 0 or len(s) < l:
            out.append(0)
            continue
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list, l: int) -> tuple:
    """Branch-and-bound median string. Returns (word, distance, visited_vertices, leaves).

    Edge cases: empty dna, l <= 0, or l longer than the shortest sequence
    returns ("", 0, 0, 0).
    """
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return "", 0, 0, 0
    best = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(p: str) -> None:
        visited[0] += 1
        if p and total_distance(p, dna) >= best[1]:
            return
        if len(p) == l:
            leaves[0] += 1
            best[0], best[1] = p, total_distance(p, dna)
            return
        for c in ALPHABET:
            visit(p + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]
