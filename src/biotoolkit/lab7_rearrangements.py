"""Lab 7: genome rearrangements. reverse(p, i, j) uses 1-based inclusive positions."""

from collections import deque


def reverse(p, i: int, j: int):
    """Return a tuple with positions i..j (1-based, inclusive) of p reversed."""
    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p) -> list:
    """Sort p with simple reversals; return [((i, j), state_after), ...] (1-based i, j).

    Returns [] for an empty or already sorted permutation.
    """
    p, steps = tuple(p), []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict:
    """Return {permutation: exact reversal distance to identity} for all permutations of 1..n.

    prefix_only=True restricts to prefix reversals (pancake flips). n <= 0 returns {(): 0}.
    """
    ident = tuple(range(1, max(n, 0) + 1))
    dist = {ident: 0}
    q = deque([ident])
    while q:
        p = q.popleft()
        for i in ([1] if prefix_only else range(1, n)):
            for j in range(i + 1, n + 1):
                r = reverse(p, i, j)
                if r not in dist:
                    dist[r] = dist[p] + 1
                    q.append(r)
    return dist


def pancake_sort(p) -> list:
    """Sort p with prefix reversals; return the list of prefix lengths flipped (1-based).

    Returns [] for an empty, single-element or already sorted permutation.
    """
    p = tuple(p)
    flips = []
    for size in range(len(p), 1, -1):
        m = p.index(size) + 1
        if m == size:
            continue
        if m != 1:
            p = reverse(p, 1, m)
            flips.append(m)
        p = reverse(p, 1, size)
        flips.append(size)
    return flips
