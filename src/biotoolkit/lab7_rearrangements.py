"""Lab 7: genome rearrangements (reversals, BFS exact distances, and pancake sorting)."""

from collections import deque


def reverse(p, i: int, j: int) -> tuple:
    """Reverse the segment of permutation p between 1-based inclusive positions i and j."""
    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p) -> list[tuple[tuple[int, int], tuple]]:
    """Sort permutation p greedily by reversals.

    Returns a list of ((i, j), resulting_perm) where (i, j) are 1-based inclusive reversal bounds.
    """
    p, steps = tuple(p), []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict[tuple, int]:
    """Compute exact minimum reversal distances from the identity permutation of length n via BFS.

    If prefix_only is True, restricts moves to prefix reversals (pancake flips).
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


def pancake_sort(p) -> list[int]:
    """Sort permutation p using prefix reversals and return the sequence of 1-based flip lengths."""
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