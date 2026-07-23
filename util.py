"""
Utility functions for generating test inputs and inspecting equalization results.
"""

from typing import Tuple, Generator
from itertools import combinations, product
from asserts import assert_simultaneous_insertion


def generate_u_v(n: int) -> Generator[Tuple[str, str], None, None]:
    """
    Generate all pairs of compatible binary strings of length n.

    Args:
        n: length of the binary strings.

    Yields:
        All (u, v) pairs where u and v are compatible binary strings of length n.

    Example:
        >>> list(generate_u_v(1))
        [('0', '0'), ('1', '1')]
    """
    if n == 0:
        yield "", ""
        return

    for num_ones in range(n + 1):
        positions = list(combinations(range(n), num_ones))

        strings = []
        for pos in positions:
            s = ["0"] * n
            for p in pos:
                s[p] = "1"
            strings.append("".join(s))

        for u, v in product(strings, repeat=2):
            yield u, v


def original_index_pointer(u: str, v: str, u1: str, v1: str) -> str:
    """
    Return a string marking which positions in (u1, v1) correspond to original positions in (u, v).

    Args:
        u, v: original compatible binary strings.
        u1, v1: equalized binary strings produced by cyclic_equalizer (with O-insertions).

    Returns:
        A string of '^' and ' ' of length len(u1), where '^' marks positions that match
        the original (u, v) character-by-character.

    Example:
        >>> original_index_pointer("001", "010", "000010", "010000")
        '^^  ^ '
    """
    assert len(u) == len(v) and len(u1) == len(v1)
    assert_simultaneous_insertion(u, v, u1, v1)

    output = [" "] * len(u1)
    ind = 0
    for i, tup in enumerate(zip(u1, v1)):
        a, b = tup
        if ind >= len(u):
            break
        if a == u[ind] and b == v[ind]:
            ind += 1
            output[i] = "^"
    return "".join(output)
