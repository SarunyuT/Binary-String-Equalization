"""
Assertion helpers for validating inputs and outputs throughout the equalization pipeline.
"""

from typing import List, Tuple


def assert_simultaneous_insertion(A0: str, B0: str, A1: str, B1: str) -> None:
    """
    Assert that (A1, B1) is obtained from (A0, B0) by simultaneous insertion.

    (A0, B0) must appear as matched subsequences at the same positions in (A1, B1).

    Args:
        A0, B0: original strings.
        A1, B1: strings after insertion.
    """
    assert len(A0) == len(B0) and len(A1) == len(B1)

    ind = 0
    for a, b in zip(A1, B1):
        if ind >= len(A0):
            break
        if a == A0[ind] and b == B0[ind]:
            ind += 1
    assert ind == len(A0)


def assert_cyclic_with_offset(A: str, B: str, offset: int) -> None:
    """
    Assert that B is the cyclic rotation of A by offset (A[i] == B[(i + offset) % n]).

    Args:
        A, B: strings of equal length.
        offset: rotation amount.
    """
    assert isinstance(A, str) and isinstance(B, str)
    n = len(A)
    assert len(B) == n
    if n == 0:
        return

    offset = offset % n

    for i in range(n):
        assert A[i] == B[(i + offset) % n]
    return


def assert_cyclic(A: str, B: str) -> None:
    """
    Assert that B is some cyclic rotation of A.

    Args:
        A, B: strings of equal length.
    """
    assert isinstance(A, str) and isinstance(B, str)
    n = len(A)
    assert len(B) == n

    AA = A + A
    assert B in AA


def assert_ABseq(seq: str) -> None:
    """
    Assert that seq is a valid AB-sequence.

    Args:
        seq: string to validate.
    """
    assert isinstance(seq, str)
    cntr = 0
    for letter in seq:
        if letter == "A":
            cntr += 1
        elif letter == "B":
            cntr -= 1
        else:
            assert False
    assert cntr == 0


def assert_ABXseq(seq: str) -> None:
    """
    Assert that seq is a valid ABX-sequence.

    Args:
        seq: string to validate.
    """
    assert isinstance(seq, str)
    cntr = 0
    for letter in seq:
        if letter == "A":
            cntr += 1
        elif letter == "B":
            cntr -= 1
        elif letter == "X":
            continue
        else:
            assert False
    assert cntr == 0


def assert_ABXOseq(seq: str) -> None:
    """
    Assert that seq is a valid ABXO-sequence.

    Args:
        seq: string to validate.
    """
    assert isinstance(seq, str)
    cntr = 0
    for letter in seq:
        if letter == "A":
            cntr += 1
        elif letter == "B":
            cntr -= 1
        elif letter == "X" or letter == "O":
            continue
        else:
            assert False
    assert cntr == 0


def assert_seqV(seq: str) -> None:
    """
    Assert that seq has its valley at position 0.

    Args:
        seq: an ABX-sequence to validate.
    """
    cntr = 0
    if seq[0] == "X":
        cntr += 1
    for letter in seq:
        if letter == "A":
            cntr += 1
        elif letter == "B":
            cntr -= 1
        assert cntr >= 0
    if seq[0] == "X":
        cntr -= 1
    assert cntr == 0


def assert_intleave_arcs(arcs: List[Tuple[int, int]]) -> None:
    """
    Assert that it is a sequence of interleaving arcs sorted by starting and ending position.

    Args:
        arcs: list of (start, end) pairs to validate.
    """
    start_cu = -1
    end_cu = -1
    for arc in arcs:
        assert len(arc) == 2
        start, end = arc
        assert end > end_cu
        assert start > start_cu
        assert start < end

        end_cu = end
        start_cu = start
    return


def assert_compatible_binary(U: str, V: str) -> None:
    """
    Assert that U and V are compatible binary strings (have the same Hamming weight).

    Args:
        U, V: strings to validate.
    """
    assert isinstance(U, str) and isinstance(V, str)
    for letter in U:
        assert letter in ["0", "1"]

    for letter in V:
        assert letter in ["0", "1"]

    assert len(U) == len(V)
    assert U.count("1") == V.count("1")


def assert_compatible_equalization(U: str, V: str, U1: str, V1: str) -> None:
    """
    Assert that (U1, V1) is a compatible equalization of (U, V).

    Checks that U, V are compatible binary strings, U1 and V1 are cyclic of each other,
    and (U1, V1) is obtained from (U, V) by simultaneous insertion.

    Args:
        U, V: original compatible binary strings.
        U1, V1: equalized binary strings to validate.
    """
    assert_compatible_binary(U, V)
    assert_cyclic(U1, V1)
    assert_simultaneous_insertion(U, V, U1, V1)
