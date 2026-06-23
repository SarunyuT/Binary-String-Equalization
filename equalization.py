"""
Helper functions for the cyclic equalization algorithm.
"""

from typing import Tuple, List
from collections import deque
import numpy as np
from asserts import *


def encoder(u: str, v: str) -> str:
    """
    Transform two compatible binary strings u,v into ABXO-sequence, as defined in the paper.

    Args:
        u, v: compatible binary strings.

    Returns:
        The ABXO sequence

    Example:
        >>> encoder("0011", "0110")
        'OAXB'
    """
    assert_compatible_binary(u, v)

    ABXOseqLS = []
    for i in range(len(u)):
        if u[i] == "0" and v[i] == "0":
            ABXOseqLS.append("O")
        elif u[i] == "1" and v[i] == "1":
            ABXOseqLS.append("X")
        elif u[i] == "0" and v[i] == "1":
            ABXOseqLS.append("A")
        elif u[i] == "1" and v[i] == "0":
            ABXOseqLS.append("B")

    ABXOseq = "".join(ABXOseqLS)
    return "".join(ABXOseq)


def decoder(seq: str) -> Tuple[str, str]:
    """
    Inverse of encoder: transform an ABXO-sequence back into two compatible binary strings.

    Args:
        seq: a string containing only the characters A, B, X, O.

    Returns:
        A tuple (u, v) of compatible binary strings.

    Example:
        >>> decoder("OAXB")
        ('0011', '0110')
    """
    assert_ABXOseq(seq)
    u = []
    v = []

    for letter in seq:
        if letter == "O":
            u.append("0")
            v.append("0")

        if letter == "X":
            u.append("1")
            v.append("1")

        if letter == "A":
            u.append("0")
            v.append("1")

        if letter == "B":
            u.append("1")
            v.append("0")

    return "".join(u), "".join(v)


def valley_finder_ABseq(ABseq: str) -> Tuple[str, int]:
    """
    Find the valley index in an AB sequence and return its cyclic shift.

    Args:
        ABseq: An AB-sequence

    Returns:
        A tuple (shifted, valley_index) where shifted is the cyclic rotation of ABseq
        beginning at valley_index, and valley_index is the position of a valley in
        the original string.

    Example:
        >>> valley_finder_ABseq("BAAB")
        ('AABB', 1)
    """
    assert_ABseq(ABseq)

    cntr = 0
    cntr_list = []

    for letter in ABseq:
        cntr += 1 if letter == "A" else -1
        cntr_list.append(cntr)

    valley_index = (cntr_list.index(min(cntr_list)) + 1) % len(ABseq)

    return ABseq[valley_index:] + ABseq[0:valley_index], valley_index


def ABXseq_to_ABXseqV(ABX_seq: str) -> Tuple[str, int]:
    """
    Given an ABX-sequence, shift it so that the valley is at the beginning.

    Args:
        ABX_seq: an ABX-sequence.

    Returns:
        A tuple (shifted, valley_index) where shifted is the cyclic rotation of ABX_seq
        beginning at valley_index, and valley_index is the position of the valley in
        the original sequence.

    Example:
        >>> ABXseq_to_ABXseqV("ABX")
        ('XAB', 2)
    """
    assert_ABXseq(ABX_seq)

    AB_seq = []
    mapAB_ABX = []
    for ABX_ind, letter in enumerate(ABX_seq):
        if letter == "X":
            AB_seq.extend(["B", "A"])
            mapAB_ABX.extend([ABX_ind, ABX_ind])
        else:
            AB_seq.append(letter)
            mapAB_ABX.append(ABX_ind)

    ABseq = "".join(AB_seq)
    _, AB_valley_ind = valley_finder_ABseq(ABseq)

    ABX_valley_ind = mapAB_ABX[AB_valley_ind]
    return ABX_seq[ABX_valley_ind:] + ABX_seq[:ABX_valley_ind], ABX_valley_ind


def ABXseqV_get_arcs(ABXseqV: str) -> List[Tuple[int, int]]:
    """
    Return the interleaving arcs matching of an ABX-seq with a valley at the beginning.

    Args:
        ABXseqV: an ABX-seq with a valley at the beginning.

    Returns:
        A list of (start, end) index pairs representing the arc matching.

    Example:
        >>> ABXseqV_get_arcs("XAB")
        [(0, 2), (1, 3)]
    """
    assert_ABXseq(ABXseqV)
    assert_seqV(ABXseqV)

    n = len(ABXseqV)
    output = []
    start_queue = deque()

    for i in range(n):
        if i == 0:
            start_queue.append(i)
        else:
            if ABXseqV[i] in ["B", "X"]:
                start = start_queue.popleft()
                output.append((start, i))

            if ABXseqV[i] in ["A", "X"]:
                start_queue.append(i)

    if ABXseqV[0] == "X":
        start = start_queue.popleft()
        output.append((start, n))

    return output


def particular_arc_solver(n: int, arcs) -> List[int]:
    """
    Find a particular solution b' (Theorem 7 Step 1) with d=0.

    For each arc (ik, jk) the equation ck + sum(b[ik+1 : jk+1]) = 0 is satisfied,
    where ck = jk - ik - 1 is the original arc length minus 1. Values may be
    negative; combine with homogeneous_arc_solver to get a non-negative solution.

    Args:
        n: length of the output list.
        arcs: sorted interleaving arcs.

    Returns:
        A list of n integers where entry i is the O-insertion count before position i.

    Example:
        >>> particular_arc_solver(4, [(0, 3)])
        [0, 0, 0, -2]
    """
    assert_intleave_arcs(arcs)
    output: List[int] = [0] * n
    output[0] = 0
    cur_arc_ind = 0
    for seq_ind in range(1, n):
        start, end = arcs[cur_arc_ind]

        if seq_ind == end:
            output[seq_ind] = -sum(output[start + 1 : end]) - (end - start - 1)
            cur_arc_ind += 1
            if cur_arc_ind >= len(arcs):
                break

    return output


def homogeneous_arc_solver(
    n: int, arcs: List[Tuple[int, int]]
) -> List[List[int]]:
    """
    For each index i in 0..n-1, solve for an O-insertion with a forced positive entry at i and exactly 1 O per arc.

    Args:
        n: number of insertion positions; one solution vector is produced per index.
        arcs: sorted interleaving arcs.

    Returns:
        A list of n insertion vectors (each of length n). The i-th vector has a positive
        entry at index i and satisfies the constraint that each arc contains exactly 1 O.

    Example:
        >>> homogeneous_arc_solver(4, [(0, 3)])
        [[1, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    """
    assert arcs

    output = []
    for positive_ind in range(n):
        insertion = [0] * n
        insertion[positive_ind] = 1

        left_most = positive_ind
        right_most = positive_ind

        for arc in arcs:
            start, end = arc
            if right_most <= start:
                insertion[end] += 1
                right_most = end

        for arc in arcs[::-1]:

            start, end = arc
            if end < left_most:
                insertion[start + 1] += 1
                left_most = start + 1

        output.append(insertion)
    return output


def ABXseqV_insertion_solver(ABXseqV: str) -> Tuple[str, int]:
    """
    Insert O's into an ABX-seq with valley at the beginning to produce a shift-compatible
    ABXO-seq with valley at the beginning, and return the shift offset.

    Args:
        ABXseqV: an ABX-seq with valley at the first index.

    Returns:
        A tuple (result, offset) where result is the ABXO-seqV with O's inserted.

    Example:
        >>> ABXseqV_insertion_solver("AABXB")
        ('AABXOB', 2)
    """
    assert_ABXseq(ABXseqV)
    assert_seqV(ABXseqV)
    arcs = ABXseqV_get_arcs(ABXseqV)
    n = len(ABXseqV)

    base = np.array(particular_arc_solver(n + 1, arcs))
    normalizer = np.array(homogeneous_arc_solver(n + 1, arcs))

    offset = 1

    positive_insertion = base.copy()

    for ind in range(n + 1):
        cur_insert = positive_insertion[ind]
        if cur_insert < 0:
            positive_insertion -= cur_insert * normalizer[ind]
            offset -= cur_insert

    new_str = []
    for ind in range(n):
        new_str.extend(["O"] * positive_insertion[ind])
        new_str.append(ABXseqV[ind])
    new_str.extend(["O"] * positive_insertion[n])

    return "".join(new_str), int(offset)


def ABXseq_solver(ABXseq: str) -> Tuple[str, int]:
    """
    Insert O's into an ABX-sequence to produce a shift-compatible ABXO-sequence
    and return the shift offset.

    Same as ABXseqV_insertion_solver but may not start with a valley.

    Args:
        ABXseq: an ABX-sequence.

    Returns:
        A tuple (result, offset) where result is the ABXO-sequence with O's inserted, and
        offset is the shift offset.

    Example:
        >>> ABXseq_solver("BAXAB")
        ('BAOXAB', 2)
    """
    assert_ABXseq(ABXseq)
    ABXseqV, start_ind = ABXseq_to_ABXseqV(ABXseq)
    compatible_ABXseqV, offset = ABXseqV_insertion_solver(ABXseqV)
    corresponding_start_ind = len(compatible_ABXseqV)
    cntr = 0
    while cntr < start_ind:
        corresponding_start_ind -= 1
        if compatible_ABXseqV[corresponding_start_ind] != "O":
            cntr += 1

    compatible_ABXseq = (
        compatible_ABXseqV[corresponding_start_ind:]
        + compatible_ABXseqV[:corresponding_start_ind]
    )

    return compatible_ABXseq, offset


def ABXOseq_solver(ABXOseq: str) -> Tuple[str, int]:
    """
    Insert O's into an ABXO-sequence to produce a shift-compatible ABXO-sequence, and return the offset.

    Implements Theorem 11: strips the existing O's (recording the maximal O-run length lO),
    equalizes the remaining ABX-sequence, then reinserts lO copies of O after each character.

    Args:
        ABXOseq: an ABXO-sequence.

    Returns:
        A tuple (result, offset) where result is the output ABXO-sequence with O's inserted, and
        offset is the shift offset.

    Example:
        >>> ABXOseq_solver("OAB")
        ('OAOOBO', 3)
    """
    assert_ABXOseq(ABXOseq)
    max_consecutive_zero = 0
    ABXseq = []
    cntr = 0
    for letter in ABXOseq:
        if letter == "O":
            cntr += 1
        else:
            max_consecutive_zero = max(max_consecutive_zero, cntr)
            cntr = 0
            ABXseq.append(letter)
    max_consecutive_zero = max(max_consecutive_zero, cntr)
    ABXseq = "".join(ABXseq)

    if ABXseq != "":
        compatible_ABXseq, offset = ABXseq_solver(ABXseq)
    else:
        compatible_ABXseq, offset = "", 0
    compatible_ABXOseq = []

    if len(compatible_ABXseq) != 0:
        compatible_ABXOseq.extend(["O"] * max_consecutive_zero)
        for letter in compatible_ABXseq:
            compatible_ABXOseq.append(letter)
            compatible_ABXOseq.extend(["O"] * 2 * max_consecutive_zero)
        for _ in range(max_consecutive_zero):
            compatible_ABXOseq.pop()
    else:
        compatible_ABXOseq.extend(["O"] * max_consecutive_zero)

    compatible_ABXOseq = "".join(compatible_ABXOseq)
    return compatible_ABXOseq, offset * (2 * max_consecutive_zero + 1)


def cyclic_equalizer(u: str, v: str) -> Tuple[str, str, int]:
    """
    Fully solve the cyclic equalization of two compatible binary strings.

    Encodes u, v into an ABXO-sequence, inserts O's to satisfy the equalization condition,
    decodes back to binary strings, and computes the cyclic reading offset.

    Args:
        u, v: compatible binary strings.

    Returns:
        A tuple (u1, v1, offset) where u1 and v1 are the equalized binary strings and
        offset is the cyclic reading offset.

    Example:
        >>> cyclic_equalizer("01", "10")
        ('01', '10', 1)
    """
    try:
        assert_compatible_binary(u, v)
    except AssertionError:
        raise ValueError("Incompatible Binary")
    if u == "":
        return "", "", 0
    ABXOseq = encoder(u, v)
    compatible_ABXOseq, offset = ABXOseq_solver(ABXOseq)
    u1, v1 = decoder(compatible_ABXOseq)
    n = len(u1)
    offset = ((-offset % n) + n) % n

    return u1, v1, offset
