"""
Helper functions for the cyclic equalization algorithm.

Implements the encoding/decoding between binary strings and ABXO-sequences,
the starter-finding and O-insertion pipeline, and the top-level cyclic_equalizer.
Notation (ABXO-sequence, AB-sequence, seqST, etc.) follows the paper.
"""

from typing import Tuple, List, Generator
from collections import deque
import numpy as np
from asserts import *


def encoder(u: str, v: str) -> str:
    """
    Transform two compatible binary strings u,v into ABXO-sequence.

    Two binary strings are compatible if they have the same length and same count of zero's and one's

    Its corresponding ABXO sequence contains only A,B,X,or O. The operation is character-wise.
    For each index i, ABXOseq[i] is "O" if both of u[i] and v[i] are zero; is "X" if both are one,
    "A" if only u[i] is zero, and "B" if only v[i] is zero.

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

    Each character maps character-wise: "O" → (0,0), "X" → (1,1), "A" → (0,1), "B" → (1,0).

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


def starter_finder_ABseq(ABseq: str) -> Tuple[str, int]:
    """
    Find the starter index in an AB sequence and return its cyclic shift.

    The starter is an index such that, when reading onward from that position (cyclically),
    every prefix has at least as many A's as B's.

    Args:
        ABseq: An AB-sequence

    Returns:
        A tuple (shifted, start_index) where shifted is the cyclic rotation of ABseq
        beginning at start_index, and start_index is the position of the starter in
        the original string.

    Example:
        >>> starter_finder_ABseq("BAAB")
        ('AABB', 1)
    """
    assert_ABseq(ABseq)

    cntr = 0
    cntr_list = []

    for letter in ABseq:
        cntr += 1 if letter == "A" else -1
        cntr_list.append(cntr)

    start_index = (cntr_list.index(min(cntr_list)) + 1) % len(ABseq)

    return ABseq[start_index:] + ABseq[0:start_index], start_index


def ABXseq_to_ABXseqST(ABX_seq: str) -> Tuple[str, int]:
    """
    Given an ABX-sequence, shift it so that the starter is at the beginning.

    The starter is an index such that, when reading cyclically onward from that position and
    expanding each "X" to "BA" (except "X" at the first position, which expands to "A" with
    "B" appended at the end of the AB-sequence), every prefix has at least as many A's as B's.

    Args:
        ABX_seq: an ABX-sequence.

    Returns:
        A tuple (shifted, start_index) where shifted is the cyclic rotation of ABX_seq
        beginning at start_index, and start_index is the position of the starter in
        the original sequence.

    Example:
        >>> ABXseq_to_ABXseqST("ABX")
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
    _, AB_start_ind = starter_finder_ABseq(ABseq)

    ABX_start_ind = mapAB_ABX[AB_start_ind]
    return ABX_seq[ABX_start_ind:] + ABX_seq[:ABX_start_ind], ABX_start_ind


def ABXseqST_get_interval(ABXseqST: str) -> List[Tuple[int, int]]:
    """
    Return the non-nesting interval matching of an ABX-seq with a starter at the beginning.

    Each interval (start, end) pairs a position carrying 'A' or 'X' with a position carrying
    'B' or 'X': every 'A' opens exactly one interval, every 'B' closes exactly one interval,
    and every 'X' simultaneously closes one interval and opens another. No interval is strictly
    contained inside another. The list is sorted by ending position.

    Args:
        ABXseqST: an ABX-seq with a starter at the beginning.

    Returns:
        A list of (start, end) index pairs representing the interval matching.

    Example:
        >>> ABXseqST_get_interval("XAB")
        [(0, 2), (1, 3)]
    """
    assert_ABXseq(ABXseqST)
    assert_seqST(ABXseqST)

    n = len(ABXseqST)
    output = []
    start_queue = deque()

    for i in range(n):
        if i == 0:
            start_queue.append(i)
        else:
            if ABXseqST[i] in ["B", "X"]:
                start = start_queue.popleft()
                output.append((start, i))

            if ABXseqST[i] in ["A", "X"]:
                start_queue.append(i)

    if ABXseqST[0] == "X":
        start = start_queue.popleft()
        output.append((start, n))

    return output


def insert_negative_interval_solver(n: int, intervals) -> List[int]:
    """
    Solve for the O-insertion counts (possibly negative) such that each interval contains 0 characters.

    Args:
        n: length of the output list.
        intervals: non-nesting interval matching sorted by ending position.

    Returns:
        A list of n integers where entry i is the number of O's to insert before position i.
        Values may be negative; combine with insert_normalizer_interval_solver to get a valid
        non-negative solution.

    Example:
        >>> insert_negative_interval_solver(4, [(0, 3)])
        [0, 0, 0, -2]
    """
    assert_intervals(intervals)
    output: List[int] = [0] * n
    output[0] = 0
    cur_interval_ind = 0
    for seq_ind in range(1, n):
        start, end = intervals[cur_interval_ind]

        if seq_ind == end:
            output[seq_ind] = -sum(output[start + 1 : end]) - (end - start - 1)
            cur_interval_ind += 1
            if cur_interval_ind >= len(intervals):
                break

    return output


def insert_normalizer_interval_solver(
    n: int, intervals: List[Tuple[int, int]]
) -> List[List[int]]:
    """
    For each index i in 0..n-1, solve for an O-insertion with a forced positive entry at i and exactly 1 O per interval.

    Args:
        n: number of insertion positions; one solution vector is produced per index.
        intervals: non-nesting interval matching sorted by ending position.

    Returns:
        A list of n insertion vectors (each of length n). The i-th vector has a positive
        entry at index i and satisfies the constraint that each interval contains exactly 1 O.

    Example:
        >>> insert_normalizer_interval_solver(4, [(0, 3)])
        [[1, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    """
    assert intervals

    output = []
    for positive_ind in range(n):
        insertion = [0] * n
        insertion[positive_ind] = 1

        left_most = positive_ind
        right_most = positive_ind

        for interval in intervals:
            start, end = interval
            if right_most <= start:
                insertion[end] += 1
                right_most = end

        for interval in intervals[::-1]:

            start, end = interval
            if end < left_most:
                insertion[start + 1] += 1
                left_most = start + 1

        output.append(insertion)
    return output


def ABXseqST_insertion_solver(ABXseqST: str) -> Tuple[str, int]:
    """
    Insert O's into an ABX-seq with starter at the beginning to produce a valid ABXO-seq with starter at the beginning, and return the jump length.

    Extends insert_negative_interval_solver to guarantee non-negative insertion counts by
    adding multiples of normalizer vectors. The jump length is described in th epaper.

    Args:
        ABXseqST: an ABX-seqST.

    Returns:
        A tuple (result, jump) where result is the ABXO-seqST with O's inserted.

    Example:
        >>> ABXseqST_insertion_solver("AABXB")
        ('AABXOB', 2)
    """
    assert_ABXseq(ABXseqST)
    assert_seqST(ABXseqST)
    intervals = ABXseqST_get_interval(ABXseqST)
    n = len(ABXseqST)

    base = np.array(insert_negative_interval_solver(n + 1, intervals))
    normalizer = np.array(insert_normalizer_interval_solver(n + 1, intervals))

    jump = 1

    positive_insertion = base.copy()

    for ind in range(n + 1):
        cur_insert = positive_insertion[ind]
        if cur_insert < 0:
            positive_insertion -= cur_insert * normalizer[ind]
            jump -= cur_insert

    new_str = []
    for ind in range(n):
        new_str.extend(["O"] * positive_insertion[ind])
        new_str.append(ABXseqST[ind])
    new_str.extend(["O"] * positive_insertion[n])

    return "".join(new_str), int(jump)


def ABXseq_solver(ABXseq: str) -> Tuple[str, int]:
    """
    Insert O's into an ABX-sequence to produce a valid ABXO-sequence, and return the jump length.

    Same as ABXseqST_insertion_solver but the starter need not be at the beginning. Internally
    shifts to the starter, solves, then rotates the result back to match the original starting position.

    Args:
        ABXseq: an ABX-sequence.

    Returns:
        A tuple (result, jump) where result is the ABXO-sequence with O's inserted, and
        jump is the number of O's inserted (reading step size).

    Example:
        >>> ABXseq_solver("BAXAB")
        ('BAOXAB', 2)
    """
    assert_ABXseq(ABXseq)
    ABXseqST, start_ind = ABXseq_to_ABXseqST(ABXseq)
    valid_ABXseqST, jump = ABXseqST_insertion_solver(ABXseqST)
    corresponding_start_ind = len(valid_ABXseqST)
    cntr = 0
    while cntr < start_ind:
        corresponding_start_ind -= 1
        if valid_ABXseqST[corresponding_start_ind] != "O":
            cntr += 1

    valid_ABXseq = (
        valid_ABXseqST[corresponding_start_ind:]
        + valid_ABXseqST[:corresponding_start_ind]
    )

    return valid_ABXseq, jump


def ABXOseq_solver(ABXOseq: str) -> Tuple[str, int]:
    """
    Insert O's into an ABXO-sequence to produce a valid ABXO-sequence, and return the jump length.

    Same as ABXseq_solver but accepts an ABXO-sequence as input. The existing O's are stripped
    before solving and redistributed uniformly around the result.

    Args:
        ABXOseq: an ABXO-sequence.

    Returns:
        A tuple (result, jump) where result is the output ABXO-sequence with O's inserted, and
        jump is the reading step size.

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
        valid_ABXseq, jump = ABXseq_solver(ABXseq)
    else:
        valid_ABXseq, jump = "", 0
    valid_ABXOseq = []

    if len(valid_ABXseq) != 0:
        valid_ABXOseq.extend(["O"] * max_consecutive_zero)
        for letter in valid_ABXseq:
            valid_ABXOseq.append(letter)
            valid_ABXOseq.extend(["O"] * 2 * max_consecutive_zero)
        for _ in range(max_consecutive_zero):
            valid_ABXOseq.pop()
    else:
        valid_ABXOseq.extend(["O"] * max_consecutive_zero)

    valid_ABXOseq = "".join(valid_ABXOseq)
    return valid_ABXOseq, jump * (2 * max_consecutive_zero + 1)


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
    valid_ABXOseq, jump = ABXOseq_solver(ABXOseq)
    u1, v1 = decoder(valid_ABXOseq)
    n = len(u1)
    offset = ((-jump % n) + n) % n

    return u1, v1, offset
