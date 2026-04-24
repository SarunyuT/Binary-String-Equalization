"""
Will write
"""

from typing import Tuple, List, Generator
from collections import deque
import numpy as np
from asserts import *
from itertools import combinations, product


def encoder(u: str, v: str) -> str:
    """
    Will write
    """
    assert_compatible_binary(u, v)

    new_seq = []
    for i in range(len(u)):
        if u[i] == "0" and v[i] == "0":
            new_seq.append("O")
        elif u[i] == "1" and v[i] == "1":
            new_seq.append("X")
        elif u[i] == "0" and v[i] == "1":
            new_seq.append("A")
        elif u[i] == "1" and v[i] == "0":
            new_seq.append("B")
    return "".join(new_seq)


def decoder(seq: str) -> Tuple[str, str]:
    """
    Will write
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
    Will write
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
    Will areite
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


def insert_negative_interval_solver(n: int, intervals) -> List[int]:
    """
    Will write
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
    Will write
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


def ABXseqST_get_interval(ABXseqST: str) -> List[Tuple[int, int]]:
    """
    Will write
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


def ABXseqST_insertion_solver(ABXseqST: str) -> Tuple[str, int]:
    """
    Will write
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

    return "".join(new_str), jump


def ABXseq_solver(ABXseq: str) -> Tuple[str, int]:
    """
    Will write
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
    Will write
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
    Will write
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


def generate_u_v(n: int) -> Generator[Tuple[str, str]]:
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


def original_index(u: str, v: str, u1: str, v1: str) -> str:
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
