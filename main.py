from typing import Tuple, List
from util import *
from collections import deque
import numpy as np


def starter_finder_ABseq(seq: str) -> Tuple[str, int]:
    assert_ABseq(seq)

    cntr = 0
    cntr_list = []

    for letter in seq:
        cntr += 1 if letter == "A" else -1
        cntr_list.append(cntr)

    start_index = (cntr_list.index(min(cntr_list)) + 1) % len(seq)

    return seq[start_index:] + seq[0:start_index], start_index


# def get_intervals_ABseq(seq: str) -> List[Tuple[int, int]]:
#     assert_ABseq_initial_starter(seq)

#     n = len(seq)
#     output = []
#     queue = deque()
#     for i in range(n):
#         if seq[i] == "A":
#             queue.append(i)
#         if seq[i] == "B":
#             ind = queue.popleft()
#             output.append((ind, i))

#     return output


def insert_negative_interval_solver(n: int, intervals) -> List[int]:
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
                left_most = start

        output.append(insertion)
    return output


# def ABseqST_insertion_solver(seq: str) -> Tuple[str, int]:
#     assert_ABseq_initial_starter(seq)
#     intervals = get_intervals_ABseq(seq)
#     n = len(seq)
#     base = np.array(insert_negative_interval_solver(n, intervals))
#     normalizer = np.array(insert_normalizer_interval_solver(n, intervals))

#     n = len(seq)
#     jump = 1

#     positive_insertion = base.copy()

#     for ind in range(n):
#         cur_insert = positive_insertion[ind]
#         if cur_insert < 0:
#             positive_insertion -= cur_insert * normalizer[ind]
#             jump -= cur_insert

#     new_str = []
#     for ind in range(n):
#         new_str.extend(["O"] * positive_insertion[ind])
#         new_str.append(seq[ind])

#     return "".join(new_str), jump


# def ABseq_solver(seq: str) -> Tuple[str, int]:
#     first_start_seq, start_ind = starter_finder_ABseq(seq)

#     valid_first_start_seq, jump = ABseqST_insertion_solver(first_start_seq)
#     valid_ABseq = (
#         valid_first_start_seq[-start_ind:] + valid_first_start_seq[:-start_ind]
#     )

#     return valid_ABseq, -jump


def encoder(U: str, V: str) -> str:
    assert assert_compatible_binary(U, V)

    new_seq = []
    for i in range(len(U)):
        if U[i] == "0" and V[i] == "0":
            new_seq.append("O")
        elif U[i] == "1" and V[i] == "1":
            new_seq.append("X")
        elif U[i] == "0" and V[i] == "1":
            new_seq.append("A")
        elif U[i] == "1" and V[i] == "0":
            new_seq.append("B")
    return "".join(new_seq)


def decoder(seq: str) -> Tuple[str, str]:
    assert_valid_ABXO_seq(seq)
    U = []
    V = []

    for letter in seq:
        if letter == "O":
            U.append("0")
            V.append("0")

        if letter == "X":
            U.append("1")
            V.append("1")

        if letter == "A":
            U.append("0")
            V.append("1")

        if letter == "B":
            U.append("1")
            V.append("0")

    return "".join(U), "".join(V)


def ABXseq_to_ABXseqST(ABX_seq: str) -> Tuple[str, int]:
    
    assert_ABXseq(ABX_seq)
    AB_seq = []
    mapAB_ABX = []
    for ABX_ind, letter in enumerate(ABX_seq):
        if letter == "X":
            AB_seq.extend(["B","A"])
            mapAB_ABX.extend([ABX_ind, ABX_ind])
        else:
            AB_seq.append(letter)
            mapAB_ABX.append(ABX_ind)
    
    ABseq = "".join(AB_seq)
    ABseqST, AB_start_ind = starter_finder_ABseq(ABseq)

    ABX_start_ind = mapAB_ABX[AB_start_ind]
    return ABX_seq[ABX_start_ind:] + ABX_seq[:ABX_start_ind], ABX_start_ind

def ABXseqST_get_interval(ABXseqST: str) -> List[Tuple[int,int]]:
    assert_ABXseqST(ABXseqST)

    n = len(ABXseqST)
    output = []
    start_queue = deque()
    
    for i in range(n):
        if i == 0:
            start_queue.append(i)
        else:
            if ABXseqST[i] in ["B","X"]:
                start = start_queue.popleft()
                output.append((start, i))

            if ABXseqST[i] in ["A","X"]:
                start_queue.append(i)
    
    if ABXseqST[0] == "X":
        start = start_queue.popleft()
        output.append((start, n))

    return output

def ABXseqST_insertion_solver(ABXseqST: str) -> Tuple[str, int]:
    assert_ABXseqST(ABXseqST)
    intervals = ABXseqST_get_interval(ABXseqST)
    n = len(ABXseqST)

    base = np.array(insert_negative_interval_solver(n+1, intervals))
    normalizer = np.array(insert_normalizer_interval_solver(n+1, intervals))

    jump = 1

    positive_insertion = base.copy()

    for ind in range(n+1):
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
    ABXseqST, start_ind = ABXseq_to_ABXseqST(ABXseq)

    valid_ABXseqST, jump = ABXseqST_insertion_solver(ABXseqST)


    corresponding_start_ind = len(valid_ABXseqST)
    cntr = 0
    while cntr <= start_ind:
        corresponding_start_ind -= 1
        if valid_ABXseqST[corresponding_start_ind] != "O":
            cntr += 1
        

    valid_ABXseq = (
        valid_ABXseqST[-corresponding_start_ind:] + valid_ABXseqST[:-corresponding_start_ind]
    )

    return valid_ABXseq, jump

def ABXOseq_solver(ABXOseq: str) -> Tuple[str, int]:
    max_consecutive_O = 0
    ABXseq = []
    cntr = 0
    for letter in ABXOseq:
        if letter == "O":
            cntr += 1
        else:
            max_consecutive_O = max(max_consecutive_O, cntr)
            cntr = 0
            ABXseq.append(letter)
    ABXseq = "".join(ABXseq)
    valid_ABXseq, jump = ABXseq_solver(ABXseq)
    valid_ABXOseq = []
    for letter in valid_ABXseq:
        valid_ABXOseq.append(letter)
        valid_ABXOseq.extend(["O"] * max_consecutive_O)
    valid_ABXOseq = "".join(valid_ABXOseq)

    return valid_ABXOseq, jump * (max_consecutive_O+1)

def cyclic_equalizer(U: str, V: str) -> Tuple[str, str, int]:
    ABXOseq = encoder(U,V)
    valid_ABXOseq, jump = ABXOseq_solver(ABXOseq)
    U1,V1 = decoder(valid_ABXOseq)
    return U1, V1, -jump



ABXOseq = "ABOXOOAB"
valid_ABXOseqST, jump = ABXOseq_solver(ABXOseq)
U,V = decoder(valid_ABXOseqST)
assert_cyclic_with_offset(U,V, -jump)