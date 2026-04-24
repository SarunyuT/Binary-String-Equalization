from typing import List, Tuple

def assert_simultaneous_insertion(A0: str, B0:str, A1: str, B1: str)-> None:
    assert len(A0) == len(B0) and len(A1) == len(B1)
    
    ind = 0
    for a,b in zip(A1,B1):
        if ind >= len(A0):
            break
        if a == A0[ind] and b == B0[ind]:
            ind += 1
    assert ind == len(A0)


def assert_cyclic_with_offset(A: str,B: str, offset: int) -> None:
    assert isinstance(A, str) and isinstance(B, str)
    n = len(A)
    assert len(B) == n
    offset = offset % n

    for i in range(n):
        assert A[i] == B[(i+offset) % n]
    return

def assert_cyclic(A: str, B: str) -> None:
    assert isinstance(A, str) and isinstance(B, str)
    n = len(A)
    assert len(B) == n

    is_cyclic = False
    for i in range(n):
        try:
            assert_cyclic_with_offset(A,B,i)
            is_cyclic = True
            break
        except:
            pass
    assert is_cyclic

def assert_ABseq(seq: str) -> None:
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

def assert_ABseq_initial_starter(seq: str) -> None:
    assert_ABseq(seq)
    cntr = 0
    for letter in seq:
        if letter == "A":
            cntr += 1
        elif letter == "B":
            cntr -= 1
        assert cntr >= 0

def assert_ABXseqST(seq: str) -> None:
    assert_ABXseq(seq)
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

def assert_intervals(seq: str, intervals: List[Tuple[int,int]])->None:
    assert_ABseq(seq)
    n = len(seq)
    start_cu = -1
    end_cu = -1
    for interval in intervals:
        assert len(interval) == 2
        start,end = interval
        assert end > end_cu 
        assert start > start_cu
        assert seq[start] == "A" and seq[end] == "B"

        end_cu = end
        start_cu = start
    return

def assert_insert_zero_ABseq_solver(seq: str, intervals: List[Tuple[int,int]], insertion: List[int]) -> None:
    assert_ABseq(seq)
    assert_intervals(seq, intervals)

    for interval in intervals:
        start,end = interval
        assert sum(insertion[start+1:end+1]) == 0
        
    return

def assert_compatible_binary(U: str, V: str) -> None:
    assert isinstance(U,str) and isinstance(V, str)

    for letter in U:
        assert letter in ["0", "1"]

    for letter in V:
        assert letter in ["0", "1"]

    assert len(U) == len(V)
    assert U.count("1") == V.count("1")

def assert_valid_ABXO_seq(seq: str) -> None:
    assert isinstance(seq,str)

    for letter in seq:
        assert letter in ["A", "B", "X", "O"]
    