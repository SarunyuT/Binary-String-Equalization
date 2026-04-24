import pytest
from util import *
from main import *
import random


def test_util_is_cyclic_pos():
    assert_cyclic("10110", "11010")
    assert_cyclic("11100", "11100")
    assert_cyclic("00101", "01010")


def test_util_is_cyclic_neg():
    with pytest.raises(AssertionError):
        assert_cyclic("01110", "11010")
    with pytest.raises(AssertionError):
        assert_cyclic("010", "0100")
    with pytest.raises(AssertionError):
        assert_cyclic("01000", "01100")


def test_AB_seq_pos():
    assert_ABseq("ABBABA")
    assert_ABseq("BBAAABABAB")
    assert_ABseq("AB")


def test_AB_seq_neg():
    with pytest.raises(AssertionError):
        assert_ABseq("ABBAB")
    with pytest.raises(AssertionError):
        assert_ABseq("A")
    with pytest.raises(AssertionError):
        assert_ABseq("BBBABB")


def test_begin_starter_pos():
    for seq in ["ABBAAB", "AB", "BA", "BBAAAABABB"]:
        new_seq, ind = starter_finder_ABseq(seq)
        assert_ABseq_initial_starter(new_seq)
        assert_cyclic_with_offset(seq, new_seq, -ind)


def test_begin_starter_neg():
    for seq in ["ABBAAB", "AB", "BA", "BBAAAABABB"]:
        new_seq, ind = starter_finder_ABseq(seq)
        noise = random.choice([-1, 1])

        with pytest.raises(AssertionError):
            assert_ABseq_initial_starter("ABB" + new_seq + "AAB")

        with pytest.raises(AssertionError):
            assert_cyclic_with_offset(seq, new_seq, -ind + noise)


def test_interval_pos():
    for seq in ["ABAABB", "AB", "AABAABBABB"]:
        intervals = get_intervals_ABseq(seq)
        assert_intervals(seq, intervals)
    assert_intervals("ABAABB", [(0, 1), (2, 4), (3, 5)])


def test_interval_neg():
    with pytest.raises(AssertionError):
        assert_intervals("ABAABB", [(0, 1), (2, 3), (4, 5)])
    with pytest.raises(AssertionError):
        assert_intervals("ABAABB", [(0, 1), (2, 5), (3, 4)])
    with pytest.raises(AssertionError):
        assert_intervals("AB", [(0, 0)])
    with pytest.raises(AssertionError):
        assert_intervals("AB", [(1, 0)])



def test_ABX_solver():
    for ABXseq in ["AAXAXXBXBABB", "ABXAB"]:
        valid_ABXseqST, jump = ABXseq_solver(ABXseq)
        U,V = decoder(valid_ABXseqST)
        assert_cyclic(U, V)
        assert_cyclic_with_offset(U, V, -jump)
