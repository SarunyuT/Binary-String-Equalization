"""
Pytest test suite for the cyclic equalization pipeline.
"""

import pytest
from asserts import *
from equalization import *
from util import *
import random


def test_simultaneous_insertion_pos():
    """Valid simultaneous insertions pass without error."""
    test_suit = [
        ("01", "10", "001", "010"),
        ("01", "10", "0011", "0101"),
        ("101", "011", "101", "011"),
    ]
    for u, v, u1, v1 in test_suit:
        assert_simultaneous_insertion(u, v, u1, v1)


def test_simultaneous_insertion_neg():
    """Invalid simultaneous insertions raise AssertionError."""
    test_suit = [
        ("01", "10", "001", "001"),
        ("01", "10", "0111", "0101"),
        ("101", "011", "100", "011"),
    ]
    for u, v, u1, v1 in test_suit:
        with pytest.raises(AssertionError):
            print(u, v, u1, v1)
            assert_simultaneous_insertion(u, v, u1, v1)


def test_cyclic_pos():
    """Valid cyclic rotations pass without error."""
    assert_cyclic("10110", "11010")
    assert_cyclic("11100", "11100")
    assert_cyclic("00101", "01010")


def test_cyclic_neg():
    """Non-cyclic pairs raise AssertionError."""
    with pytest.raises(AssertionError):
        assert_cyclic("01110", "11010")
    with pytest.raises(AssertionError):
        assert_cyclic("010", "0100")
    with pytest.raises(AssertionError):
        assert_cyclic("01000", "01100")


def test_AB_seq_pos():
    """Valid AB-sequences pass without error."""
    assert_ABseq("ABBABA")
    assert_ABseq("BBAAABABAB")
    assert_ABseq("AB")


def test_AB_seq_neg():
    """Invalid AB-sequences raise AssertionError."""
    with pytest.raises(AssertionError):
        assert_ABseq("ABBAB")
    with pytest.raises(AssertionError):
        assert_ABseq("A")
    with pytest.raises(AssertionError):
        assert_ABseq("BBBABB")


def test_begin_starter_pos():
    """starter_finder_ABseq returns a valid seqST that is a cyclic rotation of the input."""
    for seq in ["ABBAAB", "AB", "BA", "BBAAAABABB"]:
        new_seq, ind = starter_finder_ABseq(seq)
        assert_seqST(new_seq)
        assert_cyclic_with_offset(seq, new_seq, -ind)


def test_begin_starter_neg():
    """Corrupted seqST or wrong offset raises AssertionError."""
    for seq in ["ABBAAB", "AB", "BA", "BBAAAABABB"]:
        new_seq, ind = starter_finder_ABseq(seq)
        noise = random.choice([-1, 1])

        with pytest.raises(AssertionError):
            assert_seqST("ABB" + new_seq + "AAB")

        with pytest.raises(AssertionError):
            assert_cyclic_with_offset(seq, new_seq, -ind + noise)


def test_interval_pos():
    """Valid interval lists pass without error."""
    for seq in ["ABAABB", "AB", "AABAABBABB"]:
        intervals = ABXseqST_get_interval(seq)
        assert_intervals(intervals)
    assert_intervals([(0, 1), (2, 4), (3, 5)])


def test_interval_neg():
    """Invalid interval lists raise AssertionError."""
    with pytest.raises(AssertionError):
        assert_intervals([(0, 1), (2, 3), (0, 5)])
    with pytest.raises(AssertionError):
        assert_intervals([(0, 1), (2, 5), (3, 4)])
    with pytest.raises(AssertionError):
        assert_intervals([(0, 0)])
    with pytest.raises(AssertionError):
        assert_intervals([(1, 0)])


def test_ABX_solver():
    """ABXseq_solver produces a valid ABXO-sequence whose decoded strings are cyclic with the correct offset."""
    for ABXseq in ["AAXAXXBXBABB", "ABXAB"]:
        valid_ABXseqST, jump = ABXseq_solver(ABXseq)
        U, V = decoder(valid_ABXseqST)
        assert_cyclic(U, V)
        assert_cyclic_with_offset(U, V, -jump)


def test_compatible_binary_pos():
    """Valid compatible binary string pairs pass without error."""
    assert_compatible_binary("11000", "00101")
    assert_compatible_binary("0", "0")
    assert_compatible_binary("10", "01")
    assert_compatible_binary("101", "101")
    assert_compatible_binary("1010", "1001")


def test_compatible_binary_neg():
    """Incompatible binary string pairs raise AssertionError."""
    with pytest.raises(AssertionError):
        assert_compatible_binary("110001", "001010")
    with pytest.raises(AssertionError):
        assert_compatible_binary("01", "00")
    with pytest.raises(AssertionError):
        assert_compatible_binary("1", "0")
    with pytest.raises(AssertionError):
        assert_compatible_binary("1001", "1011")


def test_equalizability_1():
    """cyclic_equalizer produces a valid equalization for empty strings."""
    u = ""
    v = ""
    u1, v1, offset = cyclic_equalizer(u, v)
    assert_valid_equalization(u, v, u1, v1)
    assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_2():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 1."""
    for u, v in generate_u_v(1):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_3():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 2."""
    for u, v in generate_u_v(2):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_4():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 3."""
    for u, v in generate_u_v(3):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_5():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 4."""
    for u, v in generate_u_v(4):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_6():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 5 to 10."""
    for N in range(5, 11):
        for u, v in generate_u_v(N):
            u1, v1, offset = cyclic_equalizer(u, v)
            assert_valid_equalization(u, v, u1, v1)
            assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_7():
    """cyclic_equalizer produces a valid equalization for all compatible pairs of length 11."""
    for u, v in generate_u_v(11):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)
