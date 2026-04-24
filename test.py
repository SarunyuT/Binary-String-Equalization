import pytest
from asserts import *
from tools import *
import random


def test_simultaneous_insertion_pos():
    test_suit = [
        ("01", "10", "001", "010"),
        ("01", "10", "0011", "0101"),
        ("101", "011", "101", "011"),
    ]
    for u, v, u1, v1 in test_suit:
        assert_simultaneous_insertion(u, v, u1, v1)


def test_simultaneous_insertion_neg():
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
    assert_cyclic("10110", "11010")
    assert_cyclic("11100", "11100")
    assert_cyclic("00101", "01010")


def test_cyclic_neg():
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
        assert_seqST(new_seq)
        assert_cyclic_with_offset(seq, new_seq, -ind)


def test_begin_starter_neg():
    for seq in ["ABBAAB", "AB", "BA", "BBAAAABABB"]:
        new_seq, ind = starter_finder_ABseq(seq)
        noise = random.choice([-1, 1])

        with pytest.raises(AssertionError):
            assert_seqST("ABB" + new_seq + "AAB")

        with pytest.raises(AssertionError):
            assert_cyclic_with_offset(seq, new_seq, -ind + noise)


def test_interval_pos():
    for seq in ["ABAABB", "AB", "AABAABBABB"]:
        intervals = ABXseqST_get_interval(seq)
        assert_intervals(intervals)
    assert_intervals([(0, 1), (2, 4), (3, 5)])


def test_interval_neg():
    with pytest.raises(AssertionError):
        assert_intervals([(0, 1), (2, 3), (0, 5)])
    with pytest.raises(AssertionError):
        assert_intervals([(0, 1), (2, 5), (3, 4)])
    with pytest.raises(AssertionError):
        assert_intervals([(0, 0)])
    with pytest.raises(AssertionError):
        assert_intervals([(1, 0)])


def test_ABX_solver():
    for ABXseq in ["AAXAXXBXBABB", "ABXAB"]:
        valid_ABXseqST, jump = ABXseq_solver(ABXseq)
        U, V = decoder(valid_ABXseqST)
        assert_cyclic(U, V)
        assert_cyclic_with_offset(U, V, -jump)


def test_compatible_binary_pos():
    assert_compatible_binary("11000", "00101")
    assert_compatible_binary("0", "0")
    assert_compatible_binary("10", "01")
    assert_compatible_binary("101", "101")
    assert_compatible_binary("1010", "1001")


def test_compatible_binary_neg():
    with pytest.raises(AssertionError):
        assert_compatible_binary("110001", "001010")
    with pytest.raises(AssertionError):
        assert_compatible_binary("01", "00")
    with pytest.raises(AssertionError):
        assert_compatible_binary("1", "0")
    with pytest.raises(AssertionError):
        assert_compatible_binary("1001", "1011")


def test_equalizability_1():
    u = ""
    v = ""
    u1, v1, offset = cyclic_equalizer(u, v)
    assert_valid_equalization(u, v, u1, v1)
    assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_2():
    for u, v in generate_u_v(1):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_3():
    for u, v in generate_u_v(2):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_4():
    for u, v in generate_u_v(3):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_5():
    for u, v in generate_u_v(4):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_6():
    for N in range(5, 11):
        for u, v in generate_u_v(N):
            u1, v1, offset = cyclic_equalizer(u, v)
            assert_valid_equalization(u, v, u1, v1)
            assert_cyclic_with_offset(u1, v1, offset)


def test_equalizability_7():
    for u, v in generate_u_v(11):
        u1, v1, offset = cyclic_equalizer(u, v)
        assert_valid_equalization(u, v, u1, v1)
        assert_cyclic_with_offset(u1, v1, offset)
