"""
Run cyclic_equalizer on a pair of compatible binary strings.

Usage:
    python main.py <u> <v>

Example:
    python main.py 1101100 0110101
"""

import argparse
from equalization import cyclic_equalizer
from util import original_index_pointer
from asserts import (
    assert_compatible_equalization,
    assert_cyclic_with_offset,
    assert_compatible_binary,
)

parser = argparse.ArgumentParser(description="0-cyclically equalize two binary words.")
parser.add_argument("u", help="first binary word (e.g. 1101100)")
parser.add_argument("v", help="second binary word, must have the same Hamming weight as u")
args = parser.parse_args()

u, v = args.u, args.v
assert_compatible_binary(u, v)

u1, v1, offset = cyclic_equalizer(u, v)

assert_compatible_equalization(u, v, u1, v1)
assert_cyclic_with_offset(u1, v1, offset)

print(u1)
print(v1)
print(original_index_pointer(u, v, u1, v1))
print("offset:", offset)
