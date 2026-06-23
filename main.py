"""
Usage example: run cyclic_equalizer on a sample pair of compatible binary strings
and print the equalized output with the original index pointer and cyclic offset.
"""

from equalization import cyclic_equalizer
from util import original_index_pointer
from asserts import (
    assert_compatible_equalization,
    assert_cyclic_with_offset,
    assert_compatible_binary,
)

u = "1101100"
v = "0110101"
assert_compatible_binary(u, v)

u1, v1, offset = cyclic_equalizer(u, v)
print(u1)
print(v1)

assert_compatible_equalization(u, v, u1, v1)
assert_cyclic_with_offset(u1, v1, offset)

print(original_index_pointer(u, v, u1, v1))
print("offset is", offset)
