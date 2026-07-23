# 0-Cyclic Equalizability of Binary Words Characterized by Hamming Weight

Implementation of the constructive proof from the paper of the same name.

## Main Theorem

Two binary words of equal length are **0-cyclically equalizable** if and only if they have the same **Hamming weight**.

Two words are 0-cyclically equalizable when 0s can be inserted simultaneously at matching positions in both words so that the results are cyclic shifts of each other. Necessity (equal Hamming weight is required) is immediate. This code implements the sufficiency direction: a constructive explicit insertion.

## Construction

### Stage 0 — Encoding (Definition 6, Theorem 4)

Encode the pair $(w_1, w_2)$ as a single word over $\{A, B, X, O\}$:

| $w_1^{(i)}$ | $w_2^{(i)}$ | letter |
|:-----------:|:-----------:|:------:|
| 0 | 1 | A |
| 1 | 0 | B |
| 1 | 1 | X |
| 0 | 0 | O |

Equal Hamming weight becomes $|s|_A = |s|_B$ (an ABXO-sequence), inserting a 0 into both words becomes inserting O, and $w_2$ being a cyclic shift of $w_1$ with offset $d$ becomes the sequence being **shift-compatible** with offset $-d$. The problem reduces to: given an ABXO-sequence, insert O's to make it shift-compatible.

### Stage 1 — AB-sequences (Theorem 8)

1. **Rotate to a valley** (`valley_finder_ABseq`): find an index where every cyclic prefix has at least as many A's as B's (Definition 9, Lemma 1), and rotate the sequence to start there.
2. **Build interleaving arcs** (`ABXseqV_get_arcs`): pair the $k$-th A with the $k$-th B, producing a sequence of interleaving arcs (Algorithm 1, Theorem 5).
3. **Insert O's** (`ABXseqV_insertion_solver`): solve the linear system from Theorem 7 — find a particular solution $b'$ with $d=0$ (`particular_arc_solver`) and homogeneous solutions with one O per arc (`homogeneous_arc_solver`), then combine them to a non-negative solution. The common arc length $d$ becomes the shift offset.

### Stage 2 — ABX-sequences (Theorem 10)

Expand each X to the pair BA (`ABXseq_to_ABXseqV`), run the AB-sequence construction, then contract the BA pairs back to X. No O is inserted between a BA pair, so the contraction is always valid (see the proof of Theorem 10).

### Stage 3 — ABXO-sequences (Theorem 11)

Let $\ell_O$ be the length of the longest run of O in $s$ (`max_consecutive_zero` in code). Strip all O's, equalize the remaining ABX-sequence with offset $d$, then reinsert copies of O around every character.

The paper (Theorem 11) first rotates $s$ to start with a non-O letter and reinserts $\ell_O$ copies of O after every character, giving offset $(\ell_O + 1) \times d$. The code skips the rotation: it instead reinserts $2\ell_O$ copies of O between consecutive characters ($\ell_O$ at each end), giving offset $(2\ell_O + 1) \times d$. Both constructions accommodate the original O-runs.

## Modules

| File | Contents |
|------|----------|
| `equalization.py` | Full pipeline: `encoder`, `decoder`, all solver stages, `cyclic_equalizer` |
| `asserts.py` | Assertion helpers for each sequence type, arc lists, and equalization correctness |
| `util.py` | `generate_u_v` (enumerate compatible pairs), `original_index_pointer` |
| `test.py` | Pytest suite covering all stages from AB-sequences through full equalizability |
| `main.py` | Usage example |

## Usage

```
python main.py 1101100 0110101
```

Or import directly:

```python
from equalization import cyclic_equalizer

u1, v1, offset = cyclic_equalizer("1101100", "0110101")
# u1 and v1 are 0-cyclically equalized: v1 == rotate(u1, offset)
```

Run the test suite:

```
pytest test.py
```

## Complexity

For AB-sequences, the constructive bound on the output length is $O(n^3 \cdot 2^{n/2})$ (Remark 2); the ABX and ABXO stages increase this by polynomial factors. The paper also proves a stronger, less constructive $O(n^4)$ bound (Remark 3, Appendix A), which this code does not implement. Whether these bounds are tight is left open (Problem 1).
