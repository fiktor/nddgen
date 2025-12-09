"""
NDDGen - generation of operators for Normalizer Dynamical Decoupling based on the code.

## Unsigned Pauli strings
Most of the data consumed and produced by this code is a list of unsigned Pauli strings
like ["XXXX", "XXII", "ZZZZ"]. There are 3 ways this data can be represented:
* List of strings: `["XXXX", "YYII", "ZZZZ"]`. Their length is $n=4$ --- the number of qubits.
  All strings are of the same length and use characters "IXYZ".
* `std::vector<Upauli128>` --- representation used on C++ side ($n$ should be provided separately).
  Pauli strings of length ``n`` are encoded as bitmasks ``(x, z)``. Bit ``j`` of
  ``x`` and ``z`` corresponds to the character ``s[n - j - 1]`` of the original
  string, with the mapping I -> (0, 0), X -> (1, 0), Z -> (0, 1), Y -> (1, 1).
* On Python side, this `std::vector` can be viewed via
  np.view with shape `(l, 4)` and `dtype=np.uint64`.
"""

from .nddgen_cpp import (
    Upauli128,
    UpauliVector,
    complete_symplectic_basis,
    gen_ndd,
    find_w1_lops,
    strings_to_upauli,
    upauli_to_strings,
)

from .arian_ndd_task import (
    parse_arian_ndd_task,
    preprocess_arian_ndd_task,
    postprocess_arian_ndd)

__all__ = [
    "Upauli128",
    "UpauliVector",
    "complete_symplectic_basis",
    "gen_ndd",
    "find_w1_lops",
    "strings_to_upauli",
    "upauli_to_strings",
    "parse_arian_ndd_task",
    "preprocess_arian_ndd_task",
    "postprocess_arian_ndd"
]
