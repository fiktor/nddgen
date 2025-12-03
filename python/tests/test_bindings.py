import unittest

import numpy as np

import nddgen


class TestBindings(unittest.TestCase):
    def test_round_trip(self):
        paulis = ["IXYZ", "ZZZZ", "YYYY"]
        vec = nddgen.strings_to_upauli(paulis)
        arr = np.asarray(vec, dtype=np.uint64)
        self.assertEqual(arr.shape, (len(paulis), 4))
        self.assertTrue(np.all(arr[:, 2:] >= 0))  # smoke test the view

        restored = nddgen.upauli_to_strings(vec, len(paulis[0]))
        self.assertEqual(restored, paulis)

    def test_bit_ordering(self):
        pauli = "X" + "I" * 3
        vec = nddgen.strings_to_upauli([pauli])
        arr = np.asarray(vec, dtype=np.uint64)
        # Highest bit corresponds to pauli[0]; for n=4 it is bit 3 => in upper nibble.
        expected_x_mask = 0b1000
        self.assertEqual(arr[0, 0] & expected_x_mask, expected_x_mask)

    def test_complete_symplectic_basis(self):
        partial = ["XIII", "IXII"]
        basis = nddgen.complete_symplectic_basis(partial)
        n = len(partial[0])
        self.assertEqual(len(basis), 2 * n)
        # First k vectors are unchanged.
        self.assertEqual(basis[: len(partial)], partial)

        packed = nddgen.strings_to_upauli(basis)
        xs = [p.x for p in packed]
        zs = [p.z for p in packed]

        def omega_idx(i, j):
            return ((xs[i] & zs[j]) ^ (zs[i] & xs[j])).bit_count() & 1

        vs = basis[:n]
        ws = basis[n:]
        for i in range(n):
            for j in range(n):
                self.assertEqual(omega_idx(i, j), 0)
                self.assertEqual(omega_idx(n + i, n + j), 0)
                self.assertEqual(omega_idx(i, n + j), 1 if i == j else 0)


if __name__ == "__main__":
    unittest.main()
