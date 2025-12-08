#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

#include "upauli.hpp"

#include <optional>
#include <stdexcept>

namespace py = pybind11;
using namespace nddgen;

using UpauliVector = std::vector<Upauli128>;

PYBIND11_MAKE_OPAQUE(UpauliVector);

namespace {

py::buffer_info make_upauli_buffer(Upauli128 &p) {
  auto *data = reinterpret_cast<std::uint64_t *>(&p);
  return py::buffer_info(data, sizeof(std::uint64_t),
                         py::format_descriptor<std::uint64_t>::format(), 1,
                         std::vector<py::ssize_t>{4},
                         std::vector<py::ssize_t>{
                             static_cast<py::ssize_t>(sizeof(std::uint64_t))});
}

py::buffer_info make_vector_buffer(UpauliVector &vec) {
  auto *data =
      vec.empty() ? nullptr : reinterpret_cast<std::uint64_t *>(vec.data());
  return py::buffer_info(
      data, sizeof(std::uint64_t),
      py::format_descriptor<std::uint64_t>::format(), 2,
      std::vector<py::ssize_t>{static_cast<py::ssize_t>(vec.size()),
                               static_cast<py::ssize_t>(4)},
      std::vector<py::ssize_t>{
          static_cast<py::ssize_t>(sizeof(Upauli128)),
          static_cast<py::ssize_t>(sizeof(std::uint64_t))});
}

} // namespace

std::vector<std::string>
py_complete_symplectic_basis(const std::vector<std::string> &partial,
                             std::optional<int> n, bool check) {
  if (partial.empty() && !n.has_value()) {
    throw std::invalid_argument(
        "Either provide a non-empty partial basis or specify n explicitly.");
  }
  if (n.has_value() && (n.value() <= 0 || n.value() > 128)) {
    throw std::invalid_argument("n must be in [1, 128]");
  }
  const std::size_t deduced_n = n.has_value()
                                    ? static_cast<std::size_t>(n.value())
                                    : partial.front().size();
  if (deduced_n == 0 || deduced_n > 128) {
    throw std::invalid_argument("n must be in [1, 128]");
  }
  for (const auto &s : partial) {
    if (s.size() != deduced_n) {
      throw std::invalid_argument(
          "All Pauli strings must have the same length");
    }
  }

  auto basis = pauli_strings_to_upauli(partial);
  basis.resize(partial.size());
  complete_symplectic_basis(static_cast<int>(deduced_n), basis, check);
  return upauli_to_pauli_strings(basis, deduced_n);
}

UpauliVector py_complete_symplectic_basis_upauli(UpauliVector partial, int n,
                                                 bool check) {
  if (n <= 0 || n > 128) {
    throw std::invalid_argument("n must be in [1, 128]");
  }
  if (partial.size() > static_cast<std::size_t>(n)) {
    throw std::invalid_argument("partial basis length cannot exceed n");
  }

  complete_symplectic_basis(n, partial, check);
  return partial;
}

std::optional<UpauliVector> py_gen_ndd(const UpauliVector &basis,
                                       std::optional<std::uint64_t> seed,
                                       int num_solutions,
                                       const std::string &method,
                                       std::optional<int> n_opt, char avoid) {
  if (method != "slow") {
    throw std::invalid_argument("Only method='slow' is supported currently.");
  }
  if (num_solutions <= 0) {
    throw std::invalid_argument("num_solutions must be positive");
  }

  const int n =
      n_opt.has_value() ? n_opt.value() : static_cast<int>(basis.size() / 2);
  if (n <= 0 || n > 128) {
    throw std::invalid_argument("n must be in [1, 128]");
  }
  if (basis.size() != static_cast<std::size_t>(2 * n)) {
    throw std::invalid_argument("basis must have length 2n");
  }

  if (std::string("XYZxyz").find(avoid) == std::string::npos) {
    throw std::invalid_argument("avoid must be one of X, Y, Z, x, y, z");
  }

  std::mt19937_64 rng(seed.has_value() ? seed.value() : std::random_device{}());

  UpauliVector basis_work = basis;
  for (auto &p : basis_work) {
    p.apply_ctoY_transform(avoid);
  }

  UpauliVector out;
  const bool ok = gen_ndd_slow(n, basis_work.data(), basis_work.data() + n,
                               num_solutions, rng, out);
  if (!ok) {
    return std::nullopt;
  }
  for (auto &p : out) {
    p.apply_Ytoc_transform(avoid);
  }
  return out;
}

py::object py_find_w1_lops(int n, const UpauliVector &stab_gens,
                           const std::string &out_format) {
  if (out_format != "raw" && out_format != "tuples") {
    throw std::invalid_argument("out_format must be 'raw' or 'tuples'");
  }
  auto [rx, ry, rz] = find_w1_lops(n, stab_gens);
  if (out_format == "raw") {
    return py::make_tuple(py::int_(rx), py::int_(ry), py::int_(rz));
  }
  py::list items;
  if (rx || ry || rz) {
    for (int j = 0; j < n; ++j) {
      const uint128_t mask = uint128_t{1} << n - 1 - j;
      if (rx & mask) {
        items.append(py::make_tuple("X", j));
      }
      if (ry & mask) {
        items.append(py::make_tuple("Y", j));
      }
      if (rz & mask) {
        items.append(py::make_tuple("Z", j));
      }
    }
  }
  return items;
}

PYBIND11_MODULE(nddgen_cpp, m) {
  m.doc() = R"doc(
nddgen C++ bindings.

Pauli strings are encoded as a pair of unsigned 128-bit integers (x, z). For a
Pauli string s of length n, the bit j of x and z corresponds to the character
s[n - j - 1]. The mapping is I -> (0, 0), X -> (1, 0), Z -> (0, 1), Y -> (1, 1).
)doc";

  py::class_<Upauli128>(m, "Upauli128", py::buffer_protocol())
      .def(py::init<>())
      .def_property_readonly(
          "x", [](const Upauli128 &p) { return py::int_(p.x); },
          "Unsigned 128-bit X mask.")
      .def_property_readonly(
          "z", [](const Upauli128 &p) { return py::int_(p.z); },
          "Unsigned 128-bit Z mask.")
      .def_buffer([](Upauli128 &p) { return make_upauli_buffer(p); })
      .def("__repr__", [](const Upauli128 &) { return "<Upauli128>"; });

  py::class_<UpauliVector>(m, "UpauliVector", py::buffer_protocol())
      .def(py::init<>())
      .def("__len__", [](const UpauliVector &v) { return v.size(); })
      .def(
          "__getitem__",
          [](const UpauliVector &v, std::size_t i) {
            if (i >= v.size())
              throw py::index_error();
            return v[i];
          },
          py::return_value_policy::copy)
      .def_buffer([](UpauliVector &vec) { return make_vector_buffer(vec); })
      .def(
          "__iter__",
          [](const UpauliVector &v) {
            return py::make_iterator(v.begin(), v.end());
          },
          py::keep_alive<0, 1>())
      .def("__repr__", [](const UpauliVector &v) {
        return "<UpauliVector size=" + std::to_string(v.size()) + ">";
      });

  m.def("strings_to_upauli", &pauli_strings_to_upauli, py::arg("paulis"),
        R"doc(
Convert a list of Pauli strings to compact (x, z) masks.

Each Pauli string must contain only the characters I, X, Y, Z and must have the
same length n with 1 <= n <= 128. The returned vector can be inspected with
``np.asarray(vec, dtype=np.uint64).view(np.uint64).reshape(len(vec), 4)``, where
each row stores (x_low, x_high, z_low, z_high).

Convention: the bit j of the masks encodes s[n - j - 1].)doc");

  m.def("upauli_to_strings", &upauli_to_pauli_strings, py::arg("vectors"),
        py::arg("n"),
        R"doc(
Convert compact (x, z) masks back to Pauli strings of length n.

The same bit-ordering convention is used as in ``strings_to_upauli``: the bit j
of the masks corresponds to s[n - j - 1].)doc");

  m.def("complete_symplectic_basis", &py_complete_symplectic_basis,
        py::arg("partial_basis"), py::arg("n") = std::nullopt,
        py::arg("check") = true,
        R"doc(
Complete an isotropic partial basis to a full symplectic basis.

Parameters
----------
partial_basis : Sequence[str]
    Pauli strings of length n forming an isotropic set (over F2).
n : int | None
    Length of the strings. If omitted, inferred from ``partial_basis``.
check : bool
    When True, validate that the input is isotropic before completing.

Returns
-------
list[str]
    A list of length 2n: first n are v_0..v_{n-1} (with the first k entries
    matching the input), next n are w_0..w_{n-1}, satisfying
    omega(v_i, w_j) = delta_ij and omega(v_i, v_j) = omega(w_i, w_j) = 0.
)doc");

  m.def("complete_symplectic_basis", &py_complete_symplectic_basis_upauli,
        py::arg("partial_basis"), py::arg("n"), py::arg("check") = true,
        R"doc(
Complete an isotropic partial basis to a full symplectic basis (compact form).

Parameters
----------
partial_basis : UpauliVector
    Pauli masks of length k <= n forming an isotropic set (over F2).
n : int
    Length of the strings (number of qubits), 1 <= n <= 128.
check : bool
    When True, validate that the input is isotropic before completing.

Returns
-------
UpauliVector
    Vector of length 2n: first n are v_0..v_{n-1} (with the first k entries
    matching the input), next n are w_0..w_{n-1}, satisfying
    omega(v_i, w_j) = delta_ij and omega(v_i, v_j) = omega(w_i, w_j) = 0.
)doc");

  m.def("gen_ndd", &py_gen_ndd, py::arg("basis"),
        py::arg("seed") = std::nullopt, py::arg("num_solutions") = 1,
        py::arg("method") = "slow", py::arg("n") = std::nullopt,
        py::arg("avoid") = 'Y',
        R"doc(
Generate Y-free pairs satisfying Conjecture 1 for a given symplectic basis.

Parameters
----------
basis : UpauliVector
    Symplectic basis of length 2n: first n entries are v_i, next n are w_i.
seed : int | None
    RNG seed; when omitted, a random seed is used.
num_solutions : int
    Desired number of solution pairs (each pair contributes two vectors).
method : str
    Currently only "slow" is supported.
n : int | None
    Number of qubits. If omitted, inferred as half the length of basis.
avoid : {'X','Y','Z','x','y','z'}
    Operator to avoid; Y/y means Y-free (default). Upper/lower variants select
    different internal basis transforms for the same avoided operator.

Returns
-------
UpauliVector | None
    Returns compact masks for the generated u vectors (pairs are consecutive)
    or None if Conjecture 1 is violated for the provided basis.
)doc");

  m.def("find_w1_lops", &py_find_w1_lops, py::arg("n"), py::arg("stab_gens"),
        py::arg("out_format") = "raw",
        R"doc(
Find weight-1 logical operators that commute with given stabilizers.

Parameters
----------
n : int
    Number of qubits, 1 <= n <= 128.
stab_gens : UpauliVector
    Stabilizer generators in compact (x,z) form.
out_format : {'raw','tuples'}
    'raw' returns a 3-tuple of integer masks (rx, ry, rz). 'tuples' returns
    a list of ('X'/'Y'/'Z', index) pairs for each allowed single-qubit logical.

Returns
-------
tuple[int, int, int] | list[tuple[str, int]]
)doc");
}
