from __future__ import annotations

from typing import Any, Dict, List, Tuple, Union

import re


class ArianParseError(ValueError):
    """Raised when the Arian NDD task format cannot be parsed."""


# Patterns
_PAIR_RE = re.compile(r'^([XYZxyz])(\d+)$')
_TITLE_RE = re.compile(r'^\s*---\s*(.+?)\s*---\s*$')
_LOGICAL_RE = re.compile(r'^\s*([XYZxyz])\s*logical\s*:(.*)$', re.IGNORECASE)
_STAB_INLINE_RE = re.compile(
    r'^\s*(?:[XYZxyz]\s*)?(?:stab|stabs|stabilizer|stabilizers)\s*:(.*)$',
    re.IGNORECASE,
)
_STAB_HEADER_RE = re.compile(
    r'^\s*(?:[XYZxyz]\s*)?(?:stab|stabs|stabilizer|stabilizers)\s*$',
    re.IGNORECASE,
)


def _parse_generator(expr: str, line_no: int) -> list[tuple[str, int]]:
    """Parse something like 'X0*X3*Z7' into [('X', 0), ('X', 3), ('Z', 7)]."""
    expr = expr.strip()
    if not expr:
        raise ArianParseError(f"Empty operator expression on line {line_no}")

    parts = [p.strip() for p in expr.split('*')]
    if any(not p for p in parts):
        raise ArianParseError(
            f"Empty factor in expression on line {line_no}: {expr!r}"
        )

    out: list[tuple[str, int]] = []
    for p in parts:
        m = _PAIR_RE.match(p)
        if not m:
            raise ArianParseError(
                f"Invalid term {p!r} on line {line_no}; expected like 'X0'"
            )
        letter = m.group(1).upper()
        idx = int(m.group(2))
        out.append((letter, idx))
    return out


def _parse_generators(expr_list: str, line_no: int) -> list[list[tuple[str, int]]]:
    """
    Parse one or more generators provided on a single line.

    Generators may be separated by commas, e.g. "X0*X1, Z2".
    """
    parts = [p.strip() for p in expr_list.split(",")]
    if any(not p for p in parts):
        raise ArianParseError(
            f"Empty generator in comma-separated list on line {line_no}"
        )
    return [_parse_generator(p, line_no) for p in parts]


def parse_arian_ndd_task(text: str) -> dict[str, Any]:
    """
    Parse an "Arian NDD task" description.

    Returns a dict with optional keys:
      - "name": str
      - "logical_ops": list[list[(str, int)]]
      - "stab_gens": list[list[(str, int)]]

    Raises ArianParseError on unexpected / invalid input.
    """
    logical_ops: list[list[tuple[str, int]]] = []
    stab_gens: list[list[tuple[str, int]]] = []
    name: str | None = None
    current_mode: str | None = None  # 'logical' or 'stab'

    for line_no, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if not stripped:
            # blank / whitespace-only line is always OK
            continue

        # --- title line:  --- initial ---
        m = _TITLE_RE.match(line)
        if m:
            title = m.group(1).strip()
            if not title:
                raise ArianParseError(f"Empty title on line {line_no}")
            if name is not None and title != name:
                raise ArianParseError(
                    f"Multiple titles found: {name!r} (earlier) and "
                    f"{title!r} (line {line_no})"
                )
            name = title
            continue

        # --- logical operator line: "X logical: X0*X1*X2"
        #     (or just "X logical:" with ops on following lines)
        m = _LOGICAL_RE.match(line)
        if m:
            current_mode = "logical"
            rest = m.group(2).strip()
            if rest:
                logical_ops.extend(_parse_generators(rest, line_no))
            continue

        # --- stabilizer inline header: "Stabilizers: X0*X1*X2"
        m = _STAB_INLINE_RE.match(line)
        if m:
            current_mode = "stab"
            rest = m.group(1).strip()
            if rest:
                stab_gens.extend(_parse_generators(rest, line_no))
            continue

        # --- stabilizer header only: "X stab", "Z stabs:", "Stabilizers", etc.
        if _STAB_HEADER_RE.match(line):
            current_mode = "stab"
            continue

        # --- otherwise: must be an operator line
        gen = _parse_generator(stripped, line_no)

        # If no section header was seen yet, treat bare operators as stabilizers
        if current_mode is None:
            current_mode = "stab"

        if current_mode == "logical":
            logical_ops.append(gen)
        elif current_mode == "stab":
            stab_gens.append(gen)
        else:
            # Should never happen, but keep explicit for clarity
            raise ArianParseError(
                f"Internal parser state error on line {line_no}"
            )

    result: dict[str, Any] = {}
    if name is not None:
        result["name"] = name
    if logical_ops:
        result["logical_ops"] = logical_ops
    if stab_gens:
        result["stab_gens"] = stab_gens
    return result


_PauliTerm = Tuple[str, int]          # e.g. ('X', 11)
_Op = List[_PauliTerm]                # list of such terms
_PauliString = str

def op_to_str(op: _Op):
    return "*".join(f"{p}{q}" for p, q in op)

def preprocess_arian_ndd_task(task: Dict[str, Any]) -> Dict[str, Any]:
    """
    Convert an Arian NDD task in dict form into a compressed representation.

    Input `task` is expected to have:
      - 'logical_ops': List[List[('X'|'Y'|'Z', int)]]
      - 'stab_gens':  List[List[('X'|'Y'|'Z', int)]]

    Returns a dict with at least:
      - 'name'             (copied from input if present, else None)
      - 'num_orig_qubits'  (int)
      - 'qubit_status'     (str of length num_orig_qubits, chars in 'IXYZ*')
      - 'n'                (# of '*' qubits)
      - 'k'                (n - m)
      - 'logical_ops'      (list of strings of length n, chars in 'IXYZ')
      - 'stab_gens'        (list of strings of length n, chars in 'IXYZ')
    """

    logical_ops_raw: List[_Op] = task.get("logical_ops") or []
    stab_gens_raw: List[_Op] = task.get("stab_gens") or []

    # -------------------------
    # Pass 1: basic analysis:
    #   * max qubit index
    #   * which qubits are mentioned at all
    #   * single-qubit stabilizers (weight-1)
    # -------------------------
    max_index = -1
    # This will be sized after we know num_orig_qubits; collect indices first.
    mentioned_indices = set()
    weight1_stab: Dict[int, str] = {}   # qubit -> 'X'/'Y'/'Z'

    def _validate_pauli(p: str) -> None:
        if p not in ("X", "Y", "Z"):
            raise ValueError(f"Invalid Pauli '{p}', expected one of 'X', 'Y', 'Z'.")

    # Scan stabilizers for weight-1 ones and all ops for max index / mentions
    for op in logical_ops_raw + stab_gens_raw:
        for p, qidx in op:
            _validate_pauli(p)
            if qidx < 0:
                raise ValueError(f"Negative qubit index {qidx} not allowed.")
            max_index = max(max_index, qidx)
            mentioned_indices.add(qidx)

    # If nothing was mentioned at all, return a trivial result.
    if max_index < 0:
        return {
            "name": task.get("name"),
            "num_orig_qubits": 0,
            "qubit_status": "",
            "n": 0,
            "m": 0,
            "k": 0,
            "logical_ops": [],
            "stab_gens": [],
        }

    num_orig_qubits = max_index + 1

    # Collect weight-1 stabilizers
    for op in stab_gens_raw:
        if len(op) == 1:
            p, qidx = op[0]
            _validate_pauli(p)
            existing = weight1_stab.get(qidx)
            if existing is None:
                weight1_stab[qidx] = p
            elif existing != p:
                # Two different single-qubit stabilizers on the same qubit
                # would anticommute; treat as inconsistent input.
                raise ValueError(
                    f"Inconsistent single-qubit stabilizers on qubit {qidx}: "
                    f"{existing} vs {p}"
                )

    # -------------------------
    # Build qubit_status string
    # -------------------------
    # 'I' : qubit never mentioned in any op
    # 'X','Y','Z' : there is a weight-1 stabilizer with that Pauli
    # '*' : mentioned, but no weight-1 stabilizer
    status_chars: List[str] = []
    for qidx in range(num_orig_qubits):
        if qidx not in mentioned_indices:
            status_chars.append("I")
        elif qidx in weight1_stab:
            status_chars.append(weight1_stab[qidx])
        else:
            status_chars.append("*")

    qubit_status = "".join(status_chars)

    # -------------------------
    # Active qubits are those marked '*'
    # -------------------------
    active_qubits: List[int] = [q for q, c in enumerate(qubit_status) if c == "*"]
    n = len(active_qubits)

    # Map original -> compressed index
    orig_to_active: Dict[int, int] = {q: i for i, q in enumerate(active_qubits)}

    # -------------------------
    # Helper to project an operator to active qubits and enforce compatibility.
    # -------------------------
    def project_operator(op: _Op, *, is_stabilizer: bool) -> str:
        """
        Project an operator (logical or stabilizer) onto the active qubits.

        - Skips qubits whose status is 'I', 'X', 'Y', or 'Z'.
        - On qubits with status in 'XYZ', checks for (anti)commutation and
          raises ValueError if the operator anticommutes with a single-qubit
          stabilizer there.
        - Returns a Pauli string on the compressed space (length n, chars in 'IXYZ').
        """
        chars = ["I"] * n

        for p, qidx in op:
            _validate_pauli(p)
            st = qubit_status[qidx]

            if st in ("X", "Y", "Z"):
                # Qubit is fixed by a single-qubit stabilizer.
                # Check compatibility: the operator must commute with it.
                if p != st:
                    raise ValueError(
                        f"op={op_to_str(op)} is incompatible with w1 stab: "
                        f"at qubit {qidx}, operator has '{p}' which anticommutes "
                        f"with stabilizer '{st}'."
                    )
                # If they commute (p == st), we simply drop this factor when
                # projecting to the reduced system.
                continue
            elif st == "I":
                # By construction this should never happen, because 'I' means
                # “never mentioned in any operator”, so no op should touch it.
                # But if it does, treat it as a consistency error.
                raise ValueError(
                    f"Internal inconsistency: qubit {qidx} has status 'I' but "
                    "appears in an operator."
                )
            elif st == "*":
                # Active qubit: keep this Pauli.
                aidx = orig_to_active[qidx]
                if chars[aidx] == "I":
                    chars[aidx] = p
                elif chars[aidx] == p:
                    # Same Pauli twice → effectively identity on that qubit.
                    # (But we normally don't expect duplicates in a valid input.)
                    chars[aidx] = "I"
                else:
                    # E.g. X then Z on same qubit in the same operator.
                    # That would be ±Y up to phase; this should not happen
                    # in well-formed input, but we can reduce it anyway.
                    #
                    # You can uncomment this block to do full Pauli
                    # multiplication if you like; for now we treat it as an error.
                    raise ValueError(
                        f"Multiple different Paulis on same qubit {qidx} in one "
                        f"operator: existing '{chars[aidx]}', new '{p}'."
                    )
            else:
                raise ValueError(f"Unexpected qubit status '{st}' for qubit {qidx}.")

        return "".join(chars)

    # -------------------------
    # Project stabilizers; drop those that become identity on all active qubits.
    # -------------------------
    stab_gens_proj: List[str] = []
    for op in stab_gens_raw:
        # Skip pure single-qubit stabilizers outright; their effect is already
        # encoded in qubit_status / active_qubits.
        if len(op) == 1:
            p, qidx = op[0]
            if qubit_status[qidx] in ("X", "Y", "Z"):
                # It's exactly the kind of weight-1 stabilizer we used to
                # “freeze” that qubit; don't include it in the reduced list.
                continue

        s = project_operator(op, is_stabilizer=True)
        if any(c != "I" for c in s):
            stab_gens_proj.append(s)
        # else: acts only on frozen qubits, becomes identity on active ones ⇒ drop

    m = len(stab_gens_proj)

    # -------------------------
    # Project logical operators.
    # -------------------------
    logical_ops_proj: List[str] = [
        project_operator(op, is_stabilizer=False) for op in logical_ops_raw
    ]

    # -------------------------
    # Assemble result
    # -------------------------
    k = n - m

    return {
        "name": task.get("name"),
        "num_orig_qubits": num_orig_qubits,
        "qubit_status": qubit_status,  # len = num_orig_qubits, chars in 'IXYZ*'
        "n": n,                        # # of '*' qubits
        "k": k,                        # n - m, where m is # of remaining stabs
        "logical_ops": logical_ops_proj,  # list[str], each of length n
        "stab_gens": stab_gens_proj,      # list[str], each of length n
    }


def postprocess_arian_ndd(
    v: Union[_PauliString, List[_PauliString]],
    qubit_status: str,
    restore: str | None = "",
) -> Union[List[_PauliTerm], List[List[_PauliTerm]]]:
    """
    Inverse of the projection done by `preprocess_arian_ndd_task`:

    Args:
        v:
            Either a single Pauli string (e.g. "IXZ...") of length n, or a list
            of such strings. Here n is the number of '*' entries in qubit_status.
        qubit_status:
            The string returned as res["qubit_status"] from preprocess
            (length = num_orig_qubits, chars in 'IXYZ*').
        restore:
            Which of "XYZ" from `qubit_status` to restore in the returned value

    Returns:
        If v is a single string:
            A list of (pauli, qubit_index) pairs, e.g. [('X', 3), ('Z', 7)].
        If v is a list of strings:
            A list of such lists, one per input string.

    The mapping uses the same convention as preprocess:
        active_qubits = [i for i, c in enumerate(qubit_status) if c == '*']
        v[j] acts on original qubit active_qubits[j].
        Non-'*' qubits are treated as identity in the reconstructed operator
        unless corresponding char is set in `restore` arg.
    """
    unpack = isinstance(v, str)
    if unpack:
        v = [v]
    res = [[] for _ in range(len(v))]
    j = -1
    restore = set(restore or "")
    for i, c in enumerate(qubit_status):
        if c == "*":
            j += 1
            for k, vk in enumerate(v):
                p = vk[j]
                if p == "I":
                    continue
                if p not in ("X", "Y", "Z"):
                    raise ValueError(
                        f"Invalid Pauli '{p}' in compressed string; expected one of "
                        "'I', 'X', 'Y', 'Z'."
                    )
                res[k].append((p, i))
        elif c in restore:
            for r in res:
                r.append((c, i))
    return res[0] if unpack else res
