import re
from typing import Any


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
                logical_ops.append(_parse_generator(rest, line_no))
            continue

        # --- stabilizer inline header: "Stabilizers: X0*X1*X2"
        m = _STAB_INLINE_RE.match(line)
        if m:
            current_mode = "stab"
            rest = m.group(1).strip()
            if rest:
                stab_gens.append(_parse_generator(rest, line_no))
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

def preprocess_arian_ndd_task(orig_task):
    raise NotImplementedError()

