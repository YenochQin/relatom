"""Check indentation, labels, and interface bodies in the suite's free-form Fortran."""

import argparse
import re
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

LABEL = re.compile(r"^(?:[0-9]{1,5}(?=\s|$)|[a-z][a-z0-9_]*\s*:(?!:))", re.IGNORECASE)
LABEL_BRANCH = re.compile(r"(?:^|\))\s*go\s*to(?=\s|\()", re.IGNORECASE)
LABELED_DO = re.compile(r"^(?:do|assign)\s+[0-9]{1,5}(?=\s|,|$)", re.IGNORECASE)
IO_STATEMENT = re.compile(
    r"(?:^|\))\s*(?:read|write|open|close|wait|rewind|backspace|endfile)\s*\(",
    re.IGNORECASE,
)
IO_LABEL = re.compile(
    r"\b(?:err|end|eor|fmt)\s*=\s*[0-9]{1,5}(?=\s*[,)]|$)", re.IGNORECASE
)
INTERFACE = re.compile(
    r"abstract\s+interface|interface(?:\s+[a-z]\w*(?:\s*\([^)]*\))?)?",
    re.IGNORECASE,
)
END_INTERFACE = re.compile(r"^end\s*interface\b", re.IGNORECASE)
INTERFACE_PROCEDURE = re.compile(
    r"\b(?:subroutine|function)\s+([a-z]\w*)\b", re.IGNORECASE
)
END_PROCEDURE = re.compile(
    r"end(?:\s*(?:subroutine|function)(?:\s+\w+)?)?", re.IGNORECASE
)
IMPLICIT_NONE = re.compile(
    r"implicit\s+none\s*\(\s*(?:type\s*,\s*external|external\s*,\s*type)\s*\)",
    re.IGNORECASE,
)


@dataclass
class InterfaceBody:
    line: int
    name: str
    has_implicit_none: bool = False


def logical_lines(source: str, *, openmp: bool) -> Iterator[tuple[int, int, str]]:
    """Yield statements with comments and character literals masked."""
    parts: list[str] = []
    quote = ""
    start = 0
    for number, raw in enumerate(source.splitlines(), 1):
        line = raw.lstrip()
        if openmp and line.startswith(("!$ ", "!$\t", "!$&")):
            line = line[2:].lstrip()
        elif not line or line.startswith(("!", "#")):
            continue
        if parts:
            # A leading ampersand can continue a token. Without one the next token is separate.
            line = line[1:] if line.startswith("&") else " " + line
        else:
            start = number

        code: list[str] = []
        for char in line:
            if quote:
                if char == quote:
                    quote = ""
            elif char in "'\"":
                quote = char
                code.append(" ")
            elif char == "!":
                break
            else:
                code.append(char)

        fragment = "".join(code).rstrip()
        continued = bool(quote) or fragment.endswith("&")
        # A semicolon ends one statement even if the next one spans more lines.
        fragments = fragment.removesuffix("&").split(";")
        for index, part in enumerate(fragments):
            if index:
                start = number
            parts.append(part)
            if index < len(fragments) - 1 or not continued:
                statement = "".join(parts).strip()
                if statement:
                    yield start, len(parts) - 1, statement
                parts.clear()


def statements(source: str, *, openmp: bool = True) -> Iterator[tuple[int, str]]:
    for start, _, statement in logical_lines(source, openmp=openmp):
        yield start, statement


def source_violations(source: str, *, openmp: bool) -> Iterator[tuple[int, str]]:
    lines = list(logical_lines(source, openmp=openmp))
    for start, count, _ in lines:
        if count > 255:
            yield start, f"{count} continuation lines (limit 255)"
    yield from statement_violations((start, statement) for start, _, statement in lines)


def violations(source: str) -> Iterator[tuple[int, str]]:
    for number, line in enumerate(source.splitlines(), 1):
        if len(line) > 132:
            yield number, f"{len(line)} characters (limit 132)"
        indent = line[: len(line) - len(line.lstrip())]
        if indent.strip(" ") or len(indent) % 4:
            yield number, "Indent with groups of four spaces"
    enabled = list(source_violations(source, openmp=True))
    yield from enabled
    if "!$" in source:
        # Conditional lines can supply an interface body or hide a missing declaration.
        for issue in source_violations(source, openmp=False):
            if issue not in enabled:
                yield issue


def statement_violations(logical_statements: Iterator[tuple[int, str]]) -> Iterator[tuple[int, str]]:
    interfaces: list[InterfaceBody | None] = []
    for number, statement in logical_statements:
        if LABEL.match(statement):
            yield number, "Use an unlabeled statement or construct"
        elif LABEL_BRANCH.search(statement):
            yield number, "Use structured control flow instead of GOTO"
        elif LABELED_DO.match(statement) or (
            IO_STATEMENT.search(statement) and IO_LABEL.search(statement)
        ):
            yield number, "Use an unlabeled DO or I/O statement"

        if INTERFACE.fullmatch(statement):
            interfaces.append(None)
        elif END_INTERFACE.match(statement) and interfaces:
            interfaces.pop()
        elif interfaces:
            body = interfaces[-1]
            if body is None:
                if procedure := INTERFACE_PROCEDURE.search(statement):
                    interfaces[-1] = InterfaceBody(number, procedure[1])
            elif END_PROCEDURE.fullmatch(statement):
                if not body.has_implicit_none:
                    yield (
                        body.line,
                        f"Interface body {body.name} requires implicit none (type, external)",
                    )
                interfaces[-1] = None
            elif IMPLICIT_NONE.fullmatch(statement):
                body.has_implicit_none = True


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", choices=("apps", "lib"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    directory = root / "src" / args.directory
    sources = sorted(
        path for path in directory.rglob("*") if path.suffix.lower() == ".f90"
    )
    if not sources:
        raise SystemExit(f"No Fortran sources found in {directory}")
    errors = [
        f"{path.relative_to(root)}:{line}: {message}"
        for path in sources
        for line, message in violations(path.read_text())
    ]
    if errors:
        raise SystemExit("\n".join(errors))
    print(
        f"Checked line limits, indentation, labels, and interface bodies in {len(sources)} Fortran sources under src/{args.directory}"
    )


if __name__ == "__main__":
    main()
