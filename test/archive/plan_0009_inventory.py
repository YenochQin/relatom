"""Reconcile the full production compile database with Plan 0009's scoped identifier index."""
import argparse
from collections import defaultdict
import difflib
from itertools import islice
from pathlib import Path
import json
import re
import shlex

from check_fortran_source_style import statements

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "docs/reference/plan_0009_compiled_scopes.tsv"
NAME = r"[a-z]\w*"
ROUTINE = re.compile(rf"^(?:[\w(),=*:\s]+?\s+)?(function|subroutine)\s+({NAME})\b")
END = re.compile(r"^end\s*(module|program|function|subroutine|interface|type|associate|block)\b")
DECL = re.compile(r"^(?:integer|real|character|logical|complex|double precision|procedure|class|type)\b")
WORDS = re.compile(rf"\b{NAME}\b")
IMPORT = re.compile(rf"^use(?:\s*,\s*(?:non_)?intrinsic)?\s*(?:::)?\s*({NAME})\b")
HEADER = ("source\ttargets\tscope\tkind\tUSE consumers (production files)\t"
          "renamed, split or introduced (others reviewed and retained)\tentities (name@declaration:references)")

Entities = dict[str, tuple[int, list[int]]]
Scopes = dict[str, tuple[str, Entities]]


def historical_decisions() -> dict[str, dict[str, dict[str, bool]]]:
    """Recover retained (False) and renamed/split (True) decisions from the batch snapshots."""
    decisions = defaultdict(dict)
    for path in sorted(REFERENCE.parent.glob("*names_snapshot.json")):
        if path.name.startswith("rmcdhf") and path.name != "rmcdhf_app_local_names_snapshot.json":
            continue  # Earlier MCDHF provenance records also contain former source trees.
        batch = json.loads(path.read_text())
        for source, record in batch.get("application_audit", batch["files"]).items():
            by_scope = decisions[source]  # A compiled wrapper can have no local declarations.
            scopes = record.get("scopes", record.get("procedures", {}))
            if isinstance(scopes, list):
                scopes = {entry["scope"]: entry for entry in scopes}
            for scope, entry in scopes.items():
                names = by_scope.setdefault(scope.lower().replace("/", "::"), {})
                for name in entry.get("retained", []):
                    names.setdefault(name, False)
                changed = list(entry.get("renamed", {}).values())
                changed.extend(entry.get("split_from", {}))
                changed.extend(entry.get("split", {}))
                changed.extend(entry.get("introduced_variables", []))
                for field in ("split_uses", "roles_split"):
                    for group in entry.get(field, {}).values():
                        changed.extend(group)
                for phase in entry.get("index_uses_by_phase", {}).values():
                    changed.extend(phase.values())
                names.update(dict.fromkeys(changed, True))
    return decisions


def match_batch_scopes(scopes: Scopes, records: dict[str, dict[str, bool]],
                       moved: dict[str, str]) -> dict[str, dict[str, bool]]:
    """Some batches omitted a module or anonymous interface from their scope paths."""
    if moved.keys() - records.keys() or set(moved.values()) - scopes.keys():
        raise ValueError(f"Unmatched scope migration: {moved}")
    candidates = defaultdict(list)
    for scope in scopes:
        parts = [name for name in scope.split("::") if not name.startswith("interface@")]
        for index in range(len(parts)):
            candidates["::".join(parts[index:])].append(scope)
    result = {}
    for old, decisions in records.items():
        name = moved.get(old, old)
        if name not in scopes:
            matches = candidates[name]
            if len(matches) != 1:
                continue
            name = matches[0]
        reviewed = result.setdefault(name, {})
        for symbol, changed in decisions.items():
            reviewed[symbol] = reviewed.get(symbol, False) or changed
    return result


def items(text: str) -> list[str]:
    """Split a declaration list outside array bounds, initializers and argument lists."""
    parts = []
    start = depth = 0
    for index, char in enumerate(text):
        if char in "([":
            depth += 1
        elif char in ")]":
            depth -= 1
        elif char == "," and depth == 0:
            parts.append(text[start:index].strip())
            start = index + 1
    parts.append(text[start:].strip())
    return parts


def compiled_files(build: Path) -> dict[str, dict[str, tuple[str, ...]]]:
    features = json.loads((build / "f2018-features.json").read_text())
    if not all(features[key] for key in ("serial", "mpi", "openmp")) or features["csfg"]:
        raise ValueError("Use a full serial + MPI + jj2lsj OpenMP build without CSFG")
    targets = defaultdict(dict)
    module_root = build.resolve() / "modules"
    for entry in json.loads((build / "compile_commands.json").read_text()):
        path = Path(entry["file"])
        obj = Path(entry["output"])
        if obj.is_absolute():
            obj = obj.relative_to(build.resolve())
        if obj.parts[0] != "src" or path.suffix.lower() not in {".f90", ".f", ".f95", ".for"}:
            continue
        target = obj.parts[obj.parts.index("CMakeFiles") + 1].removesuffix(".dir")
        # CMake puts each target's .mod files in modules/<target>. Serial and MPI
        # targets can supply different modules with the very same Fortran name.
        visible = [target]
        args = iter(entry.get("arguments") or shlex.split(entry["command"]))
        for arg in args:
            if arg.startswith("-I"):
                include = Path(entry["directory"]) / (arg[2:] or next(args))
                if include.parent == module_root and include.name not in visible:
                    visible.append(include.name)
        targets[path.relative_to(ROOT).as_posix()][target] = tuple(visible)
    if not targets:
        raise ValueError("No production Fortran compilations found")
    return targets


def source_scopes(path: Path) -> tuple[Scopes, set[str]]:
    """Collect Suite free-form declarations, following lexical host association."""
    scopes = {}
    stack = []
    uses = set()
    for line, raw in statements(path.read_text()):
        code = raw.lower()
        end = END.match(code)
        if end:
            if not stack or stack[-1][0] != end[1]:
                raise ValueError(f"{path}:{line}: unexpected {code}")
            stack.pop()
            continue

        kind = scope_name = ""
        result = None
        if match := re.match(rf"^(module|program)\s+({NAME})\b", code):
            if not code.startswith("module procedure"):
                kind, scope_name = match.groups()
        elif match := ROUTINE.match(code):
            kind, scope_name = match.groups()
            if kind == "function":
                named_result = re.search(rf"\bresult\s*\(\s*({NAME})", code)
                result = named_result[1] if named_result else scope_name
        elif match := re.match(rf"^type\s*(?:,\s*[^:]+)?::\s*({NAME})|^type\s+({NAME})\s*$", code):
            kind, scope_name = "type", match[1] or match[2]
        elif re.match(r"^(?:abstract\s+)?interface\b", code):
            kind = "interface"
            scope_name = code.split("interface", 1)[1].strip() or f"interface@{line}"
        elif code == "block" or re.match(r"^associate\s*\(", code):
            kind = "block" if code == "block" else "associate"
            scope_name = f"{kind}@{line}"

        if kind:
            key = "::".join([entry[1] for entry in stack] + [scope_name])
            if key in scopes:
                raise ValueError(f"{path}:{line}: duplicate scope {key}")
            entities = {}
            scopes[key] = (kind, entities)
            stack.append((kind, scope_name, entities))
            if result:
                entities[result] = (line, [])
            if kind != "associate":
                continue

        if not stack:
            if code == "contains":
                continue
            raise ValueError(f"{path}:{line}: statement outside known scopes: {code}")
        entities = stack[-1][2]
        if imported := IMPORT.match(code):
            uses.add(imported[1])
            for alias in re.findall(rf"\b({NAME})\s*=>", code):
                entities[alias] = (line, [])
            continue
        if kind == "associate":
            names = [item.split("=>")[0].strip() for item in items(code[code.index("(") + 1:-1])]
        elif DECL.match(code) and "::" in code:
            names = [re.match(NAME, item)[0] for item in items(code.split("::", 1)[1])]
        else:
            names = []
        for name in names:
            entities[name] = (line, [])

        # Record actual statements using each local declaration. A contained procedure
        # can use its host's variables. Component names after % belong to a type.
        for name in set(WORDS.findall(re.sub(r"%\s*" + NAME, "", code))):
            for _, _, visible in reversed(stack):
                if name in visible:
                    declaration, refs = visible[name]
                    if line != declaration and (not refs or refs[-1] != line):
                        refs.append(line)
                    break
    if stack:
        raise ValueError(f"{path}: unterminated {stack[-1][1]}")
    return scopes, uses


def inventory(build: Path) -> str:
    targets = compiled_files(build)
    history = historical_decisions()
    closeout = json.loads((REFERENCE.parent / "plan_0009_reconciliation.json").read_text())
    for former, current in closeout["moved_source_files"].items():
        if current in history:
            raise ValueError(f"Historical decisions already exist for {current}")
        history[current] = history.pop(former)
    supplemental = closeout["supplemental_definitions"]
    if obsolete := (supplemental.keys() | closeout["renamed_definitions"].keys()) - targets.keys():
        raise ValueError(f"Review records for files outside the production build: {sorted(obsolete)}")
    batch_files = set(history)
    if set(targets) - batch_files != set(closeout["newly_indexed_source_files"]):
        raise ValueError("Reconcile sources added since the historical batches")
    if batch_files - set(targets) != set(closeout["former_batch_files_outside_current_build"]):
        raise ValueError("Reconcile historical sources outside this production build")
    files = {}
    imports = {}
    providers = defaultdict(dict)
    for name in sorted(targets):
        files[name], imports[name] = source_scopes(ROOT / name)
        for scope, (kind, _) in files[name].items():
            if kind == "module":
                providers[scope].update(dict.fromkeys(targets[name], name))
    consumers = defaultdict(set)
    for reader, modules in imports.items():
        for module in modules & providers.keys():
            for visible in targets[reader].values():
                provider = next((providers[module][target] for target in visible if target in providers[module]), None)
                if provider is None:
                    raise ValueError(f"{reader}: cannot resolve USE {module} with {visible}")
                consumers[provider, module].add(reader)
    rows = [HEADER]
    for name, scopes in files.items():
        current = supplemental.get(name, {})
        previous = match_batch_scopes(scopes, history.get(name, {}), closeout["moved_scopes"].get(name, {}))
        if missing := current.keys() - scopes.keys():
            raise ValueError(f"{name}: stale supplemental scopes {sorted(missing)}")
        migration = closeout["renamed_definitions"].get(name, {})
        renamed = set(migration.values())
        declared = {var for _, variables in scopes.values() for var in variables}
        if renamed - declared or migration.keys() & declared:
            raise ValueError(f"{name}: recorded rename disagrees with the declarations")
        for scope, (kind, entities) in scopes.items():
            # The module row owns its USE edges. Other rows inherit that context.
            readers = sorted(consumers[name, scope]) if kind == "module" else []
            symbols = []
            prior = previous.get(scope, {})
            definitions = current.get(scope, {})
            if missing := definitions.keys() - entities.keys():
                raise ValueError(f"{name}:{scope}: stale definitions {sorted(missing)}")
            changed = []
            for symbol, (line, refs) in sorted(entities.items()):
                if symbol not in prior and not definitions.get(symbol):
                    raise ValueError(f"{name}:{scope}:{symbol}: missing semantic decision")
                if prior.get(symbol) or symbol in renamed:
                    changed.append(symbol)
                references = ",".join(map(str, refs))
                symbols.append(f"{symbol}@{line}:{references}")
            rows.append("\t".join([name, ",".join(sorted(targets[name])), scope, kind,
                                   ",".join(readers) or "-", " ".join(changed) or "-", " ".join(symbols) or "-"]))
    return "\n".join(rows) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--write", action="store_true", help="replace the reviewed index after inspecting the source changes")
    args = parser.parse_args()
    actual = inventory(args.build)
    if args.write:
        REFERENCE.write_text(actual)
    elif actual != REFERENCE.read_text():
        differences = difflib.unified_diff(REFERENCE.read_text().splitlines(), actual.splitlines(), n=0)
        raise SystemExit("\n".join(islice(differences, 12)))


if __name__ == "__main__":
    main()
