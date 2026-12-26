"""Regression cases for interface scope tracking in the Fortran source checker."""

import re
import unittest
from pathlib import Path
from textwrap import dedent

from check_fortran_source_style import statements, violations


class SparseChannelTests(unittest.TestCase):
    def test_skipping_an_off_diagonal_pair_skips_its_write_status(self) -> None:
        # A rank's first pair can have no retained contributions. A one-line IF
        # guards only the WRITE and leaves its following IOSTAT check unguarded.
        apps = Path(__file__).resolve().parents[2] / "src/apps"
        for suffix in ("", "_mpi"):
            path = apps / "spin-angular" / ("mpi" if suffix else "serial") / f"compute_mcp_angular_coefficients{suffix}.f90"
            with self.subTest(path=path):
                code = [(line, re.sub(r"\s+", "", text.lower())) for line, text in statements(path.read_text())]
                for (line, current), (_, following) in zip(code, code[1:]):
                    conditional = re.match(r"if\(.*\)write\(mcp_temporary_units\(30\),iostat=(\w+)", current)
                    if conditional:
                        self.assertFalse(following.startswith(f"if({conditional[1]}/=0)"),
                                         f"{path.name}:{line}: check IOSTAT inside the write branch")


class SourceLimitsTests(unittest.TestCase):
    def test_physical_line(self) -> None:
        self.assertEqual(list(violations("!" * 132)), [])
        self.assertEqual(list(violations("!" * 133)), [(1, "133 characters (limit 132)")])

    def test_statement_limit(self) -> None:
        prefix = "x = &\n" + "    1 + & ! more\n\n! skip\n" * 254
        self.assertEqual(list(violations(prefix + "    1")), [])
        self.assertEqual(list(violations(prefix + "    1 + &\n    1")),
                         [(1, "256 continuation lines (limit 255)")])
        self.assertEqual(list(violations(prefix + "    1; y = &\n    1")), [])

    def test_split_strings_and_conditional_lines(self) -> None:
        prefix = "s = 'a;!&\n" + "    &b&\n" * 254
        self.assertEqual(list(violations(prefix + "    &c'")), [])
        source = prefix + "!$  &x&\n    &c'"
        self.assertEqual(list(violations(source)), [(1, "256 continuation lines (limit 255)")])


class InterfaceScopeTests(unittest.TestCase):
    def test_each_interface_body_requires_its_own_implicit_none(self) -> None:
        source = dedent("""\
            module interfaces
                implicit none (type, external)
                interface
                    integer function bound_function(value) &
                        bind(c, name="bound_function")
                        implicit none (type, external)
                        integer, value :: value
                    end function
                    integer function other_function(value)
                        ! implicit none (type, external)
                        integer, intent(in) :: value
                    end
                end interface
                abstract interface
                    subroutine callback()
                        implicit none (external)
                    end subroutine
                end interface
            end module
            """)
        self.assertEqual(
            list(violations(source)),
            [
                (
                    9,
                    "Interface body other_function requires implicit none (type, external)",
                ),
                (15, "Interface body callback requires implicit none (type, external)"),
            ],
        )

    def test_continuation_preserves_separate_and_split_tokens(self) -> None:
        source = """abstract&
    interface
    subrou&
    &tine callback()
    end subroutine
end interface
"""
        self.assertEqual(list(violations(source)), [
            (3, "Interface body callback requires implicit none (type, external)"),
        ])

    def test_openmp_only_declaration_does_not_protect_serial_body(self) -> None:
        source = """abstract interface
    subroutine callback()
!$      implicit none (type, external)
    end subroutine
end interface
"""
        self.assertEqual(list(violations(source)), [
            (2, "Interface body callback requires implicit none (type, external)"),
        ])
        only_parallel = "\n".join("!$ " + line.removeprefix("!$") for line in source.splitlines())
        self.assertEqual(list(violations(only_parallel)), [])

    def test_nested_interface_does_not_satisfy_its_host_body(self) -> None:
        source = dedent("""\
            module interfaces
                implicit none (type, external)
                interface
                    subroutine outer(callback)
                        interface
                            subroutine callback()
                                implicit none (type, external)
                            end subroutine
                        end interface
                    end subroutine
                end interface
            end module
            """)
        self.assertEqual(
            list(violations(source)),
            [
                (4, "Interface body outer requires implicit none (type, external)"),
            ],
        )

    def test_generic_lists_and_host_inheritance(self) -> None:
        source = dedent("""\
            module implementations
                implicit none (type, external)
                interface generic
                    module procedure implementation
                end interface generic
                interface
                    subroutine external_callback()
                        ImPliCiT NoNe (&
                            & external, type)
                    end subroutine external_callback
                end interface
            contains
                subroutine implementation()
                contains
                    subroutine internal()
                    end subroutine internal
                end subroutine implementation
            end module
            """)
        self.assertEqual(list(violations(source)), [])


if __name__ == "__main__":
    unittest.main()
