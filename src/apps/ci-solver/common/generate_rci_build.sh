# Shared output for the two RCI BUILDCONF files. The upstream generator
# supplies the standard CMake target, and RCI adds its collector object.
LEGACY_MAKE_RULES=../common/legacy-rci.mk
. ../../../lib/generate_legacy_makefile.sh || return

cmake_target=$(generate-cmakelists) || return
printf '%s\n' "$cmake_target" | sed "/^target_link_libraries_Fortran/i\\
target_sources($EXE PRIVATE \$<TARGET_OBJECTS:rci_breit_collector>)
" > "$CMAKELISTSTXT"
