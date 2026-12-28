# A source archive may be unpacked inside another repository.
set(root "${CMAKE_CURRENT_LIST_DIR}/../../..")
set(revision "unknown")
if(EXISTS "${root}/.git")
    execute_process(COMMAND git rev-parse --verify HEAD WORKING_DIRECTORY "${root}"
        RESULT_VARIABLE status OUTPUT_VARIABLE head OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(status STREQUAL "0" AND head MATCHES "^[0-9a-f]+$")
        string(SUBSTRING "${head}" 0 7 revision)
    endif()
endif()

# Leave the timestamp unchanged when the revision has not changed.
file(CONFIGURE OUTPUT revision.inc CONTENT "character(*), parameter :: revision = '@revision@'\n" @ONLY)
