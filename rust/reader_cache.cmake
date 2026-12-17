# The configure probe is read-only. Repeat it at build time so changes after
# configuration (including removal of the shared cache) cannot go unnoticed.
if(CMAKE_SCRIPT_MODE_FILE)
    cmake_minimum_required(VERSION 3.31)
endif()
set(crate "${CMAKE_CURRENT_LIST_DIR}")
execute_process(COMMAND "${GRASP_RUSTC}" -vV WORKING_DIRECTORY "${crate}"
    OUTPUT_VARIABLE rustc_info COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${GRASP_CARGO}" --version WORKING_DIRECTORY "${crate}"
    OUTPUT_VARIABLE cargo_info COMMAND_ERROR_IS_FATAL ANY)
if(NOT rustc_info MATCHES "^rustc ([0-9]+\\.[0-9]+\\.[0-9]+)( |$)" OR
        CMAKE_MATCH_1 VERSION_LESS GRASP_RUST_VERSION)
    message(FATAL_ERROR "Rust ${GRASP_RUST_VERSION} or newer is required. Found ${rustc_info}")
endif()

# Only Rust and its native dependencies define this build. Fortran flags, MPI,
# CMake build type and the path to the Fortran build are deliberately absent.
if(NOT rustc_info MATCHES "host: ([^ \r\n]+)")
    message(FATAL_ERROR "Cannot determine the native Rust target from rustc -vV")
endif()
set(host "${CMAKE_MATCH_1}")
set(target "${GRASP_RUST_CACHE_DIR}/target")
set(features --no-default-features --features descriptor-ffi,state-file-ffi)
set(reader_cargo_args --manifest-path "${crate}/Cargo.toml" --target-dir "${target}"
    --target "${host}" --release --locked ${features})
if(GRASP_CSF_READER_OFFLINE)
    list(APPEND reader_cargo_args --offline)
endif()

set(inputs "${rustc_info}${cargo_info}${features}\n")
execute_process(COMMAND "${CMAKE_COMMAND}" -E environment OUTPUT_VARIABLE environment
    COMMAND_ERROR_IS_FATAL ANY)
string(CONCAT settings_pattern
    "(^|\n)(RUSTFLAGS|CARGO_ENCODED_RUSTFLAGS|CARGO_BUILD_RUSTFLAGS|"
    "CARGO_PROFILE_RELEASE_[A-Z0-9_]+|CARGO_TARGET_[A-Z0-9_]+_(RUSTFLAGS|LINKER|AR)|"
    "CC|CFLAGS|AR|ARFLAGS)=[^\n]*")
string(REGEX MATCHALL "${settings_pattern}" settings "${environment}")
unset(environment)
list(SORT settings)
string(APPEND inputs "${settings}\n")
# Cargo discovers configuration upward from the crate and in CARGO_HOME.
set(directory "${crate}")
set(config_dirs)
while(TRUE)
    list(APPEND config_dirs "${directory}/.cargo")
    cmake_path(GET directory PARENT_PATH parent)
    if(directory STREQUAL parent)
        break()
    endif()
    set(directory "${parent}")
endwhile()
if(DEFINED ENV{CARGO_HOME})
    list(APPEND config_dirs "$ENV{CARGO_HOME}")
else()
    list(APPEND config_dirs "$ENV{HOME}/.cargo")
endif()
foreach(directory IN LISTS config_dirs)
    foreach(name IN ITEMS config.toml config)
        if(EXISTS "${directory}/${name}")
            file(SHA256 "${directory}/${name}" digest)
            string(APPEND inputs "${digest}\n")
        endif()
    endforeach()
endforeach()
file(GLOB_RECURSE sources RELATIVE "${crate}" "${crate}/src/*.rs")
foreach(source IN ITEMS Cargo.toml Cargo.lock ${sources})
    file(SHA256 "${crate}/${source}" digest)
    string(APPEND inputs "${source}=${digest}\n")
endforeach()
string(SHA256 fingerprint "${inputs}")
set(entry "${GRASP_RUST_CACHE_DIR}/archives/${fingerprint}")
set(archive "${entry}/libcsf_descriptor.a")

function(check_archive)
    set(valid FALSE PARENT_SCOPE)
    if(EXISTS "${archive}" AND EXISTS "${archive}.sha256")
        file(READ "${archive}.sha256" expected)
        file(SHA256 "${archive}" actual)
        if(actual STREQUAL expected)
            set(valid TRUE PARENT_SCOPE)
        endif()
    endif()
endfunction()

check_archive()
if(NOT CMAKE_SCRIPT_MODE_FILE)
    if(valid)
        message(STATUS "Rust CSF reader: reuse ${archive}")
    else()
        message(STATUS "Rust CSF reader: build on demand in ${GRASP_RUST_CACHE_DIR}")
    endif()
    return()
endif()

if(NOT valid)
    # Keep Cargo's mutable release output private until we have copied it.
    # A second Fortran build may have populated this entry while we waited.
    file(MAKE_DIRECTORY "${GRASP_RUST_CACHE_DIR}")
    file(LOCK "${GRASP_RUST_CACHE_DIR}/build.lock" GUARD PROCESS)
    check_archive()
    if(NOT valid)
        message(STATUS "Building Rust CSF reader in ${target}")
        # Give just this crate the content fingerprint. Cargo can reuse its
        # dependencies even when a checkout restores older source timestamps.
        execute_process(COMMAND "${CMAKE_COMMAND}" -E env "RUSTC=${GRASP_RUSTC}"
            "${GRASP_CARGO}" rustc --lib ${reader_cargo_args} -- "-Cmetadata=${fingerprint}"
            WORKING_DIRECTORY "${crate}" COMMAND_ERROR_IS_FATAL ANY)
        file(MAKE_DIRECTORY "${entry}")
        file(COPY_FILE "${target}/${host}/release/libcsf_descriptor.a" "${archive}.new")
        file(SHA256 "${archive}.new" digest)
        file(RENAME "${archive}.new" "${archive}")
        file(WRITE "${archive}.sha256" "${digest}")
    endif()
endif()

# CMake clean and install operate on the build's own snapshot.
get_filename_component(output_dir "${reader_output}" DIRECTORY)
file(MAKE_DIRECTORY "${output_dir}")
file(COPY_FILE "${archive}" "${reader_output}" ONLY_IF_DIFFERENT)
