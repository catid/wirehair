cmake_minimum_required(VERSION 3.15)

foreach(required IN ITEMS LIBRARY MANIFEST NM)
    if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
        message(FATAL_ERROR "${required} is required")
    endif()
endforeach()

if(NOT EXISTS "${LIBRARY}")
    message(FATAL_ERROR "ELF shared library does not exist: ${LIBRARY}")
endif()
if(NOT EXISTS "${MANIFEST}")
    message(FATAL_ERROR "ELF export manifest does not exist: ${MANIFEST}")
endif()

# Parse the deliberately small multi-version linker-map grammar strictly.
# Keeping this parser independent from the linker's parser catches malformed,
# mis-versioned, or accidentally broadened manifests before they become ABI.
file(STRINGS "${MANIFEST}" manifest_lines)
set(state version)
set(current_version "")
set(abi_versions "")
set(public_symbols "")
set(stanza_symbols "")
set(expected_exports "")
set(saw_local_wildcard FALSE)

foreach(line IN LISTS manifest_lines)
    string(STRIP "${line}" line)
    if(line STREQUAL "")
        continue()
    endif()

    if(state STREQUAL version OR state STREQUAL between_or_done)
        if(NOT line MATCHES "^([A-Za-z_][A-Za-z0-9_.]*)[ \t]*\\{$")
            message(FATAL_ERROR
                "Malformed export manifest version line: '${line}'")
        endif()
        set(current_version "${CMAKE_MATCH_1}")
        if(current_version IN_LIST abi_versions)
            message(FATAL_ERROR
                "Duplicate version node in export manifest: ${current_version}")
        endif()
        list(APPEND abi_versions "${current_version}")
        set(stanza_symbols "")
        set(state global)
    elseif(state STREQUAL global)
        if(NOT line STREQUAL "global:")
            message(FATAL_ERROR
                "Malformed export manifest global section: '${line}'")
        endif()
        set(state symbols)
    elseif(state STREQUAL symbols)
        if(line STREQUAL "local:")
            if(NOT stanza_symbols)
                message(FATAL_ERROR
                    "Export manifest stanza ${current_version} has no public symbols")
            endif()
            set(state wildcard)
        elseif(line MATCHES "^\\}([ \t]+([A-Za-z_][A-Za-z0-9_.]*))?;$")
            set(parent_version "${CMAKE_MATCH_2}")
            if(NOT stanza_symbols)
                message(FATAL_ERROR
                    "Export manifest stanza ${current_version} has no public symbols")
            endif()
            if(NOT saw_local_wildcard)
                message(FATAL_ERROR
                    "Export manifest must hide unlisted symbols with 'local: *;' before derived stanza ${current_version}")
            endif()
            if(NOT parent_version STREQUAL "")
                if(parent_version STREQUAL current_version OR
                   NOT parent_version IN_LIST abi_versions)
                    message(FATAL_ERROR
                        "Export manifest stanza ${current_version} references unknown parent '${parent_version}'")
                endif()
            endif()
            set(state between_or_done)
        elseif(line MATCHES "^(wirehair_[A-Za-z0-9_]+);$")
            set(symbol "${CMAKE_MATCH_1}")
            if(symbol IN_LIST public_symbols)
                message(FATAL_ERROR
                    "Duplicate public symbol in export manifest: ${symbol}")
            endif()
            list(APPEND public_symbols "${symbol}")
            list(APPEND stanza_symbols "${symbol}")
            list(APPEND expected_exports "${symbol}@@${current_version}")
        else()
            message(FATAL_ERROR
                "Malformed public symbol in export manifest: '${line}'")
        endif()
    elseif(state STREQUAL wildcard)
        if(NOT line STREQUAL "*;")
            message(FATAL_ERROR
                "Export manifest must hide every unlisted symbol; found '${line}'")
        endif()
        set(saw_local_wildcard TRUE)
        set(state close)
    elseif(state STREQUAL close)
        if(NOT line MATCHES "^\\}([ \t]+([A-Za-z_][A-Za-z0-9_.]*))?;$")
            message(FATAL_ERROR
                "Malformed export manifest closing line: '${line}'")
        endif()
        set(parent_version "${CMAKE_MATCH_2}")
        if(NOT parent_version STREQUAL "")
            if(parent_version STREQUAL current_version OR
               NOT parent_version IN_LIST abi_versions)
                message(FATAL_ERROR
                    "Export manifest stanza ${current_version} references unknown parent '${parent_version}'")
            endif()
        endif()
        set(state between_or_done)
    else()
        message(FATAL_ERROR
            "Unexpected parser state '${state}' at '${line}'")
    endif()
endforeach()

if(NOT state STREQUAL between_or_done OR NOT saw_local_wildcard)
    message(FATAL_ERROR
        "Truncated export manifest; parser stopped in '${state}' state")
endif()

execute_process(
    COMMAND "${NM}" -D --defined-only --extern-only --format=posix "${LIBRARY}"
    RESULT_VARIABLE nm_result
    OUTPUT_VARIABLE nm_output
    ERROR_VARIABLE nm_error)
if(NOT nm_result EQUAL 0)
    message(FATAL_ERROR
        "nm failed for ${LIBRARY} (${nm_result})\n"
        "stdout:\n${nm_output}\nstderr:\n${nm_error}")
endif()

include("${CMAKE_CURRENT_LIST_DIR}/ParseElfExports.cmake")
wirehair_parse_elf_exports("${nm_output}" "${abi_versions}" actual_exports)
list(SORT expected_exports)
list(SORT actual_exports)

if(NOT actual_exports STREQUAL expected_exports)
    set(missing "")
    foreach(symbol IN LISTS expected_exports)
        if(NOT symbol IN_LIST actual_exports)
            list(APPEND missing "${symbol}")
        endif()
    endforeach()
    set(extra "")
    foreach(symbol IN LISTS actual_exports)
        if(NOT symbol IN_LIST expected_exports)
            list(APPEND extra "${symbol}")
        endif()
    endforeach()
    string(REPLACE ";" ", " abi_versions_str "${abi_versions}")
    message(FATAL_ERROR
        "ELF dynamic export mismatch for ${LIBRARY}\n"
        "ABI versions: ${abi_versions_str}\n"
        "Missing: ${missing}\nExtra: ${extra}\n"
        "Complete nm output:\n${nm_output}")
endif()

list(LENGTH public_symbols public_symbol_count)
string(REPLACE ";" ", " abi_versions_str "${abi_versions}")
message(STATUS
    "Verified ${public_symbol_count} public ELF symbols across [${abi_versions_str}]")
