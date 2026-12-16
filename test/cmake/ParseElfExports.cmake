# Shared by the exact-table checker and its synthetic parser tests. This only
# normalizes linker metadata; it never changes a callable symbol's spelling.
# `abi_versions` may be a single version string (e.g. "TEST_ABI.1") or a CMake
# list of chained version nodes (e.g. "WIREHAIR_2.0;WIREHAIR_3.0").
function(wirehair_parse_elf_exports nm_output abi_versions output_variable)
    set(actual_exports "")
    foreach(ver IN LISTS abi_versions)
        set(marker_seen_${ver} FALSE)
    endforeach()
    string(REPLACE "\r\n" "\n" nm_output "${nm_output}")
    string(REPLACE "\r" "\n" nm_output "${nm_output}")
    string(REPLACE "\n" ";" nm_lines "${nm_output}")
    foreach(line IN LISTS nm_lines)
        string(STRIP "${line}" line)
        if(line STREQUAL "")
            continue()
        endif()
        if(NOT line MATCHES "^([^ \t]+)[ \t]+[A-Za-z?][ \t]+")
            message(FATAL_ERROR "Unrecognized nm output line: '${line}'")
        endif()
        set(symbol "${CMAKE_MATCH_1}")
        set(matched_ver "")
        foreach(ver IN LISTS abi_versions)
            if(symbol STREQUAL "${ver}" OR
               symbol STREQUAL "${ver}@@${ver}")
                set(matched_ver "${ver}")
                break()
            endif()
        endforeach()
        # GNU nm leaves GNU ld's ABS version node undecorated; LLVM nm prints
        # its default version too. Mold can omit this synthetic row altogether.
        # Require the exact zero-valued/zero-sized absolute marker, not merely
        # its name. A callable lookalike or duplicate must not disappear.
        if(NOT matched_ver STREQUAL "")
            if(marker_seen_${matched_ver} OR
               NOT line MATCHES "^[^ \t]+[ \t]+A[ \t]+0+([ \t]+0+)?$")
                message(FATAL_ERROR "Invalid or duplicate ELF version marker: '${line}'")
            endif()
            set(marker_seen_${matched_ver} TRUE)
            continue()
        endif()
        list(APPEND actual_exports "${symbol}")
    endforeach()
    set(${output_variable} "${actual_exports}" PARENT_SCOPE)
endfunction()
