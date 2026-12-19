foreach(required IN ITEMS PROJECT_SOURCE_DIR TEST_ROOT TEST_GENERATOR
        TEST_C_COMPILER TEST_CXX_COMPILER TEST_CONFIG TEST_MULTI_CONFIG
        TEST_LINKER_SENTINEL TEST_LINKER_PATTERN TEST_PIC_FLAG_REQUIRED)
    if(NOT DEFINED ${required})
        message(FATAL_ERROR "${required} is required")
    endif()
endforeach()

function(run_checked output_var label)
    execute_process(
        COMMAND ${ARGN}
        RESULT_VARIABLE result
        OUTPUT_VARIABLE out
        ERROR_VARIABLE err
        TIMEOUT 120)
    if(NOT result EQUAL 0)
        message(FATAL_ERROR
            "${label} failed (${result})\nstdout:\n${out}\nstderr:\n${err}")
    endif()
    set(${output_var} "${out}\n${err}" PARENT_SCOPE)
endfunction()

function(require_match value pattern label)
    if(NOT "${value}" MATCHES "${pattern}")
        message(FATAL_ERROR "${label}: missing '${pattern}'\n${value}")
    endif()
endfunction()

set(generator_args -G "${TEST_GENERATOR}")
if(DEFINED TEST_GENERATOR_PLATFORM AND NOT TEST_GENERATOR_PLATFORM STREQUAL "")
    list(APPEND generator_args -A "${TEST_GENERATOR_PLATFORM}")
endif()
if(DEFINED TEST_GENERATOR_TOOLSET AND NOT TEST_GENERATOR_TOOLSET STREQUAL "")
    list(APPEND generator_args -T "${TEST_GENERATOR_TOOLSET}")
endif()
set(compiler_args
    "-DCMAKE_C_COMPILER=${TEST_C_COMPILER}"
    "-DCMAKE_CXX_COMPILER=${TEST_CXX_COMPILER}")

file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")

# Standard and custom single-configuration flag variables must survive intact,
# and portable builds must never inject -march=native into codec/v3/.
foreach(config IN ITEMS Debug Release RelWithDebInfo AuditConfig)
    string(TOUPPER "${config}" config_upper)
    set(build_dir "${TEST_ROOT}/flags-${config}")
    set(sentinel "WIREHAIR_${config_upper}_SENTINEL")
    if(TEST_MULTI_CONFIG)
        set(config_args "-DCMAKE_CONFIGURATION_TYPES=${config}")
    else()
        set(config_args "-DCMAKE_BUILD_TYPE=${config}")
    endif()
    run_checked(configure_output "${config} configure"
        "${CMAKE_COMMAND}" -S "${PROJECT_SOURCE_DIR}" -B "${build_dir}"
        ${generator_args} ${compiler_args} ${config_args}
        "-DCMAKE_CXX_FLAGS_${config_upper}=-D${sentinel}"
        "-DCMAKE_SHARED_LINKER_FLAGS_${config_upper}=${TEST_LINKER_SENTINEL}"
        -DBUILD_SHARED_LIBS=ON
        -DBUILD_TESTS=OFF
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON)
    run_checked(build_output "${config} build"
        "${CMAKE_COMMAND}" --build "${build_dir}"
        --config "${config}" --target wirehair --verbose --parallel 2)
    file(READ "${build_dir}/compile_commands.json" compile_commands)
    require_match("${compile_commands}" "${sentinel}"
        "${config} compile flags")
    require_match("${build_output}" "${TEST_LINKER_PATTERN}"
        "${config} shared linker flags")
    if(compile_commands MATCHES "-march=native")
        message(FATAL_ERROR "portable ${config} build used -march=native")
    endif()
endforeach()

# Static library PIC policy (WIREHAIR_STATIC_PIC=ON vs OFF) must control -fPIC on V3 objects.
set(pic_on_dir "${TEST_ROOT}/pic-on")
run_checked(pic_on_configure_output "PIC-on configure"
    "${CMAKE_COMMAND}" -S "${PROJECT_SOURCE_DIR}" -B "${pic_on_dir}"
    ${generator_args} ${compiler_args}
    "-DCMAKE_BUILD_TYPE=${TEST_CONFIG}"
    -DBUILD_SHARED_LIBS=OFF
    -DWIREHAIR_STATIC_PIC=ON
    -DBUILD_TESTS=OFF
    -DCMAKE_EXPORT_COMPILE_COMMANDS=ON)
run_checked(pic_on_build_output "PIC-on build"
    "${CMAKE_COMMAND}" --build "${pic_on_dir}"
    --config "${TEST_CONFIG}" --target wirehair --parallel 2)
file(READ "${pic_on_dir}/compile_commands.json" pic_on_commands)
if(TEST_PIC_FLAG_REQUIRED)
    require_match("${pic_on_commands}" "-fPIC" "default static PIC policy")
endif()

set(pic_off_dir "${TEST_ROOT}/pic-off")
run_checked(pic_off_configure_output "PIC-off configure"
    "${CMAKE_COMMAND}" -S "${PROJECT_SOURCE_DIR}" -B "${pic_off_dir}"
    ${generator_args} ${compiler_args}
    "-DCMAKE_BUILD_TYPE=${TEST_CONFIG}"
    -DBUILD_SHARED_LIBS=OFF
    -DWIREHAIR_STATIC_PIC=OFF
    -DBUILD_TESTS=OFF
    -DCMAKE_EXPORT_COMPILE_COMMANDS=ON)
run_checked(pic_off_build_output "PIC-off build"
    "${CMAKE_COMMAND}" --build "${pic_off_dir}"
    --config "${TEST_CONFIG}" --target wirehair --parallel 2)
file(READ "${pic_off_dir}/compile_commands.json" pic_off_commands)
if(TEST_PIC_FLAG_REQUIRED AND pic_off_commands MATCHES "-fPIC")
    message(FATAL_ERROR "WIREHAIR_STATIC_PIC=OFF still compiled with -fPIC")
endif()

# Dual static + shared install (WIREHAIR_BUILD_BOTH=ON) must compile wh3_c_api.cpp once on Unix.
set(both_dir "${TEST_ROOT}/both")
set(both_prefix "${TEST_ROOT}/both-prefix")
run_checked(both_configure_output "build-both configure"
    "${CMAKE_COMMAND}" -S "${PROJECT_SOURCE_DIR}" -B "${both_dir}"
    ${generator_args} ${compiler_args}
    "-DCMAKE_BUILD_TYPE=${TEST_CONFIG}"
    "-DCMAKE_INSTALL_PREFIX=${both_prefix}"
    -DBUILD_SHARED_LIBS=OFF
    -DWIREHAIR_BUILD_BOTH=ON
    -DBUILD_TESTS=OFF
    -DWIREHAIR_BUILD_BENCHMARKS=OFF)
run_checked(both_build_output "build-both build"
    "${CMAKE_COMMAND}" --build "${both_dir}"
    --config "${TEST_CONFIG}" --parallel 2)
if(NOT WIN32)
    file(GLOB_RECURSE v3_api_objects "${both_dir}/*wh3_c_api.cpp.o")
    list(LENGTH v3_api_objects v3_api_object_count)
    if(NOT v3_api_object_count EQUAL 1)
        message(FATAL_ERROR
            "build-both compiled wh3_c_api.cpp ${v3_api_object_count} times: ${v3_api_objects}")
    endif()
endif()
if(EXISTS "${both_dir}/wh3_bench${TEST_EXE_SUFFIX}")
    message(FATAL_ERROR "default WIREHAIR_BUILD_BENCHMARKS=OFF build produced wh3_bench")
endif()
run_checked(both_install_output "build-both install"
    "${CMAKE_COMMAND}" --install "${both_dir}" --config "${TEST_CONFIG}")
if(UNIX)
    file(GLOB both_static "${both_prefix}/*/libwirehair.a")
    file(GLOB_RECURSE both_shared
        "${both_prefix}/*/libwirehair.so*"
        "${both_prefix}/*/libwirehair.dylib*")
    if(NOT both_static OR NOT both_shared)
        message(FATAL_ERROR
            "build-both artifacts missing: static=${both_static}; shared=${both_shared}")
    endif()
endif()

file(READ "${PROJECT_SOURCE_DIR}/CMakeLists.txt" root_cmake)
if(root_cmake MATCHES "add_compile_options[ \t\r\n]*\\([ \t\r\n]*-w" OR
   root_cmake MATCHES "add_compile_options[ \t\r\n]*\\([ \t\r\n]*/W0")
    message(FATAL_ERROR "project contains a blanket warning suppression")
endif()
