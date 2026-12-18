# Shared internal test support, also listed explicitly for generated IDE projects.
set(BM_TEST_COMMON_HEADERS
    ${CMAKE_CURRENT_SOURCE_DIR}/common/debug_allocator.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/gena.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/neon_test.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/selective_sblock_tests.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/serialization_allocator_tests.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/sparse_serial_levels_tests.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/sparse_serial_chunk_tests.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/stacktrace_dbg.h
    ${CMAKE_CURRENT_SOURCE_DIR}/common/test_util.h
)
add_library(bm_test_common INTERFACE)
target_sources(bm_test_common INTERFACE ${BM_TEST_COMMON_HEADERS})
target_include_directories(bm_test_common INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/common)
source_group("Common Test Headers" FILES ${BM_TEST_COMMON_HEADERS})

add_executable(bmtest stress/t.cpp stress/rlebtv.h stress/serial_transform_tests.h ${BM_HEADERS})
add_executable(bmtest64 stress64/t64.cpp ${BM_HEADERS})
add_executable(bmptest test_threads/ptest.cpp ${BM_HEADERS})
target_link_libraries(bmptest PRIVATE bm_test_common Threads::Threads)
if(BUILD_TESTING)
    add_executable(bmptest64 test_threads/ptest.cpp ${BM_HEADERS})
    target_compile_definitions(bmptest64 PRIVATE BM64ADDR)
    target_link_libraries(bmptest64 PRIVATE bm_test_common Threads::Threads)
    add_test(NAME thread_pool COMMAND bmptest --pool)
    set_tests_properties(thread_pool PROPERTIES TIMEOUT 60)
    # Each fail-fast check installs a terminate handler in its own process.
    foreach(lock mutex spin)
        add_test(NAME thread_pool_fail_fast_${lock} COMMAND bmptest --pool-fail-fast ${lock})
        set_tests_properties(thread_pool_fail_fast_${lock} PROPERTIES TIMEOUT 15)
    endforeach()
    add_test(NAME parallel_bv_chunks COMMAND bmptest --bvchunks -j 4)
    add_test(NAME parallel_bv_chunks64 COMMAND bmptest64 --bvchunks -j 4)
    add_test(NAME parallel_sv_chunks COMMAND bmptest --svchunks -j 4)
    add_test(NAME parallel_sv_chunks64 COMMAND bmptest64 --svchunks -j 4)
endif()
add_executable(bmperf perf/perf.cpp perf/simd_bench.h ${BM_HEADERS})
add_executable(bmperf64 perf64/perf64.cpp ${BM_HEADERS})
foreach(test_target bmtest bmtest64 bmperf64)
    target_link_libraries(${test_target} PRIVATE bm_test_common)
endforeach()

add_subdirectory(regression)
