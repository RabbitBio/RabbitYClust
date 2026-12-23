cmake_minimum_required(VERSION 3.16)

project(RabbitYClust VERSION 2.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(YCLUST_MARCH_NATIVE "Optimize for host CPU architecture (-march=native)" ON)
option(YCLUST_ENABLE_MPI "Enable MPI distributed execution backend" OFF)
option(YCLUST_ENABLE_CUDA "Enable CUDA GPU batch alignment backend" OFF)
option(YCLUST_CUDA_PORTABLE "Build multi-arch CUDA fatbinary (SM 70..90 + PTX)" OFF)
option(YCLUST_BUILD_TESTS "Build unit tests" ON)
option(YCLUST_BUILD_BENCHMARKS "Build benchmark and exact SW audit tools" ON)

# ---- Dependencies ----
find_package(Threads REQUIRED)
find_package(OpenMP REQUIRED)
find_package(ZLIB REQUIRED)

# Smart TBB discovery (supports both modern oneTBB Config and RHEL8 classic TBB 2018)
find_package(TBB CONFIG QUIET)
if(NOT TARGET TBB::tbb)
    find_path(TBB_INCLUDE_DIR NAMES tbb/tbb.h oneapi/tbb.h)
    find_library(TBB_LIBRARY NAMES tbb)
    if(TBB_INCLUDE_DIR AND TBB_LIBRARY)
        add_library(TBB::tbb UNKNOWN IMPORTED)
        set_target_properties(TBB::tbb PROPERTIES
            IMPORTED_LOCATION "${TBB_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES "${TBB_INCLUDE_DIR}"
        )
        message(STATUS "Found classic/system TBB: ${TBB_LIBRARY} (include: ${TBB_INCLUDE_DIR})")
    else()
        message(FATAL_ERROR "Intel TBB not found. Please install tbb-devel / libtbb-dev.")
    endif()
endif()

# Embedded RabbitAAStore (5-bit compressed protein storage with SIMD & io_uring/pread)
set(AASTORE_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
set(AASTORE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(AASTORE_RUN_SMOKE_TESTS OFF CACHE BOOL "" FORCE)
set(AASTORE_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
add_subdirectory(thirdparty/RabbitAAStore EXCLUDE_FROM_ALL)

if(YCLUST_ENABLE_MPI)
    find_package(MPI REQUIRED COMPONENTS CXX)
endif()

if(YCLUST_ENABLE_CUDA)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        if(YCLUST_CUDA_PORTABLE)
            set(CMAKE_CUDA_ARCHITECTURES "70;75;80;86;89;90")
        elseif(CMAKE_VERSION VERSION_GREATER_EQUAL "3.24")
            set(CMAKE_CUDA_ARCHITECTURES native)
        else()
            set(CMAKE_CUDA_ARCHITECTURES 86)
        endif()
    endif()
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -allow-unsupported-compiler")
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
endif()

# ---- Common compile flags ----
add_library(yclust_compile_options INTERFACE)
target_compile_options(yclust_compile_options INTERFACE
    $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wno-unused-parameter>
)
if(YCLUST_MARCH_NATIVE)
    target_compile_options(yclust_compile_options INTERFACE
        $<$<COMPILE_LANGUAGE:CXX>:-march=native>
    )
endif()

# ---- Core Library ----
set(YCLUST_CORE_SOURCES
    src/align/int32_banded_sw.cpp
    src/core/profile.cpp
    src/store/seq_provider.cpp
    src/store/sketch_store.cpp
    src/sketch/khf_sketcher.cpp
    src/cluster/edge_validator.cpp
    src/cluster/greedy_clusterer.cpp
    src/engine/pipeline.cpp
)
if(YCLUST_ENABLE_CUDA)
    list(APPEND YCLUST_CORE_SOURCES src/align/cuda_aligner.cu)
endif()
if(YCLUST_ENABLE_MPI)
    list(APPEND YCLUST_CORE_SOURCES
        src/mpi/mpi_grid.cpp
        src/mpi/memory_plan.cpp
        src/mpi/dist_store.cpp
        src/mpi/cache_profile.cpp
        src/mpi/sequence_cache.cpp
        src/mpi/sequence_rma.cpp
        src/mpi/packed_sequence_service.cpp
        src/mpi/sharded_uf.cpp
        src/mpi/dist_pipeline.cpp
        src/mpi/canonical_pipeline.cpp
    )
endif()

add_library(yclust_core STATIC ${YCLUST_CORE_SOURCES})
target_include_directories(yclust_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_include_directories(yclust_core
    SYSTEM PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/include
)
find_library(YCLUST_ATOMIC_LIBRARY
    NAMES atomic libatomic.so.1
    PATHS /usr/lib64 /lib64 /usr/lib/x86_64-linux-gnu
)

target_link_libraries(yclust_core
    PUBLIC
        aastore::aastore
        TBB::tbb
        OpenMP::OpenMP_CXX
        Threads::Threads
        ZLIB::ZLIB
        yclust_compile_options
)
if(YCLUST_ATOMIC_LIBRARY)
    target_link_libraries(yclust_core PUBLIC "${YCLUST_ATOMIC_LIBRARY}")
endif()
if(YCLUST_ENABLE_MPI)
    target_compile_definitions(yclust_core PUBLIC YCLUST_HAS_MPI=1)
    target_link_libraries(yclust_core PUBLIC MPI::MPI_CXX)
endif()
if(YCLUST_ENABLE_CUDA)
    target_compile_definitions(yclust_core PUBLIC YCLUST_HAS_CUDA=1)
    target_link_libraries(yclust_core PUBLIC CUDA::cudart)
    target_compile_options(yclust_core PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-fopenmp -O3 --expt-relaxed-constexpr>
    )
endif()

# ---- Main CLI Executable & Standalone ClusteredNR Post-Processor ----
add_executable(yclust src/main.cpp)
target_link_libraries(yclust PRIVATE yclust_core)

add_library(yclust_tools STATIC src/tools/clustered_nr_builder.cpp)
target_include_directories(yclust_tools
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_include_directories(yclust_tools
    SYSTEM PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/include
)
target_link_libraries(yclust_tools
    PUBLIC
        aastore::aastore
        OpenMP::OpenMP_CXX
        Threads::Threads
        ZLIB::ZLIB
        yclust_compile_options
)

add_executable(yclust_clustered_nr src/clustered_nr_main.cpp)
target_link_libraries(yclust_clustered_nr PRIVATE yclust_tools)

# ---- Exact SW Ground-Truth Auditor & Benchmarks ----
if(YCLUST_BUILD_BENCHMARKS)
    set(YCLUST_AUDIT_SOURCES benchmarks/sw_auditor.cpp)
    if(YCLUST_ENABLE_CUDA)
        list(APPEND YCLUST_AUDIT_SOURCES benchmarks/cuda_allpairs_gt.cu)
    endif()
    add_executable(yclust_audit ${YCLUST_AUDIT_SOURCES})
    target_link_libraries(yclust_audit PRIVATE yclust_core)
    if(YCLUST_ENABLE_CUDA)
        target_compile_options(yclust_audit PRIVATE
            $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-fopenmp -O3 --expt-relaxed-constexpr>
        )
    endif()
endif()

# ---- Unit Tests ----
if(YCLUST_BUILD_TESTS)
    enable_testing()
    add_executable(test_stage0 tests/test_stage0.cpp)
    target_link_libraries(test_stage0 PRIVATE yclust_core)
    add_test(NAME Stage0CoreAndAuditorTest COMMAND test_stage0)

    add_executable(test_sort_margins tests/test_sort_margins.cpp)
    target_link_libraries(test_sort_margins PRIVATE yclust_core)
    add_test(NAME ParallelSortMargins COMMAND test_sort_margins)

    add_executable(test_stage1 tests/test_stage1.cpp)
    target_link_libraries(test_stage1 PRIVATE yclust_core)
    add_test(NAME Stage1StoreAndSketcherTest COMMAND test_stage1)

    add_executable(test_aa_pair_schedule tests/test_aa_pair_schedule.cpp)
    target_link_libraries(test_aa_pair_schedule PRIVATE yclust_core)
    add_test(NAME AAStorePairSchedule COMMAND test_aa_pair_schedule)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME OmpStorageParity
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_omp_storage.py $<TARGET_FILE:yclust>)
    endif()

    add_executable(test_stage2 tests/test_stage2.cpp)
    target_link_libraries(test_stage2 PRIVATE yclust_core)
    add_test(NAME Stage2ValidatorAndGreedyClusterTest COMMAND test_stage2)

    add_executable(test_int32_sw tests/test_int32_sw.cpp)
    target_link_libraries(test_int32_sw PRIVATE yclust_core)
    add_test(NAME Int32BandedSmithWatermanTest COMMAND test_int32_sw)

    add_executable(test_stage3 tests/test_stage3.cpp)
    target_link_libraries(test_stage3 PRIVATE yclust_core)
    add_test(NAME Stage3EndToEndPipelineTest COMMAND test_stage3)

    add_executable(test_parent_store tests/test_parent_store.cpp)
    target_link_libraries(test_parent_store PRIVATE yclust_core)
    add_test(NAME ParentWindowParity COMMAND test_parent_store)

    add_executable(test_clustered_nr tests/test_clustered_nr.cpp)
    target_link_libraries(test_clustered_nr PRIVATE yclust_tools)
    add_test(NAME ClusteredNrPostProcessorTest COMMAND test_clustered_nr)

    if(YCLUST_ENABLE_MPI)
        add_executable(test_mpi_memory_plan tests/test_mpi_memory_plan.cpp)
        target_link_libraries(test_mpi_memory_plan PRIVATE yclust_core)
        add_test(NAME MpiMemoryPlan COMMAND test_mpi_memory_plan)

        add_executable(test_node_dp tests/test_node_dp.cpp)
        target_link_libraries(test_node_dp PRIVATE yclust_core)
        add_test(NAME NodeDpParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 2 $<TARGET_FILE:test_node_dp>)
        set_tests_properties(NodeDpParity PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 60)

        add_executable(test_static_buckets tests/test_static_buckets.cpp)
        target_link_libraries(test_static_buckets PRIVATE yclust_core)
        add_test(NAME StaticBucketParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 4 $<TARGET_FILE:test_static_buckets>)
        set_tests_properties(StaticBucketParity PROPERTIES TIMEOUT 60)

        add_executable(test_sequence_cache tests/test_sequence_cache.cpp)
        target_link_libraries(test_sequence_cache PRIVATE yclust_core)
        add_test(NAME SequenceCacheLargeOffsets COMMAND test_sequence_cache)
        add_executable(test_sequence_rma tests/test_sequence_rma.cpp)
        target_link_libraries(test_sequence_rma PRIVATE yclust_core)
        add_test(NAME SequenceRmaWindows
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_sequence_rma>)
        set_tests_properties(SequenceRmaWindows PROPERTIES TIMEOUT 90)
        add_executable(test_ordered_unions tests/test_ordered_unions.cpp)
        target_link_libraries(test_ordered_unions PRIVATE yclust_core)
        add_test(NAME OrderedUnionParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_ordered_unions>)
        add_executable(test_component_shards tests/test_component_shards.cpp)
        target_link_libraries(test_component_shards PRIVATE yclust_core)
        add_test(NAME ComponentShardParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_component_shards>)
        add_test(NAME ComponentShardSharedParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_component_shards> --auto-shm)
        set_tests_properties(ComponentShardSharedParity PROPERTIES SKIP_RETURN_CODE 77)
        set_tests_properties(ComponentShardParity ComponentShardSharedParity PROPERTIES TIMEOUT 120)
        add_executable(test_cascade_shards tests/test_cascade_shards.cpp)
        target_link_libraries(test_cascade_shards PRIVATE yclust_core)
        add_test(NAME CascadeShardParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 4 $<TARGET_FILE:test_cascade_shards>)
        set_tests_properties(CascadeShardParity PROPERTIES TIMEOUT 60)
        add_executable(test_parent_shards tests/test_parent_shards.cpp)
        target_link_libraries(test_parent_shards PRIVATE yclust_core)
        add_test(NAME ParentShardParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_parent_shards>)
        add_test(NAME ParentShardSharedParity
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_parent_shards> --auto-shm)
        add_executable(test_mpi_distributed tests/test_mpi_distributed.cpp)
        target_link_libraries(test_mpi_distributed PRIVATE yclust_core)
        add_test(
            NAME Stage4MpiDistributedRank4Test
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 4 $<TARGET_FILE:test_mpi_distributed>
        )
        add_test(
            NAME Stage4MpiDistributedPrimeRank3Test
            COMMAND ${MPIEXEC_EXECUTABLE} --oversubscribe --bind-to none -np 3 $<TARGET_FILE:test_mpi_distributed>
        )
        find_package(Python3 COMPONENTS Interpreter QUIET)
        if(Python3_Interpreter_FOUND)
            if(Python3_VERSION VERSION_GREATER_EQUAL 3.11)
                add_test(NAME Stage4MpiReplicaParity
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/route_b/test_mpi.py
                        --omp $<TARGET_FILE:yclust> --mpi $<TARGET_FILE:yclust>)
                set_tests_properties(Stage4MpiReplicaParity PROPERTIES
                    ENVIRONMENT "MPIRUN=${MPIEXEC_EXECUTABLE}" LABELS "mpi" RUN_SERIAL TRUE TIMEOUT 240)
            endif()
            add_test(NAME Stage4MpiOutputParity
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mpi_parity.py
                    --mpi $<TARGET_FILE:yclust>
                    --mpirun ${MPIEXEC_EXECUTABLE} "--mpirun-args=--oversubscribe --bind-to none")
            add_test(NAME Stage4MpiMultiWaveParity
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mpi_parity.py
                    --mpi $<TARGET_FILE:yclust> --multi-wave-only
                    --mpirun ${MPIEXEC_EXECUTABLE} "--mpirun-args=--oversubscribe --bind-to none")
            set_tests_properties(Stage4MpiMultiWaveParity PROPERTIES
                LABELS "large;mpi" RUN_SERIAL TRUE TIMEOUT 300)
            add_test(NAME Stage4MpiSequenceCache
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mpi_cache.py
                    --cpu $<TARGET_FILE:yclust> --mpi $<TARGET_FILE:yclust>
                    --mpirun ${MPIEXEC_EXECUTABLE} "--mpirun-args=--oversubscribe --bind-to none")
        endif()
    endif()
endif()
