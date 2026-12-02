cmake_minimum_required(VERSION 3.21)

# Build native CUDA machine code for every GPU model currently available on
# USC Discovery: P100 (60), V100 (70), A100 (80), A40 (86), and L40S (89).
# The unsuffixed final entry also embeds compute_89 PTX, allowing the NVIDIA
# driver to JIT-compile PAR2 for later GPU architectures. Users can override
# this default with -DCMAKE_CUDA_ARCHITECTURES=... at configure time.
if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES
        "60-real;70-real;80-real;86-real;89"
        CACHE STRING "CUDA architectures for PAR2")
endif()

project(par2 LANGUAGES CXX CUDA)

# LINUX
# Configure and compile:
# > cmake -S . -B Build-multiarch -DCMAKE_BUILD_TYPE=Release
# > cmake --build Build-multiarch --parallel 2
#
# WINDOWS
# Create MSVC solution:
# > cmake -G "Visual Studio 15 2017 Win64" -T v140 -DCMAKE_BUILD_TYPE=Release -DYAML_ROOT=C:/path/to/yaml-cpp ..
# Compile using the Developer Command Prompt for VS:
# > devenv /Build Release par2.sln

set(CUDA_PROPAGATE_HOST_FLAGS OFF)

# Add custom cmake module for YamlCpp
set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/CMakeModules
                      ${CMAKE_MODULE_PATH})

# Search YamlCpp library
set(YAMLCPP_USE_STATIC_LIBS ON)
find_package(YamlCpp REQUIRED)
include_directories(${YAMLCPP_INCLUDE_DIR})

# In MSVC, use static compilation to have a standalone executable
if(MSVC)
    foreach(flag_var
            CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_DEBUG CMAKE_CXX_FLAGS_RELEASE
            CMAKE_CXX_FLAGS_MINSIZEREL CMAKE_CXX_FLAGS_RELWITHDEBINFO
            CMAKE_CUDA_FLAGS CMAKE_CUDA_FLAGS_DEBUG CMAKE_CUDA_FLAGS_RELEASE)
        if(${flag_var} MATCHES "/MD")
            string(REGEX REPLACE "/MD" "/MT" ${flag_var} "${${flag_var}}")
            set(${flag_var} "${${flag_var}}" CACHE INTERNAL "")
        endif(${flag_var} MATCHES "/MD")
        if(${flag_var} MATCHES "-MD")
            string(REGEX REPLACE "-MD" "-MT" ${flag_var} "${${flag_var}}")
            set(${flag_var} "${${flag_var}}" CACHE INTERNAL "")
        endif(${flag_var} MATCHES "-MD")
    endforeach(flag_var)
endif()

# Compiler definitions
add_definitions(-DPAR2_FLOAT=float)

# Create executable
add_executable(par2 maingpu.cu)

# Enable C++11 features
target_compile_features(par2 PUBLIC cxx_std_11)
set_property(TARGET par2 PROPERTY CUDA_STANDARD 11)

# Link libraries to executable
target_link_libraries(par2 ${CUDA_curand_LIBRARY} ${CUDA_LIBRARIES} ${YAMLCPP_LIBRARY})
