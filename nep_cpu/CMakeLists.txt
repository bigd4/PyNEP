cmake_minimum_required(VERSION 3.15)
project(GenerateNew LANGUAGES CXX)

find_package(Python COMPONENTS Interpreter Development REQUIRED)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../pybind11/CMakeLists.txt")
    add_subdirectory(../pybind11 pybind11_binary)
else()
    execute_process(COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
                    OUTPUT_VARIABLE pybind11_cmake_dir OUTPUT_STRIP_TRAILING_WHITESPACE)
    find_package(pybind11 CONFIG REQUIRED HINTS "${pybind11_cmake_dir}")
endif()

pybind11_add_module(nep src/pynep.cpp src/nep.cpp)
install(TARGETS nep LIBRARY DESTINATION pynep RUNTIME DESTINATION pynep)
