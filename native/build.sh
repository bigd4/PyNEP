#!/bin/sh
set -eu
cd "$(dirname "$0")"

if [ -f ../third_party/pybind11/include/pybind11/pybind11.h ]; then
    includes="$(python3-config --includes) -I../third_party/pybind11/include"
else
    includes=$(python3 -m pybind11 --includes)
fi
suffix=$(python3-config --extension-suffix)
c++ -O3 -Wall -shared -std=c++11 -fPIC $includes \
    -Icpu bindings/pynep.cpp cpu/nep.cpp \
    -o "../pynep/nep$suffix" \
    -Wno-attributes -Wno-sign-compare -Wno-unused-variable
