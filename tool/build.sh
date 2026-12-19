#!/bin/sh
set -eu
cd "$(dirname "$0")"
prefix=/opt/nbb-agent-env
"$prefix/bin/g++" -O3 -march=native -std=c++17 -pthread -Wall -Wextra main.cpp -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -l:libz.so.1 -o rill
