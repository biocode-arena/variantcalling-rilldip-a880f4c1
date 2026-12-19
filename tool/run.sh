#!/bin/sh
set -eu
dir=$(dirname "$0")
if [ ! -x "$dir/rill" ]; then "$dir/build.sh"; fi
exec "$dir/rill" "$@"
