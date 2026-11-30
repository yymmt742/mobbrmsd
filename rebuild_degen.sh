#!/usr/bin/env bash
set -e
REPO_WIN="C:\\Users\\miyukisum\\code\\mobbrmsd"
REPO=/c/Users/miyukisum/code/mobbrmsd
echo "=== cmake rebuild ==="
cmake --build "$REPO_WIN\\build_debug" --target mobbrmsd_3ddp_static -j4
echo "=== pyd rebuild ==="
bash "$REPO/build_so3_cmake.sh"
echo "=== DONE ==="
