#!/usr/bin/env bash
# Rebuild libmobbrmsd_3ddp.a and mobbrmsd_3ddp_so3.pyd after editing python_driver_so3.f90
# Run from WSL at repo root: wsl bash rebuild_so3_pyd_wsl.sh
#
# IMPORTANT: build_so3 uses WSL Linux gfortran (ELF objects).
# build_so3_win uses Windows TDM-GCC gfortran (PE/COFF objects) so the .a can
# be linked by TDM-GCC when f2py builds the .pyd.
set -e

REPO=/mnt/c/Users/miyukisum/code/mobbrmsd
BUILD_SO3_WIN=$REPO/build_so3_win
SITE=$REPO/.venv/Lib/site-packages
PYTHON=$REPO/.venv/Scripts/python.exe
export PATH="$REPO/.venv/Scripts:$PATH"
WIN_SCRIPTS=$(wslpath -w "$REPO/.venv/Scripts")
export PATH="$PATH;$WIN_SCRIPTS"

WIN_REPO=$(wslpath -m "$REPO")
WIN_BUILD_SO3=$(wslpath -m "$BUILD_SO3_WIN")
WIN_CMAKE="$WIN_REPO/.venv/Scripts/cmake.exe"
WIN_NINJA="$WIN_REPO/.venv/Scripts/ninja.exe"
WIN_GFORTRAN="C:/TDM-GCC-64/bin/gfortran.exe"
WIN_GCC="C:/TDM-GCC-64/bin/gcc.exe"

echo "=== Step 1a: Configure Windows-native cmake (TDM-GCC) if needed ==="
if [ ! -f "$BUILD_SO3_WIN/CMakeCache.txt" ]; then
    CFGBAT=$(wslpath -m "$REPO")/configure_so3_win.bat
    printf '@echo off\r\n' > "$(wslpath "$CFGBAT")"
    printf '"%s" -S "%s" -B "%s" -G Ninja -DCMAKE_MAKE_PROGRAM="%s" -DCMAKE_Fortran_COMPILER="%s" -DCMAKE_C_COMPILER="%s" -DCMAKE_BUILD_TYPE=Release\r\n' \
        "$WIN_CMAKE" "$WIN_REPO" "$WIN_BUILD_SO3" "$WIN_NINJA" "$WIN_GFORTRAN" "$WIN_GCC" \
        >> "$(wslpath "$CFGBAT")"
    cmd.exe /c "$(wslpath -w "$REPO/configure_so3_win.bat")"
fi

echo "=== Step 1b: Build Windows-native static library ==="
BUILDBAT=$(wslpath -m "$REPO")/build_so3_win.bat
printf '@echo off\r\n' > "$(wslpath "$BUILDBAT")"
printf '"%s" --build "%s" --target mobbrmsd_3ddp_static -j4\r\n' \
    "$WIN_CMAKE" "$WIN_BUILD_SO3" \
    >> "$(wslpath "$BUILDBAT")"
cmd.exe /c "$(wslpath -w "$REPO/build_so3_win.bat")"

MODDIR=$BUILD_SO3_WIN/src/mobbrmsd_fortran/3ddp/mod_files
LIBDIR=$BUILD_SO3_WIN/src/mobbrmsd_fortran/static
FMAP=$REPO/src/mobbrmsd/.f2py_f2cmap_dp

FFLAGS="-O3 -cpp -std=f2008 -fimplicit-none -fall-intrinsics -fopenmp"

echo "=== Step 2: Build pyd with f2py (Windows paths) ==="
WIN_MODDIR=$(wslpath -m "$MODDIR")
WIN_LIBDIR=$(wslpath -m "$LIBDIR")
WIN_DRIVER="$WIN_REPO/src/mobbrmsd/python_driver_so3.f90"
WIN_PYTHON=$(wslpath -m "$PYTHON")

WIN_TMPDIR="$WIN_REPO/build_f2py_tmp"
TMPDIR=$(wslpath "$WIN_TMPDIR")
mkdir -p "$TMPDIR"
cp "$FMAP" "$TMPDIR/.f2py_f2cmap"

# Run f2py via cmd.exe so Windows PATH includes venv/Scripts (meson.exe lives there).
BATFILE="$TMPDIR/run_f2py.bat"
printf '@echo off\r\n' > "$BATFILE"
printf 'set PATH=%s;%%PATH%%\r\n' "$WIN_SCRIPTS" >> "$BATFILE"
printf 'cd /D "%s"\r\n' "$WIN_TMPDIR" >> "$BATFILE"
printf 'set FFLAGS=%s\r\n' "$FFLAGS" >> "$BATFILE"
printf '"%s" -m numpy.f2py -c -m mobbrmsd_3ddp_so3 "%s" -I"%s" -L"%s" -lmobbrmsd_3ddp -lgomp --f90flags="%s"\r\n' \
    "$WIN_PYTHON" "$WIN_DRIVER" "$WIN_MODDIR" "$WIN_LIBDIR" "$FFLAGS" >> "$BATFILE"

cmd.exe /c "$(wslpath -w "$BATFILE")"

BUILT=$(ls "$TMPDIR"/mobbrmsd_3ddp_so3*.pyd 2>/dev/null | head -1)
if [ -z "$BUILT" ]; then
  echo "ERROR: .pyd not found in $TMPDIR"
  ls -la "$TMPDIR"
  exit 1
fi

OUTFILE="$SITE/mobbrmsd/mobbrmsd_3ddp_so3.cp314-win_amd64.pyd"
echo "=== Step 3: Install pyd to $OUTFILE ==="
cp "$BUILT" "$OUTFILE"
rm -rf "$TMPDIR"

echo "=== Step 4: Run preprocessor on mobbrmsd.py ==="
WIN_PREPROCESSOR=$(wslpath -m "$REPO/src/preprocessor.py")
WIN_MOBBRMSD_SRC=$(wslpath -m "$REPO/src/mobbrmsd/mobbrmsd.py")
WIN_MOBBRMSD_SITE=$(wslpath -m "$SITE/mobbrmsd/mobbrmsd.py")
"$WIN_PYTHON" "$WIN_PREPROCESSOR" "$WIN_MOBBRMSD_SRC" "$WIN_MOBBRMSD_SITE"

echo "=== Done! ==="
