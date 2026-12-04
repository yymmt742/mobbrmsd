#!/usr/bin/env bash
# Rebuild all mobbrmsd Python extension pyds from source with correct f2cmap.
# Run from Git Bash at repo root.
set -e

REPO=/c/Users/miyukisum/code/mobbrmsd
SITE=$REPO/.venv/Lib/site-packages
PYTHON=$REPO/.venv/Scripts/python.exe

export PATH="/c/TDM-GCC-64/bin:$REPO/.venv/Scripts:$PATH"

FORT=$REPO/src/mobbrmsd_fortran
FORT2D=$FORT/mobbrmsd_2d
FORT3D=$FORT/mobbrmsd_3d

BASE_FFLAGS="-O3 -cpp -std=f2008 -fimplicit-none -fall-intrinsics -fopenmp -DUSE_INT32 -DUSE_REAL64"

# Compile in dependency order from TMPDIR (so CWD mod search finds fresh mods)
compile() {
  local src=$1 flags=$2
  local base=$(basename "$src" .f90)
  echo "  gfortran: $base"
  (cd "$TMPDIR" && gfortran $flags -fPIC -c "$src" -J. -I. -o "${base}.o")
}

f2py_build() {
  local fmap=$1 src=$2 name=$3 lib=$4 flags=$5
  echo "  f2py: $name"
  cp "$fmap" "$TMPDIR/.f2py_f2cmap"
  cd "$TMPDIR"
  FFLAGS="$flags" $PYTHON -m numpy.f2py -c \
    -m "$name" "$src" \
    -I"$TMPDIR" -L"$TMPDIR" -l"$lib" -lgomp \
    --f90flags="$flags"
  local BUILT=$(ls "$TMPDIR"/${name}*.pyd 2>/dev/null | head -1)
  [ -z "$BUILT" ] && { echo "ERROR: .pyd not found for $name"; exit 1; }
  cp "$BUILT" "$SITE/mobbrmsd/${name}.cp314-win_amd64.pyd"
  echo "    -> $SITE/mobbrmsd/${name}.cp314-win_amd64.pyd"
  rm -f "$TMPDIR"/${name}*.pyd
}

# ── 2D double-precision ───────────────────────────────────────────────────────
echo "=== Building 2D sources ==="
FFLAGS2D="$BASE_FFLAGS -DUSE_DIM2"
TMPDIR=$(mktemp -d /tmp/build_2ddp.XXXXXX)

compile "$FORT/mod_kinds.f90"            "$FFLAGS2D"
compile "$FORT/mod_params.f90"           "$FFLAGS2D"
compile "$FORT2D/mod_dimspec_functions.f90" "$FFLAGS2D"
compile "$FORT/mod_group_permutation.f90" "$FFLAGS2D"
compile "$FORT/mod_Hungarian.f90"         "$FFLAGS2D"
compile "$FORT/mod_tree.f90"              "$FFLAGS2D"
compile "$FORT2D/mod_rotation.f90"        "$FFLAGS2D"
compile "$FORT/mod_mol_block.f90"         "$FFLAGS2D"
compile "$FORT/mod_c_matrix.f90"          "$FFLAGS2D"
compile "$FORT/mod_f_matrix.f90"          "$FFLAGS2D"
compile "$FORT/mod_bb_block.f90"          "$FFLAGS2D"
compile "$FORT/mod_bb_list.f90"           "$FFLAGS2D"
compile "$FORT/mod_mobbrmsd_state.f90"    "$FFLAGS2D"
compile "$FORT/mod_mobbrmsd_header.f90"   "$FFLAGS2D"
compile "$FORT/mod_mobbrmsd.f90"          "$FFLAGS2D"
compile "$FORT2D/mod_so3_bb.f90"          "$FFLAGS2D"
compile "$FORT/mod_mobbrmsd_batch_run.f90" "$FFLAGS2D"
compile "$FORT/mod_mobbrmsd_mst.f90"      "$FFLAGS2D"

echo "  ar: libmobbrmsd_2ddp"
ar rcs "$TMPDIR/libmobbrmsd_2ddp.a" "$TMPDIR"/*.o

f2py_build "$REPO/src/mobbrmsd/.f2py_f2cmap_dp" \
  "$REPO/src/mobbrmsd/python_driver.f90" \
  "mobbrmsd_2ddp" "mobbrmsd_2ddp" "$FFLAGS2D"

rm -rf "$TMPDIR"

# ── 3D double-precision ───────────────────────────────────────────────────────
echo "=== Building 3D sources ==="
FFLAGS3D="$BASE_FFLAGS -DUSE_DIM3"
TMPDIR=$(mktemp -d /tmp/build_3ddp.XXXXXX)

compile "$FORT/mod_kinds.f90"            "$FFLAGS3D"
compile "$FORT/mod_params.f90"           "$FFLAGS3D"
compile "$FORT3D/mod_dimspec_functions.f90" "$FFLAGS3D"
compile "$FORT/mod_group_permutation.f90" "$FFLAGS3D"
compile "$FORT/mod_Hungarian.f90"         "$FFLAGS3D"
compile "$FORT/mod_tree.f90"              "$FFLAGS3D"
compile "$FORT3D/mod_rotation.f90"        "$FFLAGS3D"
compile "$FORT3D/mod_constrained_rotation.f90" "$FFLAGS3D"
compile "$FORT/mod_mol_block.f90"         "$FFLAGS3D"
compile "$FORT/mod_c_matrix.f90"          "$FFLAGS3D"
compile "$FORT/mod_f_matrix.f90"          "$FFLAGS3D"
compile "$FORT/mod_so3_axis.f90"          "$FFLAGS3D"
compile "$FORT/mod_so3_radius.f90"        "$FFLAGS3D"
compile "$FORT3D/mod_so3_ao.f90"           "$FFLAGS3D"
compile "$FORT/mod_so3_cs.f90"            "$FFLAGS3D"
compile "$FORT/mod_so3_dfs.f90"           "$FFLAGS3D"
compile "$FORT/mod_bb_block.f90"          "$FFLAGS3D"
compile "$FORT/mod_bb_list.f90"           "$FFLAGS3D"
compile "$FORT/mod_mobbrmsd_state.f90"    "$FFLAGS3D"
compile "$FORT/mod_mobbrmsd_header.f90"   "$FFLAGS3D"
compile "$FORT/mod_mobbrmsd.f90"          "$FFLAGS3D"
compile "$FORT/mod_so3_bb.f90"            "$FFLAGS3D"
compile "$FORT/mod_mobbrmsd_batch_run.f90" "$FFLAGS3D"
compile "$FORT/mod_mobbrmsd_mst.f90"      "$FFLAGS3D"

echo "  ar: libmobbrmsd_3ddp"
ar rcs "$TMPDIR/libmobbrmsd_3ddp.a" "$TMPDIR"/*.o

f2py_build "$REPO/src/mobbrmsd/.f2py_f2cmap_dp" \
  "$REPO/src/mobbrmsd/python_driver.f90" \
  "mobbrmsd_3ddp" "mobbrmsd_3ddp" "$FFLAGS3D"
f2py_build "$REPO/src/mobbrmsd/.f2py_f2cmap_dp" \
  "$REPO/src/mobbrmsd/python_driver_so3.f90" \
  "mobbrmsd_3ddp_so3" "mobbrmsd_3ddp" "$FFLAGS3D"

rm -rf "$TMPDIR"

echo "=== Preprocessing mobbrmsd.py ==="
$PYTHON $REPO/src/preprocessor.py \
  $REPO/src/mobbrmsd/mobbrmsd.py \
  $SITE/mobbrmsd/mobbrmsd.py

echo "=== Done! ==="
