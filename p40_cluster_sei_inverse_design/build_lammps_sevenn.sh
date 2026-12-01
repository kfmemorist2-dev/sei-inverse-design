#!/bin/bash
set -e
cd <P40_SERVER_ROOT>/sei_inverse_design
PY=./runtime/p40_CPU_portable_v1_20261105/bin/python
SEVENN_PATCH=./runtime/p40_CPU_portable_v1_20261105/bin/sevenn_patch_lammps
if [ ! -d lammps_src ]; then
  curl -sL -o /tmp/lammps.tar.gz https://codeload.github.com/lammps/lammps/tar.gz/refs/tags/stable_2Aug2023_update4
  file /tmp/lammps.tar.gz | grep -q gzip || { echo TARBALL_NOT_GZIP; exit 3; }
  tar xzf /tmp/lammps.tar.gz
  mv lammps-stable_2Aug2023_update4 lammps_src
fi
$SEVENN_PATCH lammps_src 2>&1 | tail -5
mkdir -p lammps_src/build
cd lammps_src/build
cmake ../cmake -DCMAKE_PREFIX_PATH=<P40_SERVER_ROOT>/data/envs/pytorch-p40-cu121/lib/python3.12/site-packages/torch -DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=yes -DBUILD_OMP=yes -DPKG_MANYBODY=yes -DPKG_EXTRA-PAIR=yes -DPKG_ML-SNAP=yes -DFFT=FFTW3 -DFFT_PACK=array 2>&1 | tail -3
make -j16 lmp 2>&1 | tail -3
./lmp -h 2>/dev/null | grep -o "e3gnn" | head -1 && echo E3GNN_OK
cp -f lmp <P40_SERVER_ROOT>/sei_inverse_design/lmp_sevenn
echo BUILD_DONE
