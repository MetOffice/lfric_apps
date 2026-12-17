#!/usr/bin/env bash

set -eou pipefail

# Exclude Mesh2d variables as these are randomised integers created by XIOS
nccmp -Fdf --var-diff-count=1 --exclude=Mesh2d,Mesh2d_edge_nodes $KGO_DIR/checkpoint_um2lfric_000001.nc $SUITE_DIR/checkpoint_um2lfric_000001.nc
