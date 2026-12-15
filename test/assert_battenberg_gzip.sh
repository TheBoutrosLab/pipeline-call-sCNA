#!/bin/bash
# Check compress_intermediates_Battenberg and its published paths on small
# fixtures. Needs nextflow and gzip on PATH. Run from the repository root:
#
#     bash test/assert_battenberg_gzip.sh
set -euo pipefail

output_root="$(mktemp -d)"

nextflow run test/assert_battenberg_gzip.nf --output_root "$output_root"

diff <(find "$output_root" -type f -printf '%P\n' | LC_ALL=C sort) - <<'EXPECTED'
intermediate/compress_intermediates_Battenberg/Battenberg-test_D_T_T.BAFsegmented.txt.gz
intermediate/compress_intermediates_Battenberg/Battenberg-test_D_T_mutantBAF.tab.gz
intermediate/compress_intermediates_Battenberg/Battenberg-test_D_T_sample-g.txt.gz
EXPECTED

echo "Published paths under ${output_root} match"
