#!/usr/bin/env bash
# Build cert_s3_neumann.c at -O0 and -O2 with strict IEEE-754 SSE2 directed-rounding
# flags and no libm, check zero FMA / sqrtsd / x87 / libm, run both binaries, verify
# byte-identical SHA-256 outputs (-O0 == -O2) and exact match with pinned code/cert_*.txt.
#
# Usage: code/build_certs.sh <out_dir>
#   <out_dir>  scratch directory for binaries and outputs (never inside code/).
#
# Signed-by: mik-tf <mik-tf@noreply.invalid>
set -euo pipefail

OUT="${1:?usage: build_certs.sh <out_dir>}"
SRC="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT/O0" "$OUT/O2"

CC="${CC:-gcc}"
FLAGS="-std=c99 -Wall -Wextra -mfpmath=sse -msse2 -mno-fma -fno-fast-math -ffp-contract=off -frounding-math -fno-builtin"
CERTS=(
  "cert_constants.txt"
  "cert_s3_neumann_failure.txt"
  "cert_s3_neumann_sub.txt"
  "cert_s3_neumann_sup_mid.txt"
  "cert_s3_neumann_sup_low.txt"
)

fail=0
for O in O0 O2; do
  bin="$OUT/cert_s3_neumann_$O"
  "$CC" $FLAGS "-$O" "$SRC/cert_s3_neumann.c" -o "$bin"
  fma=$(objdump -d "$bin" | grep -cE '\bv?fn?m(add|sub)' || true)
  sqrtsd=$(objdump -d "$bin" | grep -cE '\bsqrtsd\b' || true)
  x87=$(objdump -d "$bin" | grep -cE $'\t(fld|fstp|fadd|fmul|fdiv|fsqrt)' || true)
  libm=$(ldd "$bin" | grep -c 'libm\.' || true)
  echo "build cert_s3_neumann -$O FMA=$fma libm=$libm sqrtsd=$sqrtsd x87=$x87"
  [ "$fma" = "0" ] || fail=1
  [ "$sqrtsd" = "0" ] || fail=1
  [ "$x87" = "0" ] || fail=1
  [ "$libm" = "0" ] || fail=1
done

"$OUT/cert_s3_neumann_O0" "$OUT/O0" > "$OUT/run_O0.log" 2>&1 &
pid0=$!
"$OUT/cert_s3_neumann_O2" "$OUT/O2" > "$OUT/run_O2.log" 2>&1 &
pid2=$!
wait "$pid0" || { echo "run cert_s3_neumann -O0 FAILED"; fail=1; }
wait "$pid2" || { echo "run cert_s3_neumann -O2 FAILED"; fail=1; }

for f in "${CERTS[@]}"; do
  h0=$(sha256sum "$OUT/O0/$f" | awk '{print $1}')
  h2=$(sha256sum "$OUT/O2/$f" | awk '{print $1}')
  hp=$(sha256sum "$SRC/$f" | awk '{print $1}')
  if [ "$h0" = "$h2" ] && cmp -s "$OUT/O0/$f" "$OUT/O2/$f"; then
    echo "cert $f -O0 == -O2 sha256=$h2"
  else
    echo "cert $f opt-level output DIFFERS"
    fail=1
  fi
  if [ "$h2" = "$hp" ] && cmp -s "$OUT/O2/$f" "$SRC/$f"; then
    echo "pinned $f matches sha256=$hp"
  else
    echo "pinned $f DIFFERS from archived code/$f"
    fail=1
  fi
done

if [ "$fail" = "0" ]; then
  echo "BUILD_CERTS: FMA=0 -O0 == -O2 ALL PASS"
else
  echo "BUILD_CERTS: FAIL"
fi
exit "$fail"
