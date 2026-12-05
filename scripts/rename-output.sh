#!/usr/bin/env bash
# Salin PDF hasil render ke nama bertanggal.
#
# Latar: Quarto menjalankan xelatex beberapa kali pada berkas kerja yang sama
# (_output/skripsi.pdf) tanpa penguncian. Bila ada render lain berjalan
# bersamaan (mis. render-on-save VS Code), berkas dapat terbaca saat masih
# ditulis sehingga salinannya terpotong (tanpa %%EOF). Skrip ini menunggu PDF
# selesai ditulis, lalu menyalin secara atomik sehingga tidak pernah
# menghasilkan berkas kosong/terpotong.

set -euo pipefail

SRC="_output/skripsi.pdf"
DATE=$(date +%Y-%m-%d)
DST="_output/skripsi-${DATE}.pdf"
TIMEOUT=${PDF_WAIT_TIMEOUT:-30}

if [[ ! -f "$SRC" ]]; then
  echo "rename-output: $SRC tidak ditemukan, dilewati." >&2
  exit 0
fi

# Tunggu sampai PDF lengkap (diakhiri %%EOF) atau waktu habis.
elapsed=0
while true; do
  if [[ -s "$SRC" ]] && tail -c 1024 "$SRC" 2>/dev/null | grep -q '%%EOF'; then
    break
  fi
  if (( elapsed >= TIMEOUT )); then
    echo "rename-output: $SRC belum lengkap setelah ${TIMEOUT}s, salinan dilewati." >&2
    exit 0
  fi
  sleep 0.5
  elapsed=$(( elapsed + 1 ))
done

# Salin ke berkas sementara lalu ganti nama secara atomik.
TMP="${DST}.tmp.$$"
trap 'rm -f "$TMP"' EXIT
cp -- "$SRC" "$TMP"
mv -f -- "$TMP" "$DST"
trap - EXIT

echo "rename-output: salinan lengkap -> $DST"
