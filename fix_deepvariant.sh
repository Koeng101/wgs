#!/bin/bash
# fix_deepvariant.sh -- repair the broken brew DeepVariant (antomicblitz/deepvariant) so its
# binaries actually run. The formula's bazel "par" binaries fail out of the box because:
#   1) ~/.deepvariant/bin is left empty (run_deepvariant.py expects the binaries there),
#   2) the par stub re-execs hardcoded /usr/bin/python3 (system 3.9, too old for the deps),
#   3) the venv's protobuf-3.20.3 nspkg.pth shadows the runfiles' C++ protobuf 4.21.9
#      (DeepVariant needs the cpp impl; tensorflow 2.13 accepts protobuf 4.x),
#   4) the bazel runfiles library returns None without RUNFILES_DIR set.
# This installs wrapper scripts in ~/.deepvariant/bin that run the real <tool>.py with the venv's
# Python 3.10, -S (skip the shadowing .pth), a combined PYTHONPATH, cpp protobuf, and RUNFILES_DIR.
# Re-run after any `brew (re)install deepvariant`.  Validate with: deepvariant-quicktest
set -euo pipefail

CELLAR="$(brew --prefix)/Cellar/deepvariant"
VER="$(ls "$CELLAR" | sort -V | tail -1)"
VENV="$CELLAR/$VER/libexec/venv"
LB="$CELLAR/$VER/libexec/bin"
PYV="$(ls "$VENV/lib" | grep -m1 '^python3')"   # e.g. python3.10
echo "deepvariant $VER  venv=$VENV  ($PYV)"

mkdir -p ~/.deepvariant/extracted ~/.deepvariant/bin
for name in make_examples call_variants postprocess_variants vcf_stats_report; do
  zip="$LB/$name.zip"; [ -f "$zip" ] || zip="$LB/$name"
  [ -f "$zip" ] || { echo "  $name: no par, skip"; continue; }
  rm -rf ~/.deepvariant/extracted/"$name"
  mkdir -p ~/.deepvariant/extracted/"$name"
  unzip -oq "$zip" -d ~/.deepvariant/extracted/"$name"
  entry="$HOME/.deepvariant/extracted/$name/runfiles/com_google_deepvariant/deepvariant/$name.py"
  [ -f "$entry" ] || { echo "  $name: entry .py missing, skip"; continue; }
  cat > ~/.deepvariant/bin/"$name" <<WRAP
#!/bin/bash
RF="\$HOME/.deepvariant/extracted/$name/runfiles"
VENV="$VENV"
export RUNFILES_DIR="\$RF"
export PYTHONPATH="\$RF/com_google_protobuf/python:\$RF/com_google_deepvariant:\$RF/absl_py:\$RF/six_archive:\$RF:\$VENV/lib/$PYV/site-packages"
export PROTOCOL_BUFFERS_PYTHON_IMPLEMENTATION=cpp
exec "\$VENV/bin/$PYV" -S "$entry" "\$@"
WRAP
  chmod +x ~/.deepvariant/bin/"$name"
  echo "  $name: wrapper installed"
done
echo "Done. Validate with:  deepvariant-quicktest   (expect 'PASSED')"
