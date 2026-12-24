#!/bin/bash
# Install a MOPAC .pkg for the current user, run it, and uninstall it.  Then the same for all users if "sudo"
# works without a password (as in the CI).
#   test_pkg.sh <mopac-*.pkg>
set -euo pipefail
PKG=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
WORK=$(mktemp -d); trap 'rm -rf "${WORK:?}"' EXIT
fail() { echo "ERROR: $*"; exit 1; }
run_example() {
  cp "$1/examples/example_scf.mop" "$WORK/"
  (cd "$WORK" && "$1/bin/mopac" example_scf.mop > /dev/null && grep -q "JOB ENDED NORMALLY" example_scf.out) || fail "$1/bin/mopac does not run"
}
for d in "$HOME/opt/mopac" /opt/mopac; do [ ! -e "$d" ] || [ "$d" = /opt/mopac ] || fail "$d already exists"; done

echo "== for one user, as $(id -un)"
touch "$HOME/.zshrc"; cp -p "$HOME/.zshrc" "$WORK/zshrc"
installer -pkg "$PKG" -target CurrentUserHomeDirectory
run_example "$HOME/opt/mopac"
found=$(zsh -ic 'whence -p mopac' 2>/dev/null | tail -1)
[ "$found" = "$HOME/opt/mopac/bin/mopac" ] || fail "a new shell finds '$found'"
"$HOME/opt/mopac/uninstall-mopac.sh" -y
[ ! -e "$HOME/opt/mopac" ] || fail "$HOME/opt/mopac is still there"
cmp "$HOME/.zshrc" "$WORK/zshrc" || fail ".zshrc is not as it was"

if [ ! -e /opt/mopac ] && sudo -n true 2>/dev/null; then
  echo "== for all users"
  sudo installer -pkg "$PKG" -target /
  run_example /opt/mopac
  [ "$(cat /etc/paths.d/mopac)" = /opt/mopac/bin ] || fail "/etc/paths.d/mopac is not right"
  sudo /opt/mopac/uninstall-mopac.sh -y
  [ ! -e /opt/mopac ] && [ ! -e /etc/paths.d/mopac ] || fail "not everything was removed"
else
  echo "== for all users: not tested (no administrator, or /opt/mopac exists)"
fi
echo "OK"
