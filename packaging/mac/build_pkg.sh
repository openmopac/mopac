#!/bin/bash
# Make the Mac installer (.pkg) from a ZIP package of MOPAC, and optionally sign and notarize it.
#
#   build_pkg.sh <mopac-*-mac*.zip> <output folder>
#
# Without the variables below the result is an unsigned .pkg, as in the CI.  For a release, set
#   SIGN_APP        name of the "Developer ID Application: ..." certificate, for the programs
#   SIGN_INSTALLER  name of the "Developer ID Installer: ..." certificate, for the .pkg
#   NOTARY_PROFILE  name under which "xcrun notarytool store-credentials" saved the login
# to sign the programs, make a new ZIP and a .pkg with them, and have Apple notarize both.
# See README.md.
set -euo pipefail

[ $# -eq 2 ] || { sed -n '2,12p' "$0"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
ZIP=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
mkdir -p "$2"; OUT=$(cd "$2" && pwd)
SIGN_APP=${SIGN_APP:-}; SIGN_INSTALLER=${SIGN_INSTALLER:-}; NOTARY_PROFILE=${NOTARY_PROFILE:-}
IDENTIFIER=net.openmopac.mopac

if [ -n "$SIGN_APP$SIGN_INSTALLER$NOTARY_PROFILE" ]; then
  for v in SIGN_APP SIGN_INSTALLER NOTARY_PROFILE; do
    [ -n "${!v}" ] || { echo "ERROR: to sign, set SIGN_APP, SIGN_INSTALLER and NOTARY_PROFILE ($v is missing)"; exit 2; }
  done
fi

WORK=$(mktemp -d); trap 'rm -rf "${WORK:?}"' EXIT
unzip -q "$ZIP" -d "$WORK/unzipped"
NAME=$(basename "$ZIP" .zip)
ROOT=$WORK/unzipped/$NAME
[ -x "$ROOT/bin/mopac" ] || { echo "ERROR: $ZIP has no $NAME/bin/mopac"; exit 1; }
VERSION=$(echo "$NAME" | sed -E 's/^mopac-([0-9.]+)-mac.*$/\1/')
[[ $VERSION =~ ^[0-9]+(\.[0-9]+)+$ ]] || { echo "ERROR: cannot read the version from the name $NAME"; exit 1; }
ARCH=$(lipo -archs "$ROOT/bin/mopac")
# oldest macOS that the programs run on (macOS 11 calls itself 10.16 in older programs)
MINOS=$(otool -l "$ROOT/bin/mopac" | awk '/LC_BUILD_VERSION/{b=1} b && $1=="minos"{print $2; exit} /LC_VERSION_MIN_MACOSX/{m=1} m && $1=="version"{print $2; exit}')
[ "$MINOS" = 10.16 ] && MINOS=11.0
echo "MOPAC $VERSION for $ARCH, macOS $MINOS or later"

# Libraries first, then the programs that load them
PROGRAMS=()
while IFS= read -r f; do PROGRAMS+=("$f"); done < <(find "$ROOT/lib" -type f -name '*.dylib'; find "$ROOT/bin" -type f)
if [ -n "$SIGN_APP" ]; then
  codesign --force --options runtime --timestamp --sign "$SIGN_APP" "${PROGRAMS[@]}"
  codesign --verify --strict --verbose=1 "${PROGRAMS[@]}"
  # the signed programs must still work
  cp "$ROOT/examples/example_scf.mop" "$WORK/"
  "$ROOT/bin/mopac" "$WORK/example_scf.mop" > /dev/null
  grep -q "JOB ENDED NORMALLY" "$WORK/example_scf.out"
  (cd "$WORK/unzipped" && zip -q -r -y "$WORK/signed.zip" "$NAME")
  mv -f "$WORK/signed.zip" "$OUT/$NAME.zip"
fi

# The uninstaller removes the files in this list, and nothing else
cp "$HERE/uninstall-mopac.sh" "$ROOT/"; chmod 755 "$ROOT/uninstall-mopac.sh"
(cd "$ROOT" && find . \( -type f -o -type l \) | sed 's|^\./||' | sort; echo .installed_files) > "$WORK/list"
mv "$WORK/list" "$ROOT/.installed_files"
chmod -R u+w,go+rX "$ROOT"
# No extended attributes, such as the quarantine of a downloaded ZIP: they would go into the .pkg as ._ files
xattr -cr "$ROOT"
export COPYFILE_DISABLE=1

pkgbuild --quiet --root "$ROOT" --install-location /opt/mopac --identifier $IDENTIFIER --version "$VERSION" \
  --ownership recommended --scripts "$HERE/scripts" "$WORK/mopac.pkg"
mkdir "$WORK/resources"; cp "$HERE"/resources/*.html "$WORK/resources/"; cp "$ROOT/LICENSE" "$WORK/resources/LICENSE.txt"
sed -e "s|@VERSION@|$VERSION|g" -e "s|@ARCH@|$ARCH|g" -e "s|@MINOS@|$MINOS|g" -e "s|@IDENTIFIER@|$IDENTIFIER|g" \
  "$HERE/distribution.xml.in" > "$WORK/distribution.xml"
SIGN=(); [ -n "$SIGN_INSTALLER" ] && SIGN=(--sign "$SIGN_INSTALLER" --timestamp)
productbuild --quiet --distribution "$WORK/distribution.xml" --resources "$WORK/resources" --package-path "$WORK" \
  ${SIGN[@]+"${SIGN[@]}"} "$OUT/$NAME.pkg"

if [ -n "$NOTARY_PROFILE" ]; then
  for f in "$OUT/$NAME.pkg" "$OUT/$NAME.zip"; do
    xcrun notarytool submit "$f" --keychain-profile "$NOTARY_PROFILE" --wait | tee "$WORK/notary.log"
    grep -q "status: Accepted" "$WORK/notary.log" || { echo "ERROR: Apple did not accept $f; see: xcrun notarytool log <id> --keychain-profile $NOTARY_PROFILE"; exit 1; }
  done
  xcrun stapler staple "$OUT/$NAME.pkg"     # a ZIP cannot be stapled: the Mac asks Apple on first use
  spctl --assess --type install --verbose=2 "$OUT/$NAME.pkg"
fi
ls -l "$OUT/$NAME".*
