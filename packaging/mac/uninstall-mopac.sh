#!/bin/bash
# Uninstall the MOPAC in the folder of this script.  Use -y to skip the question.
# Only files that the installer put there are removed.
main() {
  set -u
  local dir identifier=net.openmopac.mopac answer f volume bin line text
  dir=$(cd "$(dirname "$0")" && pwd -P) || exit 1
  if [ ! -f "$dir/.installed_files" ] || [ ! -f "$dir/bin/mopac" ]; then
    echo "$dir does not look like an installed MOPAC: nothing removed."; exit 1
  fi
  if [ "${1:-}" != -y ]; then
    read -r -p "Remove MOPAC from $dir? [y/N] " answer
    case $answer in [yY]*) ;; *) echo "Nothing removed."; exit 0;; esac
  fi
  if [ ! -w "$dir" ]; then
    # Installed for all users.  Ask for an administrator in a window, where the name of another account can
    # be given: "sudo" does not work for users who are not administrators themselves.
    echo "MOPAC was installed for all users: please give the name and password of an administrator."
    osascript -e 'on run argv' \
              -e 'do shell script (quoted form of item 1 of argv) & " -y" with administrator privileges' \
              -e 'end run' "$dir/uninstall-mopac.sh" && exit 0
    echo "Not removed. An administrator can also run: sudo \"$dir/uninstall-mopac.sh\""
    exit 1
  fi
  cd "$dir" || exit 1
  while IFS= read -r f; do
    case $f in /*|*..*|'') continue;; esac
    rm -f -- "./${f:?}"
  done < <(cat .installed_files)
  find . -depth -type d -empty -delete 2>/dev/null
  cd / || exit 1
  [ -d "$dir" ] && rmdir "${dir:?}" 2>/dev/null
  # the installer makes the folder opt of the home folder if there is none; rmdir removes it only if it is empty
  if [ "$dir" = "$HOME/opt/mopac" ] && [ ! -d "$dir" ]; then rmdir "$HOME/opt" 2>/dev/null; fi
  bin=$dir/bin
  if [ "$(id -u)" -eq 0 ]; then
    volume=/
    if [ "$(cat /etc/paths.d/mopac 2>/dev/null)" = "$bin" ]; then rm -f /etc/paths.d/mopac; fi
  else
    volume=$HOME
    line="export PATH=\"$bin:\$PATH\" # MOPAC installer"
    for f in "$HOME/.zshrc" "$HOME/.bash_profile"; do
      if grep -qsxF "$line" "$f"; then
        # write into the same file, so that its permissions, or a link to it, stay as they are
        text=$(grep -vxF "$line" "$f"; echo .)
        printf '%s' "${text%.}" > "$f"
      fi
    done
  fi
  if pkgutil --volume "$volume" --pkg-info "$identifier" > /dev/null 2>&1; then
    pkgutil --volume "$volume" --forget "$identifier" > /dev/null
  fi
  if [ -d "$dir" ]; then
    echo "MOPAC is removed. These files are not from the installer and were kept:"
    find "$dir" -type f
  else
    echo "MOPAC is removed."
  fi
  exit 0
}
main "$@"
