# Mac installer (.pkg)

`build_pkg.sh` makes the installer from a ZIP package made by CPack. The user can install MOPAC

- **for one user**, in `~/opt/mopac`: no administrator needed. A line in `.zshrc` (and `.bash_profile`, if it
  exists) puts it on the path;
- **for all users**, in `/opt/mopac`: needs an administrator. The file `/etc/paths.d/mopac` puts it on the path.

`uninstall-mopac.sh`, in the installed folder, removes what the installer put there and nothing else. For an
installation for all users it asks for the name and password of an administrator in a window, so that it also works
for users who are not administrators themselves.

The CI makes and tests both packages (`test_pkg.sh`), but does not sign them. macOS blocks unsigned installers that
were downloaded with a browser, so the packages of a release should be signed and notarized.

## Signing a release

Once, on the Mac used for releases (needs a membership of the Apple Developer Program):

1. In Xcode, Settings > Accounts > Manage Certificates, make a *Developer ID Application* and a *Developer ID
   Installer* certificate. `security find-identity -v` then lists both names.
2. Save the login for Apple's notary service in the keychain, with an app-specific password from
   https://account.apple.com:
   `xcrun notarytool store-credentials mopac-notary --apple-id <Apple ID> --team-id <team ID>`

For each release, with `mac-dist` and `mac-arm64-dist` downloaded from the CI run of the release commit:

```bash
export SIGN_APP="Developer ID Application: ... (TEAMID)"
export SIGN_INSTALLER="Developer ID Installer: ... (TEAMID)"
export NOTARY_PROFILE=mopac-notary
packaging/mac/build_pkg.sh mac-arm64-dist/mopac-<version>-mac-arm64.zip signed
packaging/mac/build_pkg.sh mac-dist/mopac-<version>-mac.zip signed
```

`signed` then has the `.pkg` and `.zip` files for the release. The script signs the programs, checks that they run,
makes the ZIP and the installer from them, and waits until Apple has accepted both. (On Apple silicon, running the
Intel programs needs Rosetta.)
