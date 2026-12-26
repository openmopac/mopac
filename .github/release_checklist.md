MOPAC presently uses semantic version with the usual criteria for major/minor/patch releases.
The standard practice has been to label the version in the main branch as the last released version and update versions immediately prior to a release.
The usual steps of a release are:

1. Update the version number and release date in CITATION.cff in a Pull Request.
   The CMake build system propagates the version info from the CITATION.cff file into the executable and release artifacts.

2. Collect the release artifacts from the GitHub Action that merges the version-update PR into the main branch.
   There are 8 files: a graphical installer and simple archive for each of Linux, Windows, Mac with Apple silicon and Mac with Intel processors.
   Sign and notarize the Mac files as described in packaging/mac/README.md.
   Sign the Windows files as described in packaging/windows/README.md.

3. Make the release through the GitHub Release system, which requires you to place a tag right after the most recent commit in the web form.
   The release artifacts can be added to the release as it is being prepared in the web form (preferred) or they can be added after the release has been made.
   There is no standard format for the release notes, they can simply include the automated list of PRs since the last release and/or include a statement summarizing the changes.

4. Update the links and version information on https://openmopac.net/download/ by commiting an update to /content/download/_index.md at https://github.com/openmopac/openmopac.github.io/.

5. Conda-forge and Zenodo will automatically update when the MOPAC version is updated, which can take a few hours.
   It is possible to make a PR to update the Conda-forge recipe if you want it to go faster.
   Either Sebastian Ehlert or Jonathan Moussa need to approve the conda-forge recipe update (they are the maintainers),
   although it seems like the system is getting more automated and may auto-accept recipe updates that are simply version bumps.

6. If the MOPAC version update includes any changes to the API (e.g. API bug fixes), then https://github.com/openmopac/mopactools should also be updated.
   The minimal update is a mopactools patch release that increases the MOPAC version pin to make sure that up-to-date users avoid known, corrected API bugs.
