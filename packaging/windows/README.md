# Signing the Windows packages

The CI makes the Windows packages, `mopac-<version>-win.exe` (the installer) and `mopac-<version>-win.zip`, but does
not sign them. For a release, the workflow *Sign Windows packages* takes the packages of the CI run of the release
commit, signs the programs, makes the ZIP file and the installer again with the signed programs, signs the installer,
and checks the result. It uses Microsoft's
[Artifact Signing](https://learn.microsoft.com/azure/artifact-signing/quickstart) service (formerly Trusted Signing),
which keeps the certificate: there is no key to store.

What a signature does:

- Windows shows the name of the publisher when the installer starts, instead of "Unknown publisher".
- SmartScreen can still warn about a new installer that was downloaded with a browser, until enough people have used
  it. That reputation carries over to later releases only if they are signed under the same name.

Not signed: Intel's `libiomp5md.dll`, which is not ours, and the uninstaller, which the Qt Installer Framework makes on
the user's computer. SmartScreen does not check the uninstaller, since it is not a downloaded file, but Windows shows
"Unknown publisher" for it.

## For each release

1. Open the CI run of the release commit on `main` and copy its number, the last part of its web address.
2. In *Actions* > *Sign Windows packages* > *Run workflow*, choose the branch `main` and give that number.
3. Approve the run when GitHub asks for it.
4. Download `windows-dist-signed` from the finished run. It has the two files for the release.

The workflow refuses packages that do not come from a successful CI run of a push to `main`.

## Setting it up, once

The certificate can be in the name of a person (in the USA or Canada) or of an organization.
The names of the menus can change; the link above has Microsoft's current instructions.

In the [Azure portal](https://portal.azure.com):

1. Make an Azure account with a *pay-as-you-go* subscription. Free, trial and sponsored subscriptions do not work. For a
   certificate in the name of a person, the billing account must be of the type *Individual*, with the name and address
   as they are on the identity document.
2. In *Subscriptions* > (the subscription) > *Resource providers*, register `Microsoft.CodeSigning`.
3. Under *Artifact Signing Accounts*, create an account with the pricing tier *Basic*. Billing starts here. Note the name
   of the account and its region. Give its resource group a different name: the steps below are in the menu of the
   account, not in that of the resource group, and with the same name the two are easy to mix up.
4. In the account, *Access control (IAM)*, give yourself the role *Artifact Signing Identity Verifier*.
5. In the account, *Identity validations*, choose *Individual* (or *Organization*) in the list at the top first, then
   *New identity* > *Public*, and follow the link of the verification when its status is *Action Required*.
6. When the status is *Completed*, make a certificate profile of the type *Public Trust* under *Certificate profiles*.
7. Under *Microsoft Entra ID* > *App registrations*, register an application, for example `mopac-signing`. It needs no
   password. In its *Certificates & secrets* > *Federated credentials*, add one for GitHub Actions with the organization
   `openmopac`, the repository `mopac`, the entity type *Environment* and the environment `windows-signing`. If the form
   also asks for the numeric IDs, they are 83091952 for the organization and 177640376 for the repository. The *subject
   identifier* must be exactly `repo:openmopac/mopac:environment:windows-signing`: edit it if the form puts the numbers
   in it, since GitHub sends the names.
8. In the signing account, *Access control (IAM)*, give this application the role *Artifact Signing Certificate Profile
   Signer*.

In the GitHub repository, *Settings* > *Environments*:

1. Make the environment `windows-signing`. Add the people who may approve a signing as *required reviewers*, and allow
   only the branch `main` for deployments.
2. Add these *environment variables*. None of them is secret.

| variable | value |
|---|---|
| `AZURE_CLIENT_ID` | the *Application (client) ID* of the application |
| `AZURE_TENANT_ID` | its *Directory (tenant) ID* |
| `AZURE_SUBSCRIPTION_ID` | the ID of the subscription |
| `SIGNING_ENDPOINT` | the address for the region of the account, such as `https://eus.codesigning.azure.net/` for East US |
| `SIGNING_ACCOUNT` | the name of the signing account |
| `SIGNING_PROFILE` | the name of the certificate profile |
| `SIGNING_PUBLISHER` | the name after `CN=` in the certificate profile, without the rest of the line |

The certificates of the service are valid for three days and are renewed by themselves. The time stamp in each
signature keeps it valid after that. The identity validation has to be renewed when Microsoft asks for it.

## Testing

`sign_release.ps1` does everything except the signing itself. The CI runs all its steps with a test certificate, including
installing, running and uninstalling MOPAC, so that a problem shows up before a release.
