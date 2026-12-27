# Sign the Windows packages of a release.  The signing itself is done between the steps of this script, because
# the service that has the certificate is used through a GitHub Action (.github/workflows/sign-windows.yaml):
#
#   unpack    unpack the ZIP package and the parts of the installer, and list the programs to sign
#             ... sign the programs ...
#   pack      make the ZIP package and the installer again, with the signed programs
#             ... sign the installer ...
#   check     check all the signatures, install MOPAC, run it and uninstall it
#
# "testsign" signs with a certificate made on the spot.  The CI uses it to test the other steps.
param(
  [Parameter(Mandatory, Position = 0)][ValidateSet('unpack', 'pack', 'check', 'testsign')][string] $Action,
  [Parameter(Mandatory)][string] $Work,   # folder for the unpacked files; the packages go in its folder "out"
  [string] $Zip,                          # unpack: the ZIP package
  [string] $Parts,                        # unpack: folder with the installer's folders "config" and "packages"
  [string] $Publisher,                    # check: the name that the certificate must have
  [switch] $Test                          # check: accept the certificate of "testsign"
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$TestName = 'MOPAC test certificate'

# The programs and library of MOPAC.  Intel's OpenMP library, libiomp5md.dll, is not ours to sign.
function Get-Programs([string] $Folder) {
  Get-ChildItem -Path $Folder -Recurse -File |
    Where-Object { $_.Name -match '^mopac.*\.(exe|dll)$' } | Sort-Object Name | ForEach-Object { $_.FullName }
}

function Invoke-Program([string] $Program, [string[]] $Arguments) {
  Write-Host "> $Program $Arguments"
  $p = Start-Process -FilePath $Program -ArgumentList $Arguments -NoNewWindow -Wait -PassThru
  if ($p.ExitCode -ne 0) { throw "$Program ended with exit code $($p.ExitCode)" }
}

function Assert-Signed([string[]] $Files) {
  foreach ($f in $Files) {
    $s = Get-AuthenticodeSignature -LiteralPath $f
    $name = if ($s.SignerCertificate) { $s.SignerCertificate.GetNameInfo('SimpleName', $false) } else { '-' }
    Write-Host ("{0,-22} {1,-14} {2}" -f (Split-Path $f -Leaf), $s.Status, $name)
    if ($Test) {
      # Windows does not trust the test certificate, but a changed file would give HashMismatch
      if ($name -ne $TestName -or $s.Status -notin 'Valid', 'UnknownError', 'NotTrusted') { throw "$f is not signed: $($s.StatusMessage)" }
    } else {
      if ($s.Status -ne 'Valid') { throw "$f has no valid signature: $($s.StatusMessage)" }
      if ($name -ne $Publisher) { throw "$f is signed by '$name', not by '$Publisher'" }
      # The certificates are valid for three days: without a time stamp, the signature would end with them
      if (-not $s.TimeStamperCertificate) { throw "$f has no time stamp" }
    }
  }
}

$list = Join-Path $Work 'to_sign.txt'
$out = Join-Path $Work 'out'

if ($Action -eq 'unpack') {
  if (Test-Path $Work) { throw "$Work already exists" }
  New-Item -ItemType Directory -Path $Work, $out | Out-Null
  $Work = (Resolve-Path $Work).Path
  $name = [IO.Path]::GetFileNameWithoutExtension((Get-Item $Zip).Name)
  Set-Content (Join-Path $Work 'name.txt') $name
  Expand-Archive -Path $Zip -DestinationPath (Join-Path $Work 'zip')
  if (-not (Test-Path $Parts)) { throw "there is no folder $Parts" }
  $config = @(Get-ChildItem -Path $Parts -Recurse -File -Filter 'config.xml' | Where-Object { $_.Directory.Name -eq 'config' })
  if ($config.Count -ne 1) { throw "$Parts has $($config.Count) files config\config.xml instead of 1" }
  Copy-Item -Recurse -Path $config[0].Directory.Parent.FullName -Destination (Join-Path $Work 'parts')

  $a = @(Get-Programs (Join-Path $Work 'zip')); $b = @(Get-Programs (Join-Path $Work 'parts'))
  if ($a.Count -eq 0) { throw "no programs in $Zip" }
  # Both packages must have the same programs
  $ha = $a | ForEach-Object { (Split-Path $_ -Leaf) + ' ' + (Get-FileHash $_).Hash }
  $hb = $b | ForEach-Object { (Split-Path $_ -Leaf) + ' ' + (Get-FileHash $_).Hash }
  if (($ha -join "`n") -ne ($hb -join "`n")) { throw "the ZIP package and the installer have different programs:`n$($ha -join "`n")`n`n$($hb -join "`n")" }
  $files = $a + $b
  Set-Content $list $files
  Write-Host "To sign:`n$($files -join "`n")"
  if ($env:GITHUB_OUTPUT) {
    Add-Content $env:GITHUB_OUTPUT "files<<END_OF_FILES`n$($files -join "`n")`nEND_OF_FILES"
    Add-Content $env:GITHUB_OUTPUT "installer=$(Join-Path $Work "out\$name.exe")"
  }
  exit 0
}

$Work = (Resolve-Path $Work).Path
$name = Get-Content (Join-Path $Work 'name.txt')
$installer = Join-Path $out "$name.exe"

if ($Action -eq 'testsign') {
  $mine = { Get-ChildItem Cert:\CurrentUser\My | Where-Object { $_.Subject -eq "CN=$TestName" } | Select-Object -First 1 }
  if (-not (& $mine)) {
    New-SelfSignedCertificate -Subject "CN=$TestName" -Type CodeSigningCert -CertStoreLocation Cert:\CurrentUser\My | Out-Null
  }
  # Read it from the store, in case PowerShell 7 made it in a separate process and returned only a copy
  $cert = & $mine
  if (-not $cert) { throw 'the test certificate was not made' }
  $files = if (Test-Path $installer) { @($installer) } else { @(Get-Content $list) }
  foreach ($f in $files) { Set-AuthenticodeSignature -LiteralPath $f -Certificate $cert -HashAlgorithm SHA256 | Out-Null }
}

if ($Action -eq 'pack') {
  foreach ($f in Get-Content $list) {
    if ((Get-AuthenticodeSignature -LiteralPath $f).Status -eq 'NotSigned') { throw "$f is not signed" }
  }
  Push-Location (Join-Path $Work 'zip')
  try {
    & cmake -E tar cf (Join-Path $out "$name.zip") --format=zip (Get-ChildItem -Name)
    if ($LASTEXITCODE -ne 0) { throw 'the ZIP package was not made' }
  } finally { Pop-Location }
  $p = Join-Path $Work 'parts'
  & binarycreator -c (Join-Path $p 'config\config.xml') -p (Join-Path $p 'packages') --offline-only $installer
  if ($LASTEXITCODE -ne 0 -or -not (Test-Path $installer)) { throw 'the installer was not made' }
}

if ($Action -eq 'check') {
  if (-not $Test -and -not $Publisher) { throw 'give the name of the publisher' }
  $c = Join-Path $Work 'check'
  if (Test-Path $c) { throw "$c already exists" }
  Write-Host '== ZIP package'
  Expand-Archive -Path (Join-Path $out "$name.zip") -DestinationPath (Join-Path $c 'zip')
  $programs = @(Get-Programs (Join-Path $c 'zip'))
  if ($programs.Count * 2 -ne @(Get-Content $list).Count) { throw "the ZIP package has $($programs.Count) programs" }
  Assert-Signed $programs

  Write-Host '== installer'
  Assert-Signed @($installer)
  $root = Join-Path $c 'installed'
  Invoke-Program $installer @('install', '--root', "`"$root`"", '--accept-licenses', '--default-answer', '--confirm-command')
  $installed = @(Get-Programs (Join-Path $root 'bin'))
  if ($installed.Count -ne $programs.Count) { throw "$($installed.Count) programs were installed instead of $($programs.Count)" }
  Assert-Signed $installed

  Write-Host '== run'
  Copy-Item (Join-Path $root 'examples\example_scf.mop') $c
  Invoke-Program (Join-Path $root 'bin\mopac.exe') @("`"$(Join-Path $c 'example_scf.mop')`"")
  if (-not (Select-String -Quiet -SimpleMatch 'JOB ENDED NORMALLY' (Join-Path $c 'example_scf.out'))) { throw 'the example did not end normally' }

  # The Qt Installer Framework makes the uninstaller on the user's computer, without a signature.
  # It is not a downloaded file, so SmartScreen does not check it.
  Write-Host '== uninstall'
  $uninstaller = Join-Path $root 'uninstall-mopac.exe'
  Write-Host "signature of the uninstaller: $((Get-AuthenticodeSignature -LiteralPath $uninstaller).Status)"
  Invoke-Program $uninstaller @('purge', '--default-answer', '--confirm-command')
  if (Test-Path (Join-Path $root 'bin\mopac.exe')) { throw 'MOPAC is still installed' }
  Get-ChildItem $out | ForEach-Object { Write-Host "$((Get-FileHash $_).Hash)  $($_.Name)" }
}
exit 0
