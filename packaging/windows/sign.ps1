# Sign Windows programs with Azure Artifact Signing (Authenticode, timestamped): build.ps1 calls it for STAnnotator.exe
# and stagent.exe, Inno Setup for the installer and its uninstaller. It does nothing to a build without these settings:
#
#   ARTIFACT_SIGNING_ENDPOINT   the account's endpoint, e.g. https://eus.codesigning.azure.net
#   ARTIFACT_SIGNING_ACCOUNT    the Artifact Signing account (stannotator-signing)
#   ARTIFACT_SIGNING_PROFILE    its certificate profile (stannotator)
#   ARTIFACT_SIGNING_DLIB       bin\x64\Azure.CodeSigning.Dlib.dll of the Microsoft.ArtifactSigning.Client package
#                               (needs the .NET 10 runtime)
#
# The sign-in: in GitHub Actions (a job with "id-token: write" and AZURE_CLIENT_ID, AZURE_TENANT_ID set) a fresh GitHub
# OIDC token for every call, exchanged by the app registration's federated credential (Workload Identity); the token
# is fetched here, not at the start of the job, since the build takes longer than it lives. Elsewhere the dlib's
# DefaultAzureCredential (az login, Visual Studio, ...).
#
#     powershell -ExecutionPolicy Bypass -File packaging\windows\sign.ps1 dist\STAnnotator\STAnnotator.exe ...
param([Parameter(Mandatory = $true, ValueFromRemainingArguments = $true)][string[]]$Files)
$ErrorActionPreference = "Stop"

foreach ($name in "ARTIFACT_SIGNING_ENDPOINT", "ARTIFACT_SIGNING_ACCOUNT", "ARTIFACT_SIGNING_PROFILE", "ARTIFACT_SIGNING_DLIB") {
    if (-not [Environment]::GetEnvironmentVariable($name)) { throw "sign.ps1: $name is not set" }
}
if (-not (Test-Path $env:ARTIFACT_SIGNING_DLIB)) { throw "sign.ps1: no dlib at $env:ARTIFACT_SIGNING_DLIB" }

# the newest x64 signtool of the Windows SDK (the dlib is x64)
$signtool = Get-ChildItem "${env:ProgramFiles(x86)}\Windows Kits\10\bin\*\x64\signtool.exe" -ErrorAction SilentlyContinue |
    Where-Object { $_.Directory.Parent.Name -match '^\d+(\.\d+)+$' } |
    Sort-Object { [version]$_.Directory.Parent.Name } -Descending | Select-Object -First 1
if (-not $signtool) { throw "sign.ps1: signtool.exe of the Windows SDK not found" }

$work = Join-Path ([IO.Path]::GetTempPath()) ("artifact-signing-" + [guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force $work | Out-Null
try {
    $metadata = [ordered]@{
        Endpoint               = $env:ARTIFACT_SIGNING_ENDPOINT
        CodeSigningAccountName = $env:ARTIFACT_SIGNING_ACCOUNT
        CertificateProfileName = $env:ARTIFACT_SIGNING_PROFILE
    }
    if ($env:ACTIONS_ID_TOKEN_REQUEST_URL) {
        # GitHub Actions: a new OIDC token for Entra ID, handed to the dlib's WorkloadIdentityCredential
        $uri = "$($env:ACTIONS_ID_TOKEN_REQUEST_URL)&audience=api://AzureADTokenExchange"
        $token = (Invoke-RestMethod -Uri $uri -Headers @{ Authorization = "bearer $($env:ACTIONS_ID_TOKEN_REQUEST_TOKEN)" }).value
        $tokenFile = Join-Path $work "oidc-token"
        [IO.File]::WriteAllText($tokenFile, $token)
        $env:AZURE_FEDERATED_TOKEN_FILE = $tokenFile
        # skip the sign-ins tried before or instead of it (a managed identity probe can take a while); the environment
        # credential (no secret here) passes at once, and the Azure CLI comes after it
        $metadata.ExcludeCredentials = @("ManagedIdentityCredential", "SharedTokenCacheCredential", "VisualStudioCredential",
            "VisualStudioCodeCredential", "AzurePowerShellCredential", "AzureDeveloperCliCredential", "InteractiveBrowserCredential")
    }
    $metadataFile = Join-Path $work "metadata.json"
    [IO.File]::WriteAllText($metadataFile, ($metadata | ConvertTo-Json))

    foreach ($file in $Files) {
        $path = (Resolve-Path $file).Path
        Write-Host "== signing $path"
        # a few attempts: the timestamp server or a virus scan holding the file just written can fail one
        $signed = $false
        for ($i = 1; $i -le 3 -and -not $signed; $i++) {
            & $signtool.FullName sign /v /fd SHA256 /tr "http://timestamp.acs.microsoft.com" /td SHA256 `
                /dlib $env:ARTIFACT_SIGNING_DLIB /dmdf $metadataFile $path
            if ($LASTEXITCODE -eq 0) { $signed = $true }
            elseif ($i -lt 3) { Write-Host "signing attempt $i failed (exit code $LASTEXITCODE); trying again in 15 s"; Start-Sleep -Seconds 15 }
        }
        if (-not $signed) { throw "sign.ps1: signing $path failed" }
        $sig = Get-AuthenticodeSignature $path
        if ($sig.Status -ne "Valid") { throw "sign.ps1: $path is not validly signed after signing ($($sig.Status): $($sig.StatusMessage))" }
        Write-Host "   signed by $($sig.SignerCertificate.Subject)"
    }
} finally {
    Remove-Item -Recurse -Force $work -ErrorAction SilentlyContinue
}
