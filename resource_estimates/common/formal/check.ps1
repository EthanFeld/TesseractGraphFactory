param(
    [string]$LeanExe = $env:GRAPH_FACTORY_LEAN_BIN,
    [string]$MathlibRoot = $env:GRAPH_FACTORY_MATHLIB,
    [string[]]$Files = @('NewHamiltonianSpec.lean', 'QPESpecification.lean',
        'FactorySpecification.lean', 'FactoryProof.lean',
        'PauliRotationSpecification.lean', 'PauliRotationProof.lean',
        'AlgorithmComposition.lean', 'PauliRotationAudit.lean', 'AlgorithmAudit.lean'),
    [switch]$CheckImportedProofs
)
$ErrorActionPreference = 'Stop'
if (-not $LeanExe) {
    $LeanExe = (Get-Command lean -ErrorAction Stop).Source
}
if (-not $MathlibRoot) {
    $MathlibRoot = Join-Path $PSScriptRoot '.lake/packages/mathlib'
}
if (-not (Test-Path -LiteralPath $LeanExe -PathType Leaf)) {
    throw 'Lean 4.8.0 is required; set GRAPH_FACTORY_LEAN_BIN or pass -LeanExe.'
}
$libraryRoot = Join-Path $MathlibRoot '.lake/build/lib'
if (-not (Test-Path -LiteralPath $libraryRoot -PathType Container)) {
    throw 'Build the pinned Mathlib package with Lake, or pass -MathlibRoot for an existing installation.'
}
$paths = @($PSScriptRoot, $libraryRoot)
$dependencyRoot = Join-Path $MathlibRoot '.lake/packages'
if (Test-Path -LiteralPath $dependencyRoot -PathType Container) {
    Get-ChildItem -LiteralPath $dependencyRoot -Directory | ForEach-Object {
        $paths += Join-Path $_.FullName '.lake/build/lib'
    }
}
$env:LEAN_PATH = $paths -join ';'
foreach ($file in $Files) {
    $source = Join-Path $PSScriptRoot $file
    $compiled = [System.IO.Path]::ChangeExtension($source, '.olean')
    if ($CheckImportedProofs -and $file.EndsWith('Audit.lean')) {
        & $LeanExe --trust=0 -o $compiled $source
    } else {
        & $LeanExe -o $compiled $source
    }
    if ($LASTEXITCODE -ne 0) { throw "Lean checking failed for $file" }
}
