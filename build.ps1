# build.ps1 - zero-dependency build script (no CMake; calls g++ directly)
# ASCII-only on purpose: Windows PowerShell 5.1 decodes scripts as ANSI, so non-ASCII
# text would break parsing. Keep this file ASCII.
#
# Usage:
#   .\build.ps1              # build phy_sim
#   .\build.ps1 -Tests       # build unit tests
#   .\build.ps1 -All         # build everything
#   .\build.ps1 -Run         # build then run default config
#   .\build.ps1 -Cfg Debug   # debug build with ASan
param(
  [switch]$Tests,
  [switch]$All,
  [switch]$Run,
  [switch]$Clean,
  [ValidateSet('Debug', 'Release')][string]$Cfg = 'Release'
)

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$bin = Join-Path $root 'bin'
$objCache = Join-Path $bin 'obj'

if ($Clean -and (Test-Path $bin)) { Remove-Item -Recurse -Force $bin }
New-Item -ItemType Directory -Force -Path $bin | Out-Null
New-Item -ItemType Directory -Force -Path $objCache | Out-Null

if (-not (Get-Command g++ -ErrorAction SilentlyContinue)) {
  throw "g++ not found. Add MSYS2 UCRT64 bin to PATH (e.g. D:\msys64\ucrt64\bin)."
}

$includeDir = Join-Path $root 'include'
$cxxflags = @('-std=c++20', "-I$includeDir", '-Wall', '-Wextra', '-Wno-unused-parameter')
$ldflags = @('-fopenmp', '-static-libgcc', '-static-libstdc++')
if ($Cfg -eq 'Release') {
  $cxxflags += @('-O3', '-march=native', '-fopenmp', '-DNDEBUG')
} else {
  $cxxflags += @('-O0', '-g3', '-fopenmp', '-fsanitize=address')
  $ldflags += @('-fsanitize=address')
}

$libSrcs = Get-ChildItem -Path (Join-Path $root 'src') -Recurse -Filter *.cpp | ForEach-Object { $_.FullName }
$tools = @()
if ($All -or -not $Tests) { $tools += @{ name = 'phy_sim'; src = (Join-Path $root 'apps/phy_sim.cpp') } }
if ($All -or $Tests) { $tools += @{ name = 'phy_tests'; src = (Join-Path $root 'tests/test_main.cpp') } }

$objFiles = @()
$sw = [System.Diagnostics.Stopwatch]::StartNew()
$compiled = 0
foreach ($src in $libSrcs) {
  $rel = $src.Substring($root.Length).TrimStart('\', '/')
  $objName = ($rel -replace '[\\/]', '_') -replace '\.cpp$', '.o'
  $obj = Join-Path $objCache $objName
  $objFiles += $obj
  if ((Test-Path $obj) -and ((Get-Item $obj).LastWriteTime -gt (Get-Item $src).LastWriteTime)) { continue }
  $out = & g++ @cxxflags -c $src -o $obj 2>&1
  if ($LASTEXITCODE -ne 0) {
    Write-Host ("COMPILE FAILED: {0}" -f $src) -ForegroundColor Red
    Write-Host ($out -join "`n") -ForegroundColor Red
    throw "library source compilation failed"
  }
  if ($out) { Write-Host ($out -join "`n") -ForegroundColor Yellow }
  ++$compiled
}
Write-Host ("lib: {0} sources, {1} rebuilt, {2:N1}s" -f $libSrcs.Count, $compiled, $sw.Elapsed.TotalSeconds)

foreach ($t in $tools) {
  $exe = Join-Path $bin ($t.name + '.exe')
  $linkArgs = @() + $cxxflags + @($t.src) + $objFiles + @('-o', $exe) + $ldflags
  $out = & g++ @linkArgs 2>&1
  if ($LASTEXITCODE -ne 0) {
    Write-Host ("LINK FAILED: {0}" -f $t.name) -ForegroundColor Red
    Write-Host ($out -join "`n") -ForegroundColor Red
    throw "link failed: $($t.name)"
  }
  if ($out) { Write-Host ($out -join "`n") -ForegroundColor Yellow }
  Write-Host ("built {0}" -f $exe) -ForegroundColor Green
}

if ($Run) {
  $exe = Join-Path $bin 'phy_sim.exe'
  $cfgFile = Join-Path $root 'configs/nr_cpofdm_awgn_16qam.json'
  & $exe --config $cfgFile --out (Join-Path $root 'results')
}
