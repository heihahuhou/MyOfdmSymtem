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
# std::thread-based parallelism needs no OpenMP; keep the binaries free of libgomp.
$ldflags = @('-static-libgcc', '-static-libstdc++')
# WinSock-based M7 HTTP server needs ws2_32 on Windows targets.
if ($env:OS -eq 'Windows_NT') { $ldflags += '-lws2_32' }
if ($Cfg -eq 'Release') {
  $cxxflags += @('-O3', '-march=native', '-DNDEBUG')
} else {
  $cxxflags += @('-O0', '-g3', '-fsanitize=address')
  $ldflags += @('-fsanitize=address')
}

$libSrcs = Get-ChildItem -Path (Join-Path $root 'src') -Recurse -Filter *.cpp | ForEach-Object { $_.FullName }
$tools = @()
if ($All -or -not $Tests) { $tools += @{ name = 'phy_sim'; src = (Join-Path $root 'apps/phy_sim.cpp') } }
if ($All -or -not $Tests) { $tools += @{ name = 'phy_conformance'; src = (Join-Path $root 'apps/phy_conformance.cpp') } }
if ($All -or -not $Tests) { $tools += @{ name = 'phy_web'; src = (Join-Path $root 'apps/phy_web.cpp') } }
if ($All -or $Tests) { $tools += @{ name = 'phy_tests'; src = (Join-Path $root 'tests/test_main.cpp') } }

$objFiles = @()
$sw = [System.Diagnostics.Stopwatch]::StartNew()
$compiled = 0
$errFile = Join-Path $bin 'gcc_stderr.txt'

# Robust native invocation. PowerShell 5.1 turns a native command's stderr into
# ErrorRecords which, under $ErrorActionPreference='Stop', abort the build even for benign
# warnings (e.g. GCC -Warray-bounds false positives). Wrapping in cmd /c lets cmd.exe own
# the stderr redirection, so g++'s diagnostics go to the file and only $LASTEXITCODE decides
# success. cmd sees the command string, so each argument is double-quoted.
function Invoke-Gxx {
  param([string[]]$GxxArgs)
  if (Test-Path $errFile) { Remove-Item $errFile -Force }
  $quoted = ($GxxArgs | ForEach-Object { '"' + $_.Replace('"', '\"') + '"' }) -join ' '
  cmd /c "g++ $quoted 2> `"$errFile`""
  $code = $LASTEXITCODE
  $warn = ''
  if (Test-Path $errFile) { $warn = (Get-Content $errFile -Raw) }
  return @{ code = $code; text = $warn }
}

# Header dependency tracking: g++ -MMD writes "<obj>.d" (Makefile-style: "obj.o: src.cpp a.h b.h",
# with backslash line continuations). If any listed header is newer than the object, rebuild.
function Test-HeaderDepsNewer($obj, $depFile) {
  if (-not (Test-Path $depFile)) { return $false }
  $objTime = (Get-Item $obj).LastWriteTime
  $raw = ((Get-Content $depFile -Raw) -replace "\\\r?\n", ' ')
  foreach ($tok in ([regex]::Split($raw, '(?<!\\)\s+'))) {
    if (-not $tok) { continue }
    $p = ($tok -replace '\\ ', ' ').TrimEnd(':')
    if ($p -like '*.o' -or $p -like '*.cpp') { continue }   # link target and source itself
    if ((Test-Path $p) -and ((Get-Item $p).LastWriteTime -gt $objTime)) { return $true }
  }
  return $false
}

foreach ($src in $libSrcs) {
  $rel = $src.Substring($root.Length).TrimStart('\', '/')
  $objName = ($rel -replace '[\\/]', '_') -replace '\.cpp$', '.o'
  $obj = Join-Path $objCache $objName
  $objFiles += $obj
  $depFile = $obj + '.d'
  $needsBuild = -not (Test-Path $obj)
  if (-not $needsBuild) {
    $objTime = (Get-Item $obj).LastWriteTime
    if ((Get-Item $src).LastWriteTime -gt $objTime) { $needsBuild = $true }
    elseif (Test-HeaderDepsNewer $obj $depFile) { $needsBuild = $true }
  }
  if (-not $needsBuild) { continue }
  $r = Invoke-Gxx ($cxxflags + @('-c', $src, '-o', $obj, '-MMD', '-MF', $depFile))
  if ($r.code -ne 0) {
    Write-Host ("COMPILE FAILED: {0}" -f $src) -ForegroundColor Red
    Write-Host $r.text -ForegroundColor Red
    throw "library source compilation failed"
  }
  if ($r.text) { Write-Host $r.text -ForegroundColor Yellow }
  ++$compiled
}
Write-Host ("lib: {0} sources, {1} rebuilt, {2:N1}s" -f $libSrcs.Count, $compiled, $sw.Elapsed.TotalSeconds)

foreach ($t in $tools) {
  $exe = Join-Path $bin ($t.name + '.exe')
  $linkArgs = @() + $cxxflags + @($t.src) + $objFiles + @('-o', $exe) + $ldflags
  $r = Invoke-Gxx $linkArgs
  if ($r.code -ne 0) {
    Write-Host ("LINK FAILED: {0}" -f $t.name) -ForegroundColor Red
    Write-Host $r.text -ForegroundColor Red
    throw "link failed: $($t.name)"
  }
  if ($r.text) { Write-Host $r.text -ForegroundColor Yellow }
  Write-Host ("built {0}" -f $exe) -ForegroundColor Green
}

if ($Run) {
  $exe = Join-Path $bin 'phy_sim.exe'
  $cfgFile = Join-Path $root 'configs/nr_cpofdm_awgn_16qam.json'
  & $exe --config $cfgFile --out (Join-Path $root 'results')
}
