# Archives and SHA-512 digests are from TeX Live's tlnet package database.
$ErrorActionPreference = 'Stop'
$root = (& kpsewhich -var-value=TEXMFROOT).Trim()
if (!$root -or !(Test-Path (Join-Path $root 'texmf-dist'))) { throw 'TinyTeX root is missing' }
$bin = Join-Path $root 'bin/windows'
$env:PATH = "$bin;$env:PATH"
$bin | Out-File -FilePath $env:GITHUB_PATH -Encoding utf8 -Append
$packages = @(
  @{Name='makeindex.windows'; SHA512='d333696b67b8d6ff9a7958f8ce97fab1f207a3154c10812e19a9fa4d9d67e7a8f7297c3288c0d4c0cb33765cf20a6b9d74d0393154eac55822530c1269d22ada'; Relocated=$false}
  @{Name='makeindex'; SHA512='6644e9c2818718ca9e1883e4782a25e0e2732292689418d511404b33dd61585ab19f2a60da1da152a251b21ad7bbdea5c62249a88466ee4deb95e15c496f3822'; Relocated=$false}
  @{Name='courier'; SHA512='ee1362c4cfc812f733caa3e110703da940b2baeaa64e9d55592d281b1d45c028f16dbd34d763eb34c3cc5c0468db80ae32ce0c70fe129f06bdc0f2c6e00c2586'; Relocated=$true}
  @{Name='times'; SHA512='74488187fdda4db0343f11f225ca97ba27d9e612a6670673f907d8859fd9b22d6fd99edff0e91ee612ad1d879ada94d8f34ea9c8197e58d6e6e988b67ae42931'; Relocated=$true}
  @{Name='helvetic'; SHA512='931f91344575e545590c1ab037c094ae1bb3cad8b81d8dcdf28fce87b237c1013d20e841cc1fd334c488ad0c6a08b82c7fdaa14ec162f55c31df780c7a3bb849'; Relocated=$true}
  @{Name='inconsolata'; SHA512='a502ec67e7a1f45a3326cd57d2fef68b642a167810e797c80c4e708bec96f481c80d79a5ab6e767f63abe68c79c267a7dbc78514decb2ed4f9735d47d43065a6'; Relocated=$true}
  @{Name='psnfss'; SHA512='5f24616f65b3b441938f192bf61599abbce128f2c9bddcb0d41fa1d062e77f8dea6eff8d2b194f99f73f4656eee08385fa67728a5a06cb23dc927955fd41d5d1'; Relocated=$true}
  @{Name='symbol'; SHA512='058eb735dc19f76b9431069de9f5ce2fcbeb1d52a1e49906744e824c48567c0e9c76dc09dec6d078e5c3c79caa08f1cabad8933f9dcfec47b5385d62328154b5'; Relocated=$true}
  @{Name='zapfding'; SHA512='20b91c6136a12eb88b104d1171e1c9d7f09f592f70231404af9eadeee2c29d00e957a4628697649436476fd5385a39843bef0007959897c87a6789af3ab21eb5'; Relocated=$true}
  @{Name='fancyvrb'; SHA512='ebaa3d4799d42c0f5ba024fe11fe87cbc1aa79a20b2659b7b0036995061e6bbb5df618b903e9e6f4c902ee14b2ed99f2b6093416b0bb3969cf44fa2b9cffe170'; Relocated=$true}
  @{Name='upquote'; SHA512='61b68a05012a7f32a8452cb658b29f54d7322d1046118a9f42e8aa9ea6e3cff49f1a72cb2305ee9467bfaf859aabc7838e4799a83705a78717b83a8a2bc13fa4'; Relocated=$true}
)
$cache = Join-Path $env:RUNNER_TEMP 'preflight-tex'
New-Item $cache -ItemType Directory -Force | Out-Null
foreach ($p in $packages) {
  $archive = "$($p.Name).tar.xz"
  $dest = Join-Path $cache $archive
  Write-Host "Fetching $archive"
  $ok = $false
  foreach ($mirror in @('https://ctan.math.illinois.edu', 'https://mirrors.mit.edu/CTAN')) {
    curl.exe --fail --silent --show-error --location --connect-timeout 8 --max-time 35 "$mirror/systems/texlive/tlnet/archive/$archive" --output $dest
    if ($LASTEXITCODE -eq 0 -and (Get-FileHash $dest -Algorithm SHA512).Hash -eq $p.SHA512) {
      $ok = $true
      break
    }
  }
  if (!$ok) { throw "Cannot verify $archive" }
  $tree = if ($p.Relocated) { Join-Path $root 'texmf-dist' } else { $root }
  # Git for Windows also provides a tar which interprets drive letters as hosts.
  & "$env:SystemRoot/System32/tar.exe" -xf $dest -C $tree
  if ($LASTEXITCODE -ne 0) {
    python -c "import sys, tarfile; tarfile.open(sys.argv[1], 'r:xz').extractall(sys.argv[2], filter='data')" $dest $tree
  }
  if ($LASTEXITCODE -ne 0) { throw "Extraction failed for $archive" }
}
mktexlsr
if ($LASTEXITCODE -ne 0) { throw 'TeX file indexing failed' }
Get-Command pdflatex, makeindex
foreach ($file in @('pcrr8t.tfm', 'phvr8t.tfm', 'ptmr8t.tfm')) {
  kpsewhich $file
  if ($LASTEXITCODE -ne 0) { throw "TeX cannot find $file" }
}
'R_TEXI2DVICMD=emulation' | Out-File -FilePath $env:GITHUB_ENV -Encoding utf8 -Append
