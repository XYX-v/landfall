# One-command site. Research/teaching only — not for clinical use.
Set-Location $PSScriptRoot\app
if (-not (Test-Path node_modules)) {
  npm install
}
npm run dev
