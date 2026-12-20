# Third-Party Notices

YAUVI Structural Workbench is licensed under Apache-2.0 (see LICENSE).
It bundles one third-party browser component and otherwise relies on
separately-installed dependencies under their own licenses.

## Bundled components
- **3Dmol.js** — BSD-3-Clause. Copyright (c) 2014, University of Pittsburgh
  and contributors. Vendored at:
  `software/structural-workbench/src/yauvi_structural_workbench/ui/vendor/3Dmol-min.js`
  and `software/membrane-orientor/memorient/src/memorient/viewer_assets/3Dmol-min.js`
  (identical; SHA-256 c24a17b28f38a6fbde99cea746e2d7414da2c60efce65fa75d5293bed204e510).
  Upstream: https://github.com/3dmol/3Dmol.js. Full text and incorporated-component
  notices (GLmol — MIT; Three.js — MIT; jQuery — MIT) in the adjacent 3DMOL-LICENSE.txt.

## Runtime dependencies (installed separately, not bundled)
- biopython — Biopython License Agreement (permissive)
- requests — Apache-2.0
- gemmi — MPL-2.0 (weak, file-level copyleft; used unmodified via its public API)
- numpy — BSD-3-Clause
- PyYAML — MIT
- scipy — BSD-3-Clause
- tomli (Python < 3.11) — MIT

## Optional dependencies (installed only via extras, not bundled)
- MDAnalysis (`md`) — LGPL-3.0-or-later (v2.8.0+)
- meeko (`small-molecule`) — LGPL-2.1-or-later
