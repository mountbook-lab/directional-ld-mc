# animations/

Supplementary animations and a browser-based viewer illustrating movement on the
Fisher haplotype simplex, the `(M,C)` representation, simulated trajectories, and
empirical regional examples.

Run **from the repository root**, e.g. `python animations/sim_time/sim_time.py`.
GIF/PNG outputs are written to `figures/` (repo root) by the current scripts; the
recommended convention for new outputs is `outputs/animations/` (see
`outputs/README.md`). GIFs require Pillow.

## Animation groups

* **`concept/`** — conceptual schematics.
  `curl_overestimate.py` → the curl-based `|C|` overestimate illustration
  (independence ⇒ zero circulation, etc.).

* **`sim_time/`** — simulated time course on the simplex.
  `sim_time.py` → a self-contained Wright–Fisher trajectory animated over time.

* **`sim_mc/`** — simulated `(M,C)` trajectory.
  `sim_mc.py` → a simulated trajectory rendered in the `(M,C)` plane; imports the
  shared simplex helpers (`V, LAB, to3d, quants, g2_step`) from
  `empirical_1000g/mc_common.py`.

* **`region_real/`** — empirical regional example.
  `region_real.py` → real MHC / NEGR1 structure read from `data/H_all.npz`.

* **`real_mc/`** — empirical `(M,C)` trajectory.
  `real_mc.py` → a real-data trajectory in the `(M,C)` plane; also uses
  `mc_common` and reads `data/H_all.npz`.

## Browser viewer

`viewer/index.html` is a static page that displays the five animation groups
side by side. Open it in a browser; edit the `src` paths (or drop the generated
GIFs next to it) to point at your rendered files under `outputs/animations/`.

## Notes

* `sim_mc.py` and `real_mc.py` import the shared LD/simplex core from
  `empirical_1000g/mc_common.py` via a small `sys.path` shim, so they run from the
  repository root without installation.
* `region_real.py` and `real_mc.py` require `data/H_all.npz`
  (built by `empirical_1000g/fetch_1000g.py`); `sim_time.py` and `sim_mc.py` are
  self-contained (simulation only).
