# D3 regression results (3 Dec 2026)

- `d3_halves_mac.csv`: part A, native M5 run (Erik, 3 Dec 17:29): Mendelev Nb x 12 runs, Lee-Shim Cu x 4, latest snapshot;
  D3 and D3 (w = 0). Identical to the preview of 2 Dec (../d3-preview/). D2 vs D3: 48 tables, 144 544 cells, 0 differences.
- `d3_halves_cmmg.csv`, `summary_cmmg_job23622041.txt`: part B, cmmg job 23622041 (commit 0ce556a): Zhou Au 0.25 kT x 4
  characters, last 6 round-2 snapshots (1.15-1.33 M MD steps). D2 vs D3: 12 tables, 95 776 cells, 0 differences.

Zhou, mean over the 6 snapshots (D3, w = 20 A) vs the Ni-Au session's numbers (all atoms with |z - z_gp| > 20 A, one snapshot):

| char | c_B- | c_B+ | up/low | c_B* (logit) | project low / up | project geometric mean |
|---|---|---|---|---|---|---|
| d0  | 0.0219 | 0.0221 | 1.01 | 0.0220 | 0.022 / 0.022   | 0.0220 |
| d30 | 0.0168 | 0.0263 | 1.57 | 0.0210 | 0.0171 / 0.0273 | 0.0216 |
| d60 | 0.0141 | 0.0304 | 2.15 | 0.0208 | 0.0137 / 0.0318 | 0.0209 |
| d90 | 0.0130 | 0.0314 | 2.41 | 0.0203 | 0.0130 / 0.0334 | 0.0208 |

- Lower halves agree; D3's upper halves are 3-6 % lower than the project's. Explanation: the project also counted atoms
  within 60 A of the line; there the dislocation's own field has the same sign as the image field in each half (upper =
  tensile side of the edge component, lower = the side with the extra half-plane), so those atoms partition more strongly.
  D3's B+/B- (r >= 60 A, fcc) leave that region out, as intended.
- Band w: Zhou edge ratio 2.41 (w = 20 A) vs 2.21 (w = 0), d60 2.15 vs 2.03 -- the 20 A next to the glide plane partition
  less (between the image dislocations the field is not yet the half-crystal step); for Mendelev Nb and Lee-Shim the band
  changes the ratio by < 1 % and ~5 %. Supports w = 20 A.
- c_B* is not exactly character-independent for Zhou: 0.0220 / 0.0210 / 0.0208 / 0.0203 (d0 -> d90, -8 %); Mendelev Nb
  0.0708 / 0.0703 / 0.0705 / 0.0704 at 0.25 kT (flat). The logit mean cancels the half strain only to first order; for the
  strongly partitioning Zhou Au (ln ratio ~0.9) a second-order residue remains (the solute's own expansion screens the
  tensile half more than it relaxes the compressed one). The uniform offset (c_B* / x_bc = 0.0203-0.0220 / 0.0152 =
  1.34-1.45) is 4-5 x larger than this residue.
- Tensile half: upper in every non-screw cell, from the layer counts (4800/4776, 4640/4600, 4800/4752), as for Nb and Cu.
