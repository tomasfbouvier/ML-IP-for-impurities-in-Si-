# ML_IP_impurities — context for Claude sessions

Interatomic potentials for Si with P, Sb and Bi impurities (eam/fs + tabgap for Si–X/X–X, NEP for Si),
targeting a PRL submission. Test-specific notes are in `validation/CLAUDE.md`.
tabGAP (fitting/tabulation code) is not part of this repo: `git clone https://gitlab.com/jezper/tabgap.git` into `tabgap/` (ignored).

## Figure conventions (paper: Physical Review Letters)

- Size: build figures at final print size, not scaled afterwards. Full width = 17.8 cm (7.0 in);
  single column = 8.6 cm (3.4 in).
- Fonts (pt as printed): axis labels and legends 10, tick labels 9, small text (offsets, image labels, colorbar) 8.
  Ticks 3 pt long and 0.6 pt wide; axes linewidth 0.6. Lines 1.2 pt.
- Base style: `mystyle.mplstyle` in the repo root (hides top/right spines, inward ticks; its `x/ytick.major.locator`
  lines are not valid rcParams, so matplotlib warns and ignores them); override the font sizes above with rcParams. `svg.fonttype = "none"` keeps text editable in Inkscape.
- Species colours (matplotlib defaults): P `C0` (blue), Sb `C1` (orange), Bi `C2` (green),
  Si `C7` (grey: the host, and avoids the red/green clash with Bi for colour-blind readers). Don't use `C3` red for Si.
- DFT markers: hard = small filled circles (ms 2.5), soft = thin crosses (ms 3.5, mew 0.7); predictions = solid lines.
  Legend symbol entries in black.
- Panel letters (a), (b), … at the top-left inside each axes, with a white semi-transparent box.
- Path/progress colormap: plasma truncated to [0, 0.85] (no near-white end on a white background).
- Reference implementation: `validation/displaced_atom/plot.py` (fixed-inch layout so all panels are equal).
