# Render the displaced-atom paths path_1.png, path_2.png for dimer_displacement.svg (direction labels are added in plot.py).
# Run with OVITO's python:  ~/Desktop/ovito-pro-3.14.1-x86_64/bin/ovitos render_paths.py [resolution]
# View is along a lattice direction perpendicular to the path, so the path lies in the image plane.
import numpy as np, sys, os, ovito
from ovito.io import import_file
from ovito.modifiers import PythonModifier, ReplicateModifier, CreateBondsModifier, SliceModifier, ColorCodingModifier
from ovito.vis import Viewport, TachyonRenderer, LinesVis, CoordinateTripodOverlay, BondsVis
from ovito.qt_compat import QtCore

DIRS = {1: dict(u=(-0.0839203652, 0.0209800913, 0.1888208218), view=(2, -1, 1), corner='right'),
        2: dict(u=(-0.666097, 0.333049, -0.999146), view=(1, 2, 0), corner='left')}
RES = int(sys.argv[1]) if len(sys.argv) > 1 else 600
GRAD = os.path.abspath('path_gradient.png')   # plasma[0:0.85] (no near-white end); same map as the colorbar in plot.py
DMAX, BACK = 8.25, 2.5   # slab of +-BACK A around the path plane; atoms in front of it are drawn semi-transparent
MOVE_COLOR = (0.13, 0.62, 0.53)   # displaced atom (teal)
SI_COLOR = (0.85, 0.75, 0.62)

NOPBC = """
def modify(frame, data):   # Replicate is centred on the original cell; drop PBC so no cut bonds
    data.cell_.pbc = (False, False, False)
"""
PAINT = """
import numpy as np
from ovito.vis import LinesVis
from ovito.modifiers import ColorCodingModifier
n, u = np.array({n}), np.array({u})
def modify(frame, data):
    pos = np.asarray(data.particles.positions)
    col = data.particles_.create_property('Color', data=np.tile({SI}, (len(pos), 1)))
    k = np.argmin(np.linalg.norm(pos, axis=1)); col[k] = {MOVE}          # displaced atom at the origin
    front = pos @ n > 0.3                                                 # atoms in front of the path plane
    data.particles_.create_property('Transparency', data=np.where(front, 0.65, 0.0))
    tb = data.particles.bonds.topology
    data.particles.bonds_.create_property('Transparency', data=np.where(front[tb].any(1), 0.65, 0.0))
    r = data.particles_.create_property('Radius', data=np.full(len(pos), 0.45)); r[k] = 0.6
    ln = data.lines.create('path', vis=LinesVis(width=0.5, rounded_caps=True))
    t = np.linspace(0, 1, 200)
    ln.create_property('Position', data=np.outer(t * {DMAX}, u))
    ln.create_property('Progress', data=t)
    ln.vis.color_mapping_property = 'Progress'
    ln.vis.color_mapping_interval = (0, 1)
    ln.vis.color_mapping_gradient = ColorCodingModifier.Image({GRAD!r})
    data.cell.vis.enabled = False
"""

for d, p in DIRS.items():
    u = np.array(p['u']); u /= np.linalg.norm(u)
    n = np.array(p['view'], float); n /= np.linalg.norm(n)
    pipe = import_file('dia.data')
    pipe.modifiers.append(ReplicateModifier(num_x=3, num_y=3, num_z=3, unique_ids=True))
    # custom steps are given as source text (PythonModifier(script=...)) so they are stored in the .ovito session
    pipe.modifiers.append(PythonModifier(title='no PBC (no cut bonds)', script=NOPBC))
    pipe.modifiers.append(SliceModifier(normal=tuple(n), distance=0, slab_width=2 * BACK))
    bm = CreateBondsModifier(cutoff=2.6)
    bm.vis.width = 0.22; bm.vis.coloring_mode = BondsVis.ColoringMode.Uniform; bm.vis.color = (0.5, 0.5, 0.5)
    pipe.modifiers.append(bm)
    pipe.modifiers.append(PythonModifier(title='colour atoms + draw path', script=PAINT.format(
        n=tuple(n), u=tuple(u), DMAX=DMAX, SI=SI_COLOR, MOVE=MOVE_COLOR, GRAD=GRAD)))
    data = pipe.compute()
    pipe.add_to_scene()

    vp = ovito.scene.viewports[3]    # use the scene's own viewport so the saved session keeps this view
    vp.type, vp.camera_dir = Viewport.Type.Ortho, tuple(-n)
    del vp.overlays[:]
    # frame the path with a margin: centre on its midpoint, size = path length + margin
    mid = u * DMAX / 2
    vp.camera_pos = tuple(mid)
    vp.fov = DMAX / 2 + 2.0
    A = QtCore.Qt.AlignmentFlag
    right = p['corner'] == 'right'   # free corner of each image, away from the path
    tri = CoordinateTripodOverlay(size=0.15, alignment=(A.AlignRight if right else A.AlignLeft) | A.AlignBottom,
                                  offset_x=-0.1 if right else 0.13, offset_y=0.03, line_width=0.12, font_size=0.6,
                                  outline_enabled=True, style=CoordinateTripodOverlay.Style.Solid)
    vp.overlays.append(tri)
    rs = ovito.scene.render_settings
    rs.size, rs.background_color, rs.filename = (RES, RES), (1, 1, 1), f'path_{d}.png'
    rs.renderer = TachyonRenderer(ambient_occlusion=True, shadows=False)
    vp.render_image(size=(RES, RES), filename=f'path_{d}.png', background=(1, 1, 1), renderer=rs.renderer)
    ovito.scene.viewport_config.active_vp = ovito.scene.viewport_config.maximized_vp = vp
    del vp.overlays[:]   # ovitos 3.14.1 segfaults when saving a session that contains a CoordinateTripodOverlay
    ovito.scene.save(f'path_{d}.ovito')   # session state (without tripod): open in OVITO Pro to tweak and re-render
    pipe.remove_from_scene()
    print('done', d)
