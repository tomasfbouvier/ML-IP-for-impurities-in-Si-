# Digitize DFT-hard (green) and DFT-soft (magenta) triangles from Ham21 Fig. 4, rows 1-2.
# Markers sit on a 0.2 A grid; at each grid column take the vertical midpoint of the marker.
import numpy as np, sys
from PIL import Image
from scipy import ndimage as nd
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
out = sys.argv[2]
R, G, B = a[..., 0], a[..., 1], a[..., 2]
a[116:515, 409:930] = 255          # blank the legend box of panel E_1
R, G, B = a[..., 0], a[..., 1], a[..., 2]
masks = {'hard': (G > 90) & (R < 80) & (B < 80), 'soft': (R > 140) & (B > 140) & (G < 80)}
P = {'E_1': ((409, 1820), (116, 704), (475.5, 0, 1637.5, 8), (675.5, 0, 354.5, 50), 8.8),
     'F_1': ((2270, 3682), (116, 704), (2337, 0, 3499.5, 8), (675.5, 0, 316.5, 200), 8.8),
     'E_2': ((409, 1820), (931, 1520), (475.5, 0, 1603.5, 6), (1490.5, 0, 1075.5, 100), 6.8),
     'F_2': ((2270, 3682), (931, 1520), (2337, 0, 3465.5, 6), (1490.5, 0, 1028.5, 500), 6.8)}
lin = lambda p, c: c[1] + (p - c[0]) * (c[3] - c[1]) / (c[2] - c[0])
inv = lambda v, c: c[0] + (v - c[1]) * (c[2] - c[0]) / (c[3] - c[1])
for name, ((x0, x1), (y0, y1), cx, cy, dmax) in P.items():
    for kind, m in masks.items():
        m = m.copy(); m[:y0 + 6] = m[y1 - 5:] = False
        op = nd.binary_opening(m, np.ones((11, 11)))
        pts = []
        for d in np.arange(0, dmax + 1e-6, 0.2):
            c = int(round(inv(d, cx)))
            ys = np.where(op[:, c - 2:c + 3].any(1))[0]
            if len(ys) == 0: continue
            lab, n = nd.label(op[:, c])
            if n == 0: continue
            k = np.argmax(nd.sum(op[:, c], lab, range(1, n + 1))) + 1
            yy = np.where(lab == k)[0]
            col = m[:, c]; lo, hi = yy[0], yy[-1]           # extend to raw (un-opened) marker extent
            while col[lo - 1]: lo -= 1
            while col[hi + 1]: hi += 1
            if hi - lo < 15: continue
            pts.append((d, lin((lo + hi) / 2, cy)))
        np.savetxt(f'{out}/Si_{kind}_{name}.dat', pts, fmt='%.4f',
                   header='d(A) value  -- digitized from Hamedani et al. 2021 (Ham21preprint.pdf) Fig. 4')
        print(name, kind, len(pts))
