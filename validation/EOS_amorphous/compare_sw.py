# Compare our SW a-Si qEOS at 0 GPa (sw_test/*.dat) with Fig. S2 (SW) of Vazquez & Djurabekova 2021 (orange pixels).
import os, numpy as np, matplotlib.pyplot as plt
ref = np.loadtxt('figS2_SW_pixels.dat'); ref = ref[ref[:, 0] == 0][:, 1:]
fig, ax = plt.subplots(figsize=(5, 3.5))
ax.plot(ref[:, 0], ref[:, 1], '.', ms=1, color='0.75', label='Fig. S2, SW 0 GPa (all curves)')
for name, style in [('heat', dict(color='C3', ls='', marker='.', ms=2)),
                    ('coolslow', dict(color='C0', ls=':')), ('coolfast', dict(color='C2', ls='-.'))]:
    f = f'sw_test/{name}_sw_0GPa.dat'
    if os.path.exists(f):
        d = np.loadtxt(f)
        ax.plot(d[:, 1], d[:, 3], label=name, **style)
ax.set(xlim=(300, 3500), ylim=(2.2, 2.6), xlabel='temperature (K)', ylabel='density (g/cm$^3$)')
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig('compare_sw_0GPa.png', dpi=150)
