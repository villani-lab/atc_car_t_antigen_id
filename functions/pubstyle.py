"""
pubstyle.py — presentation figure style for project_TARKIN.
ggplot theme_classic look: white bg, only left+bottom axis lines (no top/right spine,
no grid, ticks out). Arial if available else Nimbus Sans (Arial-metric clone). ALL text
size 6. Linewidths + default figure size scaled to match the small text. Vector text stays
editable (pdf/ps fonttype 42).

Usage (put right after `import matplotlib`):
    import pubstyle; pubstyle.apply()
    ...
    pubstyle.rotate_x(ax)     # 45-deg x tick labels
    pubstyle.finish(fig)      # rotate all x axes 45 + tight_layout
"""
import matplotlib as mpl
from matplotlib import font_manager

SIZE = 6


def _font():
    avail = {f.name for f in font_manager.fontManager.ttflist}
    for f in ("Arial", "Liberation Sans", "Helvetica", "Nimbus Sans", "DejaVu Sans"):
        if f in avail:
            return f
    return "DejaVu Sans"


FONT = _font()


def apply(size=SIZE, figsize=(3.2, 2.4)):
    mpl.rcParams.update({
        # font: Arial -> Nimbus Sans -> DejaVu; everything size 6
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Nimbus Sans", "Liberation Sans", "DejaVu Sans"],
        "font.size": size, "axes.titlesize": size, "axes.labelsize": size,
        "xtick.labelsize": size, "ytick.labelsize": size,
        "legend.fontsize": size, "legend.title_fontsize": size, "figure.titlesize": size,
        # theme_classic: no top/right spine, no grid, white, ticks out
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "axes.facecolor": "white", "figure.facecolor": "white",
        "axes.edgecolor": "black", "axes.titlelocation": "left", "axes.titlepad": 3,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        # linewidths scaled to the small text
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "lines.linewidth": 0.9, "lines.markersize": 3, "patch.linewidth": 0.4,
        "legend.frameon": False, "axes.labelpad": 2,
        # sizing / output
        "figure.figsize": figsize, "figure.dpi": 150,
        "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.facecolor": "white",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    return FONT


def rotate_x(ax, deg=45):
    for t in ax.get_xticklabels():
        t.set_rotation(deg); t.set_ha("right"); t.set_rotation_mode("anchor")


def finish(fig, deg=45):
    """rotate every x-axis 45 and tight_layout the figure."""
    for ax in fig.get_axes():
        rotate_x(ax, deg)
    fig.tight_layout()
