"""Vector-editable figure output (Inkscape / Illustrator ready).

The problem this solves: matplotlib's default `pdf.fonttype` is 3. Type 3 fonts embed
each glyph as a mini PostScript program, so Inkscape cannot treat the text as text --
it arrives as unselectable blobs or fails to import. `pdf.fonttype = 42` embeds a real
TrueType subset instead, which Inkscape reads as editable text objects.

Second trap: the font itself must be TrueType. An OpenType/CFF face (Inter, Poppins,
Carlito...) cannot be written as Type 42 -- matplotlib emits a CID Type 0C stream that
pdf readers flag as "Mismatch between font type and embedded font file" and Inkscape
mangles. So the family is pinned to a TrueType face here.

Use:
    import sys; sys.path.insert(0, "src/02_analysis/recombination")
    from figstyle import use_vector_style, save_figure
    use_vector_style()
    ...
    save_figure(fig, OUTDIR + "my_figure")      # writes .pdf, .svg and .png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# TrueType only. "Liberation Sans" is metric-compatible with Arial, which most
# journals ask for; "DejaVu Sans" is matplotlib's own default. Both embed cleanly.
VECTOR_FONT = "Liberation Sans"


def use_vector_style(font=VECTOR_FONT, base_size=10):
    plt.rcParams.update({
        "pdf.fonttype": 42,       # TrueType subset -> editable text in Inkscape
        "ps.fonttype": 42,
        "svg.fonttype": "none",   # SVG keeps text as text, not outlines
        "pdf.compression": 6,
        "font.family": "sans-serif",
        "font.sans-serif": [font, "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": base_size,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.bbox": "tight",
    })


def save_figure(fig, stem, dpi=300, formats=("pdf", "svg", "png")):
    """Write the figure to <stem>.<ext> for each format. PDF/SVG are the editable ones."""
    written = []
    for ext in formats:
        path = f"{stem}.{ext}"
        fig.savefig(path, dpi=dpi if ext == "png" else None, bbox_inches="tight")
        written.append(path)
    return written
