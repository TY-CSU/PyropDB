"""Render the four-panel DKD figure with the two archived human enrichment curves."""

import os, pandas as pd, numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import matplotlib.patches as mpatches
from PIL import Image

plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 7,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

COLORS = {
    "blue": "#4878CF",
    "red": "#D65F5F",
    "green": "#6ACC65",
    "orange": "#EE854A",
    "purple": "#956CB4",
    "gray": "#8C8C8C",
    "cb_blue": "#0072B2",
    "cb_orange": "#E69F00",
}

FIG_DIR = Path(__file__).resolve().parents[1] / "results"
dest = FIG_DIR
API_DIR = FIG_DIR
LE_API_DIR = FIG_DIR
os.makedirs(FIG_DIR, exist_ok=True)

# ====== Load data ======
summary = pd.read_csv(
    f"{API_DIR}/api_enrichment_summary.tsv", sep="\t", float_precision="round_trip"
)
evidence = pd.read_csv(
    f"{LE_API_DIR}/api_gene_evidence_records.tsv",
    sep="\t",
    float_precision="round_trip",
)
consensus = pd.read_csv(
    f"{LE_API_DIR}/api_driver_consensus_genes.tsv",
    sep="\t",
    float_precision="round_trip",
)
# ====== Build source data ======
source_rows = []

study_source = [
    {
        "dataset": "GSE96804",
        "role": "Discovery",
        "species": "Human",
        "tissue": "Microdissected glomeruli",
        "platform": "Affymetrix HTA 2.0",
        "n_dkd": 41,
        "n_control": 20,
        "method": "Empirical-Bayes-moderated linear model",
    },
    {
        "dataset": "GSE199838",
        "role": "Exploratory",
        "species": "Human",
        "tissue": "Kidney tissue",
        "platform": "Illumina HiSeq 4000",
        "n_dkd": 3,
        "n_control": 3,
        "method": "DESeq2",
    },
    {
        "dataset": "GSE185616",
        "role": "Cross-species",
        "species": "Mouse",
        "tissue": "Renal cortex",
        "platform": "Illumina NextSeq 500",
        "n_dkd": 13,
        "n_control": 12,
        "method": "DESeq2 (ortholog mapped)",
        "note": "Five ReninAAV hypertensive samples excluded",
    },
]
for row in study_source:
    source_rows.append({"panel": "A", **row})

for _, row in summary.iterrows():
    joint = (
        (abs(row["NES"]) > 1)
        and (row["NOM p-val"] < 0.05)
        and (row["FDR q-val"] < 0.25)
    )
    source_rows.append(
        {
            "panel": "B",
            "dataset": row["dataset"],
            "gene_set": row["Term"],
            "NES": row["NES"],
            "nominal_p": row["NOM p-val"],
            "FDR": row["FDR q-val"],
            "joint_significant": joint,
        }
    )

# Panel C source: the same archived API results used by Panel B
api_results = {}
for ds in ["GSE96804", "GSE199838"]:
    df = summary[summary["dataset"] == ds]
    for _, row in df.iterrows():
        api_results[f"{ds}_{row['Term']}"] = row
        source_rows.append(
            {
                "panel": "C",
                "dataset": ds,
                "gene_set": row["Term"],
                "source": "Archived PyropDB enrichment API response",
                "NES": row["NES"],
                "nominal_p": row["NOM p-val"],
                "FDR": row["FDR q-val"],
            }
        )

# Panel D source: gene-level evidence
cohorts = ["GSE96804", "GSE199838", "GSE185616"]
combinations = {
    ("GSE96804", "GSE199838"): "H1 + H2",
    ("GSE96804", "GSE185616"): "H1 + M",
    ("GSE199838", "GSE185616"): "H2 + M",
}
pair_by_gene = {}
for _, entry in consensus.iterrows():
    key = tuple(d for d in cohorts if entry[d + "_leading_edge"])
    assert len(key) == 2 and key == tuple(entry.datasets_present.split(";"))
    pair_by_gene[entry.gene] = combinations[key]
ordered = sorted(
    pair_by_gene, key=lambda g: (list(combinations.values()).index(pair_by_gene[g]), g)
)
assert ordered == [
    "ACSS2",
    "CXCR4",
    "GSDMA",
    "KLF6",
    "NR4A1",
    "RHOB",
    "S100A8",
    "S100A9",
    "TRPV4",
    "GBP4",
    "PCSK9",
    "VTN",
]
driver_consensus = consensus.set_index("gene").loc[ordered].reset_index()
driver_genes_list = driver_consensus["gene"].tolist()
datasets = ["GSE96804", "GSE199838", "GSE185616"]
fc_matrix = []
gene_labels = []

for gene in driver_genes_list:
    gene_row = driver_consensus[driver_consensus["gene"] == gene]
    fc_row = []
    for ds in datasets:
        col = f"{ds}_log2FC"
        fc = (
            gene_row[col].values[0]
            if len(gene_row) > 0 and col in gene_row.columns
            else np.nan
        )
        fc_row.append(fc if pd.notna(fc) else np.nan)
    fc_matrix.append(fc_row)
    gene_labels.append(gene)

fc_matrix = np.array(fc_matrix)

for i, gene in enumerate(gene_labels):
    ev = evidence[evidence["gene"] == gene]
    for j, ds in enumerate(datasets):
        source_rows.append(
            {
                "panel": "D",
                "dataset": ds,
                "gene": gene,
                "log2FC": fc_matrix[i][j],
                "api_evidence_records": len(ev),
                "driver_leading_edge": bool(
                    driver_consensus.loc[
                        driver_consensus["gene"] == gene, f"{ds}_leading_edge"
                    ].iloc[0]
                ),
                "datasets_present": int(
                    driver_consensus.loc[
                        driver_consensus["gene"] == gene, "dataset_count"
                    ].iloc[0]
                ),
            }
        )

source_df = pd.DataFrame(source_rows)
# Physical coordinates are in points from the upper left of the 175 mm canvas.
# Study IDs and thresholds are taken from the source tables. All cell labels
# use floating point display precision only; source TSV retains unrounded values.
import hashlib
from matplotlib.lines import Line2D
from matplotlib import font_manager
import matplotlib as mpl

terms = ["driver", "all", "suppressor", "marker"]
codes = dict(zip(datasets, ["H1", "H2", "M"]))
assert len(summary) == 12 and len(consensus) == 12 and len(evidence) == 16
assert not summary.duplicated(["dataset", "Term"]).any()
assert set(summary["Term"]) == set(terms) and set(summary.dataset) == set(datasets)
assert np.isfinite(summary[["ES", "NES", "NOM p-val", "FDR q-val"]]).all().all()
assert (
    summary["NOM p-val"].between(0, 1).all()
    and summary["FDR q-val"].between(0, 1).all()
)
sig = summary.loc[
    (summary.NES.abs() > 1)
    & (summary["NOM p-val"] < 0.05)
    & (summary["FDR q-val"] < 0.25)
]
assert list(zip(sig.dataset, sig.Term)) == [("GSE185616", "marker")]
assert set(consensus.gene) == set(evidence.gene)
assert not evidence.id.duplicated().any()
assert source_df.panel.value_counts().to_dict() == {"A": 3, "B": 12, "C": 8, "D": 36}
assert np.isnan(fc_matrix).sum() == 2
assert [
    (gene_labels[i], datasets[j]) for i, j in zip(*np.where(np.isnan(fc_matrix)))
] == [("GSDMA", "GSE185616"), ("VTN", "GSE96804")]
for i, gene in enumerate(gene_labels):
    flags = list(
        driver_consensus.loc[
            driver_consensus.gene == gene, [d + "_leading_edge" for d in datasets]
        ].values[0]
    )
    assert sum(flags) == 2
    for j, ds in enumerate(datasets):
        lead = set(
            summary.loc[
                (summary.Term == "driver") & (summary.dataset == ds), "Lead_genes"
            ]
            .iloc[0]
            .split(";")
        )
        assert bool(flags[j]) == (gene in lead)
        if flags[j]:
            assert np.isfinite(fc_matrix[i, j])
source_df["leading_edge_pair"] = source_df["gene"].map(pair_by_gene)
source_df.to_csv(
    Path(API_DIR) / "Fig5_source_data.tsv", sep="\t", index=False, lineterminator="\n"
)
source_df.loc[
    source_df.panel == "D",
    ["gene", "dataset", "leading_edge_pair", "driver_leading_edge", "log2FC"],
].to_csv(Path(API_DIR) / "Fig5_membership.tsv", sep="\t", index=False)
try:
    figure_font = font_manager.FontProperties(
        fname=font_manager.findfont("Arial", fallback_to_default=False)
    ).get_name()
except ValueError:
    available = font_manager.get_font_names()
    figure_font = "Liberation Sans" if "Liberation Sans" in available else "DejaVu Sans"
    print("Arial unavailable. Rendering a preview with", figure_font)
mpl.rcParams.update(
    {
        "savefig.bbox": None,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "PyropDB-DKD-20261215",
        "font.family": figure_font,
        "font.size": 7.5,
        "pdf.compression": 8,
        "axes.unicode_minus": True,
        "image.interpolation": "none",
    }
)
width = 175 * 72 / 25.4
height = 562
fig = plt.figure(figsize=(width / 72, height / 72), dpi=144, facecolor="white")
black = "#17212A"
gray = "#424D56"
grayline = "#AAB4BD"
cmap = mpl.colormaps["RdBu_r"]
L = 6.5
leftend = 226
Q = 245.5
blue = COLORS["cb_blue"]
orange = COLORS["cb_orange"]
green = COLORS["green"]
cohort_colors = [blue, orange, green]


def ux(x):
    return x / width


def uy(y):
    return 1 - y / height


def text(x, y, s, fs=7.5, b=False, color=black, align="left", italic=False, rot=0, z=7):
    return fig.text(
        ux(x),
        uy(y),
        s,
        size=fs,
        color=color,
        weight="bold" if b else "normal",
        va="center",
        ha=align,
        style="italic" if italic else "normal",
        rotation=rot,
        rotation_mode="anchor",
        zorder=z,
    )


# Size short, mixed-style labels with the actual font glyph advances.
from matplotlib.textpath import TextToPath

metrics = TextToPath()


def measured(s, fs, italic=False, bold=False):
    f = font_manager.FontProperties(
        family=figure_font,
        size=fs,
        style="italic" if italic else "normal",
        weight="bold" if bold else "normal",
    )
    return metrics.get_text_width_height_descent(s, f, False)[0]


def statlabel(x, y, parts, fs, align):
    spans = [(word, word in ("P", "q")) for word in parts]
    if align == "right":
        x -= sum(measured(word, fs, it) for word, it in spans)
    for word, it in spans:
        text(x, y, word, fs, italic=it, color=gray)
        x += measured(word, fs, it)


def line(x1, y1, x2, y2, color=grayline, lw=0.55, z=5):
    fig.add_artist(
        Line2D(
            [ux(x1), ux(x2)],
            [uy(y1), uy(y2)],
            color=color,
            lw=lw,
            solid_capstyle="butt",
            transform=fig.transFigure,
            zorder=z,
        )
    )


def box(x, y, ww, hh, fill="white", edge="none", lw=0, rad=0, z=1):
    # Rounded corners and strokes stay editable in vector output.
    args = ((ux(x), uy(y + hh)), ux(ww), hh / height)
    opts = dict(
        facecolor=fill,
        edgecolor=edge,
        linewidth=lw,
        transform=fig.transFigure,
        zorder=z,
    )
    patch = (
        mpatches.FancyBboxPatch(
            *args,
            boxstyle="round,pad=0,rounding_size=" + str(rad / width),
            mutation_aspect=width / height,
            **opts,
        )
        if rad
        else mpatches.Rectangle(*args, **opts)
    )
    fig.add_artist(patch)


def heading(x, y, letter, title):
    text(x, y, letter, 10, False, "#000000")
    text(x + 14, y, title, 9, True)


def valstr(num, places=2):
    return ("%.*f" % (places, num)).replace("-", "−")


def normc(v, maxval):
    return cmap(float(np.clip((v + maxval) / (2 * maxval), 0, 1)))


def contrast(c):
    rgb = np.asarray(c[:3])
    v = np.where(rgb < 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    lum = float(v @ [0.2126, 0.7152, 0.0722])
    return "#FFFFFF" if lum < 0.183 else "#101820"


def cbar(x, y, h, vmax, label):
    ax = fig.add_axes([ux(x), uy(y + h), ux(6.7), h / height])
    ax.imshow(
        np.linspace(vmax, -vmax, 512)[:, None],
        cmap=cmap,
        aspect="auto",
        vmin=-vmax,
        vmax=vmax,
        interpolation="bilinear",
    )
    ax.set_axis_off()
    vals = range(vmax, -vmax - 1, -1)
    for v in vals:
        yy = y + h * (vmax - v) / (2 * vmax)
        line(x + 6.7, yy, x + 9.3, yy, color=gray, lw=0.55)
        text(x + 11.3, yy, str(v).replace("-", "−"), 7, color=gray)
    if label == "NES":
        text(x + 26, y + h / 2, label, 7.4, b=True, align="center", color=gray, rot=90)
    else:
        pieces = [("log", 7.4, 0), ("2", 7.0, 1.85), (" fold change", 7.4, 0)]
        starty = (
            y + h / 2 + sum(measured(s, sz, bold=True) for s, sz, offset in pieces) / 2
        )
        for s, sz, offset in pieces:
            text(x + 26 + offset, starty, s, sz, b=True, color=gray, rot=90)
            starty -= measured(s, sz, bold=True)


def tile(x, y, w, h, v, vmax, sig=False):
    miss = not np.isfinite(v)
    c = "#F1F3F4" if miss else normc(v, vmax)
    box(x, y, w, h, c)
    label = "NA" if miss else valstr(v) + ("*" if sig else "")
    text(
        x + w / 2,
        y + h / 2,
        label,
        7.9 if vmax == 2 else 7.6,
        b=sig,
        color="#626B73" if miss else contrast(c),
        align="center",
    )


def axes_lines(x, y, w, h, nr):
    for j in [1, 2]:
        line(x + w * j / 3, y, x + w * j / 3, y + h, "#FFFFFF", 0.5)
    for j in range(1, nr):
        line(x, y + h * j / nr, x + w, y + h * j / nr, "#FFFFFF", 0.5)


def cols(x, y, w):
    for j, ds in enumerate(datasets):
        text(x + (j + 0.5) * w / 3, y, codes[ds], 7.7, True, align="center")


heading(L, 9, "A", "Study cohorts")
heading(Q, 9, "B", "Enrichment by regulatory role")
heading(L, 211, "C", "Driver enrichment in human datasets")
heading(Q, 211, "D", "Recurrent driver genes")
# Panel A: keep the three color-coded boxes and all sample and assay details.
for j, study in enumerate(study_source):
    col = cohort_colors[j]
    y = 25 + j * 52.5
    box(L, y, leftend - L, 46.5, edge=col, lw=0.92, rad=4)
    ds = study["dataset"]
    box(L + 7, y + 6, 18, 10.8, fill=col, rad=2)
    text(
        L + 16,
        y + 11.4,
        codes[ds],
        7.2,
        True,
        contrast(mpl.colors.to_rgba(col)),
        align="center",
    )
    text(L + 30, y + 11.4, ds, 8.3, True)
    text(leftend - 8, y + 11.4, study["role"], 7.7, True, gray, align="right")
    text(
        L + 8,
        y + 24.6,
        ("Microdissected human glomeruli", "Human kidney tissue", "Mouse renal cortex")[
            j
        ],
        7.5,
    )
    text(
        leftend - 8,
        y + 24.6,
        f"{study['n_dkd']} DKD / {study['n_control']} controls",
        7.5,
        True,
        align="right",
    )
    method = ("Moderated linear model", "PyDESeq2", "PyDESeq2, ortholog mapping")[j]
    text(L + 8, y + 36.6, study["platform"] + "   ·   " + method, 7.15, color=gray)
text(L + 1, 188, "Five hypertensive ReninAAV mice were excluded.", 7.1, color=gray)
# Panel B: four roles, three datasets, a single asterisk for the joint criteria.
hx = 311
hw = 139.5
hy = 36
hh = 140.5
cols(hx, 26.5, hw)
for i, term in enumerate(terms):
    text(hx - 7, hy + hh * (i + 0.5) / 4, term.capitalize(), 7.8, align="right")
    for j, ds in enumerate(datasets):
        row = summary.loc[(summary.dataset == ds) & (summary.Term == term)].iloc[0]
        ok = abs(row.NES) > 1 and row["NOM p-val"] < 0.05 and row["FDR q-val"] < 0.25
        tile(hx + hw * j / 3, hy + hh * i / 4, hw / 3, hh / 4, row.NES, 2, ok)
axes_lines(hx, hy, hw, hh, 4)
cbar(461, 53, 106, 2, "NES")
statlabel(
    Q + 13,
    188,
    ["*   |NES| > 1, nominal ", "P", " < 0.05 and FDR ", "q", " < 0.25"],
    7.15,
    "left",
)
# Panel C: exact JPEG assets, no crop, resampling, recoloring or curve redraw.
expected = [
    "8dcde18b67ab0ff8c25d9c5eb34b6d7c410f149ce5ce3f4a502051733d05fdc1",
    "98e65621bc8f6af63b241df97da734033202e8ac1761fa8b14aebded0617d0f4",
]
for j, ds in enumerate(datasets[:2]):
    source = Path(API_DIR) / ds / "driver.jpg"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == expected[j]
    im = Image.open(source)
    top = 225 + j * 169
    m = api_results[ds + "_driver"]
    text(L + 1, top + 3, ds, 7.9, True)
    statlabel(
        leftend - 1,
        top + 3,
        [
            "NES = " + valstr(m["NES"], 3) + "    ",
            "P",
            " = " + valstr(m["NOM p-val"], 3) + "    FDR ",
            "q",
            " = " + valstr(m["FDR q-val"], 3),
        ],
        7.15,
        "right",
    )
    pw = 201
    ph = pw * im.height / im.width
    xp = L + (leftend - L - pw) / 2
    ax = fig.add_axes([ux(xp), uy(top + 11 + ph), ux(pw), ph / height])
    ax.imshow(im, interpolation="none", aspect="equal")
    ax.set_axis_off()
# Panel D: role membership is independent of the sign of the expression change.
dx = 325
dw = hx + hw - dx
dy = 239
dh = 301.5
dy0 = dh / 12
cols(dx, 227, dw)
text(Q + 13, 227, "Pair", 7.4, True, gray, align="center")
text(dx - 6.5, 227, "Gene", 7.4, True, gray, align="right")
for i, gene in enumerate(gene_labels):
    cy = dy + dy0 * (i + 0.5)
    text(dx - 6.5, cy, gene, 7.65, italic=True, align="right")
    for j, fc in enumerate(fc_matrix[i]):
        tile(dx + j * dw / 3, dy + i * dy0, dw / 3, dy0, fc, 3)
axes_lines(dx, dy, dw, dh, 12)
for j in [9, 10]:
    line(Q, dy + dy0 * j, dx, dy + dy0 * j, "#B2BFC7", 0.65)
    line(dx, dy + dy0 * j, dx + dw, dy + dy0 * j, "white", 1.5)
for i, n, k in [(0, 9, "H1 + H2"), (9, 1, "H1 + M"), (10, 2, "H2 + M")]:
    assert all(pair_by_gene[g] == k for g in gene_labels[i : i + n])
    y1 = dy + dy0 * i + 3.5
    y2 = dy + dy0 * (i + n) - 3.5
    bx = 279
    line(bx, y1, bx, y2, gray, 0.75)
    line(bx, y1, bx + 4, y1, gray, 0.75)
    line(bx, y2, bx + 4, y2, gray, 0.75)
    text(Q + 13, (y1 + y2) / 2, k, 7.25, True, gray, align="center")
cbar(461, dy + 68, dh - 136, 3, "log2 fold change")
text(
    Q,
    551.5,
    "Pair, datasets sharing a leading-edge gene    NA, not ranked",
    7.05,
    color=gray,
)
# Every vector element is positioned at its final physical size. SVG retains text.
pdfdest = dest
pdfdest.mkdir(parents=True, exist_ok=True)
fig.savefig(
    pdfdest / "Fig5.pdf",
    format="pdf",
    dpi=600,
    pad_inches=0,
    metadata={
        "Title": "PyropDB | Diabetic kidney disease",
        "CreationDate": None,
        "ModDate": None,
    },
)
fig.savefig(
    dest / "Fig5.svg", format="svg", dpi=600, pad_inches=0, metadata={"Date": None}
)
fig.savefig(dest / "Fig5.png", format="png", dpi=600, pad_inches=0)
plt.close(fig)
print("Fig. 5: 175 mm; rows 9/1/2; 59 source rows; literal website images verified")
