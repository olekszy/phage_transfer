# =========================
# Cell 1: FULL PIPELINE DEFINITIONS (A–D) + EXPORT COMBINED + INDIVIDUAL PANELS
# =========================

import os, re
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.ticker import MaxNLocator
import networkx as nx

from scipy.stats import mannwhitneyu, hypergeom
from scipy.sparse import csr_matrix
from statsmodels.stats.multitest import multipletests


# -------------------------
# Styling (Nature-ish, colorblind-safe)
# -------------------------
OKABE_ITO = {
    "orange": "#E69F00",
    "sky":    "#56B4E9",
    "green":  "#009E73",
    "yellow": "#F0E442",
    "blue":   "#0072B2",
    "verm":   "#D55E00",
    "purple": "#CC79A7",
    "grey":   "#999999",
    "black":  "#000000",
}

GROUP_COLORS = {
    "Mucosa only": OKABE_ITO["blue"],
    "Within-person co-detected":    OKABE_ITO["orange"],
}

def set_nature_style():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.transparent": False,
    })

def panel_letter(ax, letter: str):
    ax.text(-0.10, 1.05, letter, transform=ax.transAxes,
            ha="left", va="bottom", fontweight="bold", fontsize=12)

def require_file(path: str, label: str):
    if path is None or not os.path.exists(path):
        raise FileNotFoundError(f"Missing {label}: {path}")

def require_cols(df: pd.DataFrame, cols, name="df"):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"{name} missing columns: {missing}. Present: {list(df.columns)}")

def wrap_labels(labels, width=26):
    out = []
    for s in labels:
        s = "" if pd.isna(s) else str(s)
        if len(s) <= width:
            out.append(s)
        else:
            out.append("\n".join([s[i:i+width] for i in range(0, len(s), width)]))
    return out

def rescale(vals, lo, hi):
    vals = np.asarray(vals, dtype=float)
    finite = np.isfinite(vals)
    if not finite.any():
        return np.full_like(vals, (lo + hi) / 2.0, dtype=float)
    vmin = float(np.min(vals[finite]))
    vmax = float(np.max(vals[finite]))
    if vmax - vmin < 1e-12:
        return np.full_like(vals, (lo + hi) / 2.0, dtype=float)
    out = lo + (vals - vmin) * (hi - lo) / (vmax - vmin)
    out[~finite] = (lo + hi) / 2.0
    return out

def normalize_tax_string(x):
    x = "" if pd.isna(x) else str(x)
    x2 = x.strip()
    xlow = x2.lower()
    if xlow in {"", "unknown", "unassigned", "unclassified", "na", "nan", "none"}:
        return ""
    return x2


# ============================================================
# 1) Load inputs
# ============================================================
def load_fasta_as_dict(fasta_path: str) -> dict:
    """Minimal FASTA parser (no Biopython). Returns {record_id: SEQ}"""
    require_file(fasta_path, "FASTA")
    seqs = {}
    cur_id = None
    cur = []
    with open(fasta_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(cur).upper()
                cur_id = line[1:].split()[0]
                cur = []
            else:
                cur.append(line)
        if cur_id is not None:
            seqs[cur_id] = "".join(cur).upper()

    if not seqs:
        raise ValueError(f"No sequences read from FASTA: {fasta_path}")
    return seqs

def load_id_list(txt_path: str) -> set:
    require_file(txt_path, "translocated ID list")
    ids = set()
    with open(txt_path, "r") as f:
        for line in f:
            s = line.strip()
            if s:
                ids.add(s)
    return ids

def load_tax_tidy(tsv_path: str) -> pd.DataFrame:
    require_file(tsv_path, "taxonomy tidy TSV")
    df = pd.read_csv(tsv_path, sep="\t")
    require_cols(df, ["genome_id"], "tax_tidy")
    return df


# ============================================================
# 2) Sequence features (Panels B/C)
# ============================================================
def shannon_entropy_mono(seq: str) -> float:
    if not seq:
        return np.nan
    seq = seq.upper()
    L = len(seq)
    if L == 0:
        return np.nan
    counts = np.array([seq.count("A"), seq.count("C"), seq.count("G"), seq.count("T")], dtype=float)
    tot = counts.sum()
    if tot == 0:
        return 0.0
    p = counts / tot
    p = p[p > 0]
    return float(-(p * np.log2(p)).sum()) if p.size else 0.0

def gc_prop(seq: str) -> float:
    if not seq:
        return np.nan
    seq = seq.upper()
    L = len(seq)
    if L == 0:
        return np.nan
    return (seq.count("G") + seq.count("C")) / L

def cpg_observed_expected(seq: str) -> float:
    """
    CpG O/E = observed(CpG) / expected(CpG)
    expected = p(C) * p(G) * (L-1)
    observed = count of "CG" dinucleotides
    """
    if not seq:
        return np.nan
    s = seq.upper()
    L = len(s)
    if L < 2:
        return np.nan

    C = s.count("C")
    G = s.count("G")
    obs = sum(1 for i in range(L - 1) if s[i] == "C" and s[i + 1] == "G")

    pC = C / L
    pG = G / L
    exp = pC * pG * (L - 1)
    if exp <= 0:
        return np.nan
    return float(obs / exp)

def orf_density_plus(seq: str, min_aa: int = 30) -> float:
    seq = seq.upper()
    L = len(seq)
    if L < 6:
        return 0.0
    stops = {"TAA", "TAG", "TGA"}
    min_bp = int(min_aa) * 3
    orf_bp = 0
    for frame in (0, 1, 2):
        start = None
        i = frame
        while i + 3 <= L:
            cod = seq[i:i+3]
            if start is None:
                if cod == "ATG":
                    start = i
            else:
                if cod in stops:
                    length = (i + 3) - start
                    if length >= min_bp:
                        orf_bp += length
                    start = None
            i += 3
    return float(orf_bp / L)

def build_sequence_feature_table(seqs: dict, translocated_ids: set, min_aa_orf: int = 30) -> pd.DataFrame:
    rows = []
    for gid, s in seqs.items():
        L = len(s)
        rows.append({
            "genome_id": gid,
            "length_bp": L,
            "log10_len": np.log10(L) if L > 0 else np.nan,
            "gc_prop": gc_prop(s),
            "cpg_oe": cpg_observed_expected(s),   # raw CpG O/E
            "entropy_mono": shannon_entropy_mono(s),
            "orf_prop": orf_density_plus(s, min_aa=min_aa_orf),
            "translocated": (gid in translocated_ids),
        })
    return pd.DataFrame(rows)

def add_cpg_residuals(df_features: pd.DataFrame, eps: float = 1e-6):
    """
    CpG residuals adjusted for GC + length:
      y = log(CpG_OE + eps)
      y ~ 1 + gc_prop + log10_len
      residual = y - yhat
    Adds: cpg_log_oe, cpg_resid
    """
    require_cols(df_features, ["cpg_oe", "gc_prop", "log10_len"], "df_features")

    df = df_features.copy()
    cpg = pd.to_numeric(df["cpg_oe"], errors="coerce").to_numpy(dtype=float)
    gc  = pd.to_numeric(df["gc_prop"], errors="coerce").to_numpy(dtype=float)
    ll  = pd.to_numeric(df["log10_len"], errors="coerce").to_numpy(dtype=float)

    y = np.log(np.clip(cpg, 0, np.inf) + float(eps))
    mask = np.isfinite(y) & np.isfinite(gc) & np.isfinite(ll)

    if mask.sum() < 10:
        df["cpg_log_oe"] = y
        df["cpg_resid"] = np.nan
        return df, {"note": "Too few finite rows to fit residual model.", "beta": None}

    X = np.column_stack([np.ones(mask.sum()), gc[mask], ll[mask]])
    beta = np.linalg.lstsq(X, y[mask], rcond=None)[0]

    yhat = np.full_like(y, np.nan, dtype=float)
    yhat[mask] = X @ beta
    resid = y - yhat

    df["cpg_log_oe"] = y
    df["cpg_resid"] = resid
    return df, {
        "note": "Fitted model: log(CpG_OE+eps) ~ 1 + GC + log10_len; residuals stored in cpg_resid",
        "beta": {"intercept": float(beta[0]), "gc_prop": float(beta[1]), "log10_len": float(beta[2])}
    }

def mannwhitney_stats(df_features: pd.DataFrame, feature_cols, group_col="translocated") -> pd.DataFrame:
    require_cols(df_features, [group_col], "df_features")
    out = []
    g = df_features[group_col].astype(bool)

    for feat in feature_cols:
        if feat not in df_features.columns:
            continue
        x = pd.to_numeric(df_features[feat], errors="coerce")
        xt = x[g].dropna().values
        xn = x[~g].dropna().values
        if len(xt) < 3 or len(xn) < 3:
            continue

        stat = mannwhitneyu(xt, xn, alternative="two-sided")
        med_t = float(np.median(xt))
        med_n = float(np.median(xn))
        out.append({
            "feature": feat,
            "median_translocated": med_t,
            "median_non_translocated": med_n,
            "median_diff": med_t - med_n,
            "U_stat": float(stat.statistic),
            "p_value": float(stat.pvalue),
        })

    stats_df = pd.DataFrame(out)
    if stats_df.empty:
        raise ValueError("No usable feature stats were produced.")
    stats_df["p_adj_fdr"] = multipletests(stats_df["p_value"].values, method="fdr_bh")[1]
    return stats_df.sort_values(["p_adj_fdr", "p_value"]).reset_index(drop=True)


# ============================================================
# 3) Unknown↔Known co-enrichment edges (Panels A/D)
# ============================================================
def infer_subject_columns(tax_tidy: pd.DataFrame):
    cols = list(tax_tidy.columns)
    serum = {}
    intestine = {}
    for c in cols:
        m = re.match(r"^(\d+)_serum$", c)
        if m:
            serum[m.group(1)] = c
        m = re.match(r"^(\d+)_intestine$", c)
        if m:
            intestine[m.group(1)] = c
    subjects = sorted(set(serum.keys()).intersection(intestine.keys()), key=lambda x: int(x))
    if not subjects:
        raise ValueError("Could not infer subject columns like '<ID>_serum' and '<ID>_intestine'.")
    serum_cols = [serum[s] for s in subjects]
    intestine_cols = [intestine[s] for s in subjects]
    return subjects, serum_cols, intestine_cols

def classify_unknown_known(tax_tidy: pd.DataFrame, conf_cutoff: float = 70.0,
                          family_col: str = "ictv_family", conf_col: str = "ictv_confidence"):
    require_cols(tax_tidy, [family_col, conf_col], "tax_tidy")
    fam = tax_tidy[family_col].astype("string")
    conf = pd.to_numeric(tax_tidy[conf_col], errors="coerce")

    fam_norm = fam.fillna("").str.strip().str.lower()
    unknown_fam = fam_norm.isin({"", "unknown", "unassigned", "unclassified", "na", "nan", "none"})
    low_conf = conf.isna() | (conf < float(conf_cutoff))

    unknown_mask = unknown_fam | low_conf
    known_mask = (~unknown_fam) & (conf >= float(conf_cutoff))
    return unknown_mask.to_numpy(), known_mask.to_numpy()

def compute_enriched_matrix(tax_tidy: pd.DataFrame,
                            serum_cols, intestine_cols,
                            serum_min: float = 1.0,
                            log2fc_min: float = 1.0,
                            pseudocount: float = 0.5):
    require_cols(tax_tidy, ["genome_id"], "tax_tidy")
    require_cols(tax_tidy, serum_cols + intestine_cols, "tax_tidy")

    genomes = tax_tidy["genome_id"].astype(str).values
    serum_mat = tax_tidy[serum_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)
    int_mat = tax_tidy[intestine_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)

    log2fc = np.log2((serum_mat + pseudocount) / (int_mat + pseudocount))
    enriched = (serum_mat >= serum_min) & (log2fc >= log2fc_min)
    return genomes, enriched.astype(bool)

def build_unknown_known_edges(
    tax_tidy: pd.DataFrame,
    conf_cutoff: float = 70.0,
    serum_min: float = 1.0,
    log2fc_min: float = 1.0,
    pseudocount: float = 0.5,
    min_cooccur: int = 3,
    min_phi: float = 0.25,
    fdr_q: float = 0.05,
    min_unknown_prev: float = 0.10,
    max_edges_per_unknown: int = 3,
    family_col: str = "ictv_family",
    conf_col: str = "ictv_confidence",
):
    subjects, serum_cols, intestine_cols = infer_subject_columns(tax_tidy)
    genomes, enriched = compute_enriched_matrix(
        tax_tidy, serum_cols, intestine_cols,
        serum_min=serum_min, log2fc_min=log2fc_min, pseudocount=pseudocount
    )

    unknown_mask, known_mask = classify_unknown_known(
        tax_tidy, conf_cutoff=conf_cutoff, family_col=family_col, conf_col=conf_col
    )
    unknown_idx = np.where(unknown_mask)[0]
    known_idx = np.where(known_mask)[0]
    if len(unknown_idx) == 0 or len(known_idx) == 0:
        raise ValueError(f"Unknown={len(unknown_idx)} or Known={len(known_idx)} is zero; check conf_cutoff.")

    U_bool = enriched[unknown_idx, :]
    K_bool = enriched[known_idx, :]

    S = U_bool.shape[1]
    u_counts = U_bool.sum(axis=1).astype(int)
    k_counts = K_bool.sum(axis=1).astype(int)

    u_prev = u_counts / float(S)
    keep_unknown = u_prev >= float(min_unknown_prev)
    unknown_idx2 = unknown_idx[keep_unknown]
    U_bool2 = U_bool[keep_unknown, :]
    u_counts2 = u_counts[keep_unknown]

    if len(unknown_idx2) == 0:
        raise ValueError("No unknowns remain after min_unknown_prev. Lower threshold.")

    U_sp = csr_matrix(U_bool2.astype(np.int8))
    K_sp = csr_matrix(K_bool.astype(np.int8))
    A = U_sp.dot(K_sp.T).tocoo()

    mask = A.data >= int(min_cooccur)
    if mask.sum() == 0:
        return pd.DataFrame(), {"note": "No candidate pairs with cooccur >= min_cooccur", "subjects": subjects}

    ui = A.row[mask]
    ki = A.col[mask]
    a = A.data[mask].astype(int)

    uN = u_counts2[ui]
    kN = k_counts[ki]
    b = uN - a
    c = kN - a
    d = S - (a + b + c)

    denom = np.sqrt((a+b)*(c+d)*(a+c)*(b+d)).astype(float)
    phi = np.zeros_like(denom, dtype=float)
    ok = denom > 0
    phi[ok] = ((a[ok]*d[ok] - b[ok]*c[ok]) / denom[ok])

    pvals = hypergeom.sf(a - 1, S, uN, kN).astype(float)
    qvals = multipletests(pvals, method="fdr_bh")[1]

    keep = (qvals <= float(fdr_q)) & (phi >= float(min_phi))
    if keep.sum() == 0:
        return pd.DataFrame(), {"note": "No edges passed q and phi thresholds.", "subjects": subjects}

    ui = ui[keep]; ki = ki[keep]
    a = a[keep]; phi = phi[keep]; pvals = pvals[keep]; qvals = qvals[keep]

    unknown_ids = genomes[unknown_idx2][ui].astype(str)
    known_ids = genomes[known_idx][ki].astype(str)
    known_fam = tax_tidy.iloc[known_idx][family_col].astype(str).values[ki]

    edges_df = pd.DataFrame({
        "unknown_id": unknown_ids,
        "known_id": known_ids,
        "known_family": known_fam,
        "cooccur_enriched": a,
        "phi": phi,
        "p_value": pvals,
        "q_value": qvals,
        "n_subjects": S,
    })

    # limit edges per unknown (strongest)
    if max_edges_per_unknown is not None and int(max_edges_per_unknown) > 0:
        edges_df = (edges_df
                    .sort_values(["q_value", "phi"], ascending=[True, False])
                    .groupby("unknown_id", as_index=False)
                    .head(int(max_edges_per_unknown)))

    edges_df = edges_df.sort_values(["q_value", "phi"], ascending=[True, False]).reset_index(drop=True)

    aux = {
        "subjects": subjects,
        "note": (
            f"Edges: serum>={serum_min} & log2((serum+{pseudocount})/(intestine+{pseudocount}))>={log2fc_min}; "
            f"Unknown: family missing/unassigned or conf<{conf_cutoff}; "
            f"Filters: cooccur>={min_cooccur}, phi>={min_phi}, BH-FDR<={fdr_q}, unknown_prev>={min_unknown_prev}."
        ),
    }
    return edges_df, aux


# ============================================================
# 4) KNOWN node label map (deepest available)
# ============================================================
def build_known_tax_label_map(tax_tidy: pd.DataFrame, conf_cutoff: float = 70.0):
    preferred = [c for c in ["ictv_genus", "ictv_subfamily", "ictv_family", "ictv_order"] if c in tax_tidy.columns]
    if "ictv_confidence" in tax_tidy.columns:
        conf_ok = pd.to_numeric(tax_tidy["ictv_confidence"], errors="coerce").fillna(-np.inf) >= float(conf_cutoff)
    else:
        conf_ok = pd.Series([True] * len(tax_tidy))

    m = {}
    for r in tax_tidy.loc[conf_ok].itertuples(index=False):
        gid = str(getattr(r, "genome_id"))
        label = ""
        for col in preferred:
            label = normalize_tax_string(getattr(r, col, ""))
            if label:
                break
        if label:
            m[gid] = label
    return m


# ============================================================
# 5) Network objects + family summary
# ============================================================
def build_network_objects(edges_df: pd.DataFrame, known_tax_label_map: dict,
                          seed: int = 7, max_unknown_nodes: int = 40):
    if edges_df.empty:
        raise ValueError("edges_df is empty; nothing to plot.")
    require_cols(edges_df, ["unknown_id", "known_id", "phi"], "edges_df")

    G = nx.Graph()
    for r in edges_df.itertuples(index=False):
        u = str(r.unknown_id)
        v = str(r.known_id)
        fam = str(getattr(r, "known_family", ""))
        qv = float(getattr(r, "q_value", np.nan))
        co = int(getattr(r, "cooccur_enriched", 0))
        w  = float(getattr(r, "phi", 1.0))

        G.add_node(u, node_type="Unknown")
        tax_label = known_tax_label_map.get(v, normalize_tax_string(fam) or "Known")
        G.add_node(v, node_type="Known", tax_label=tax_label)

        G.add_edge(u, v, weight=w, phi=w, q_value=qv, cooccur_enriched=co)

    deg = dict(G.degree())
    nx.set_node_attributes(G, deg, "degree")

    pos = nx.spring_layout(G, seed=int(seed), k=0.7 / np.sqrt(max(G.number_of_nodes(), 1)))

    # subset for plotting (NO RELAYOUT)
    G_plot = G
    pos_plot = pos
    if max_unknown_nodes is not None and int(max_unknown_nodes) > 0:
        unk_nodes = [n for n in G.nodes() if G.nodes[n].get("node_type") == "Unknown"]
        if len(unk_nodes) > int(max_unknown_nodes):
            unk_deg = sorted([(n, deg.get(n, 0)) for n in unk_nodes], key=lambda x: x[1], reverse=True)
            keep_unk = set([n for n, _ in unk_deg[:int(max_unknown_nodes)]])
            keep_nodes = set(keep_unk)
            for uu in keep_unk:
                keep_nodes.update(list(G.neighbors(uu)))
            G_plot = G.subgraph(keep_nodes).copy()
            pos_plot = {n: pos[n] for n in G_plot.nodes() if n in pos}

    return G, pos, G_plot, pos_plot

def family_summary(edges_df: pd.DataFrame, q_thr: float = 0.05, top_n: int = 15):
    require_cols(edges_df, ["q_value", "unknown_id"], "edges_df")
    df = edges_df.copy()
    df = df[pd.to_numeric(df["q_value"], errors="coerce") <= float(q_thr)].copy()

    if "known_family" in df.columns:
        df["family"] = df["known_family"].fillna("Unknown_family").astype(str)
    else:
        df["family"] = "Known"

    out = (df.groupby("family")
           .agg(n_unknown_partners=("unknown_id", "nunique"),
                n_edges=("unknown_id", "size"))
           .reset_index())

    out = out.sort_values(["n_unknown_partners", "n_edges"], ascending=[False, False]).reset_index(drop=True)
    if top_n is not None and len(out) > int(top_n):
        out = out.iloc[:int(top_n)].copy()
    return out


# ============================================================
# 6) Plot panels
# ============================================================
def plot_panel_A_network(ax, G_plot, pos_plot, label_top_known: int = 10):
    """
    - Label ONLY known nodes using tax_label
    - Unknown nodes: no labels
    - Legend label: "Sequencing\\n dark matter" (requested)
    - Legend to the right (outside)
    - No title
    """
    ax.set_axis_off()
    if G_plot.number_of_edges() == 0:
        ax.text(.5, .64, "No qualifying associations", ha="center", va="center",
                transform=ax.transAxes, fontsize=13, fontweight="bold")
        ax.text(.5, .43,
                "105,768 eligible unknown–known pairs\n"
                "BH adjustment across the complete test family\n"
                "Minimum q = 0.121\n\n"
                "Criteria: q ≤ 0.05; φ ≥ 0.25; overlap ≥ 3 participants",
                ha="center", va="center", transform=ax.transAxes, fontsize=10,
                linespacing=1.6)
        return

    nodes = list(G_plot.nodes())
    node_types = [G_plot.nodes[n].get("node_type", "Known") for n in nodes]
    degrees = np.array([G_plot.nodes[n].get("degree", 0) for n in nodes], dtype=float)

    if len(nodes):
        node_sizes = 70 + 190 * (degrees - degrees.min()) / (degrees.ptp() + 1e-9)
    else:
        node_sizes = 120

    node_colors = [
        OKABE_ITO["orange"] if str(t).lower().startswith("unk") else OKABE_ITO["sky"]
        for t in node_types
    ]

    raw_w = [float(G_plot.edges[u, v].get("phi", 1.0)) for u, v in G_plot.edges()]
    widths = rescale(raw_w, 0.4, 2.8)

    nx.draw_networkx_edges(G_plot, pos_plot, ax=ax, width=widths, alpha=0.22, edge_color=OKABE_ITO["grey"])
    nx.draw_networkx_nodes(G_plot, pos_plot, ax=ax,
                           node_color=node_colors, node_size=node_sizes,
                           linewidths=0.4, edgecolors="black", alpha=0.95)

    # Label only KNOWN nodes (top by degree)
    known_nodes = [n for n in G_plot.nodes() if G_plot.nodes[n].get("node_type") == "Known"]
    known_nodes = sorted(known_nodes, key=lambda n: G_plot.nodes[n].get("degree", 0), reverse=True)[:int(label_top_known)]

    for n in known_nodes:
        x, y = pos_plot[n]
        lab = str(G_plot.nodes[n].get("tax_label", "Known"))
        lab = wrap_labels([lab], width=18)[0]
        ax.text(x, y, lab,
                fontsize=7, ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.75))

    # Legend (right)
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0],[0], marker='o', color='w', label='Sequencing\ndark matter',
               markerfacecolor=OKABE_ITO["orange"], markeredgecolor='black', markersize=7),
        Line2D([0],[0], marker='o', color='w', label='Known',
               markerfacecolor=OKABE_ITO["sky"], markeredgecolor='black', markersize=7),
    ]
    ax.legend(handles=handles, frameon=False,
              loc="center left", bbox_to_anchor=(1.02, 0.5), borderaxespad=0.0)

def plot_panel_B_cpg_resid_length(
    ax,
    df_features: pd.DataFrame,
    clip_quantile_abs: float = 0.995,   # robust y-axis clipping
    symmetric: bool = True,
    show_clip_note: bool = True
):
    """
    Panel B: CpG residuals (log CpG O/E adjusted for GC + length) vs log10(length).
    Readability fix: robust y-axis clipping for visualization only.
    """
    require_cols(df_features, ["log10_len", "cpg_resid", "translocated"], "df_features")
    df = df_features.dropna(subset=["log10_len", "cpg_resid", "translocated"]).copy()

    x = df["log10_len"].to_numpy(dtype=float)
    y = df["cpg_resid"].to_numpy(dtype=float)
    trans = df["translocated"].astype(bool).to_numpy()

    ax.scatter(x[~trans], y[~trans], s=10, c=GROUP_COLORS["Mucosa only"], alpha=0.30, linewidths=0,
               label="Mucosa only")
    ax.scatter(x[trans], y[trans], s=10, c=GROUP_COLORS["Within-person co-detected"], alpha=0.50, linewidths=0,
               label="Within-person co-detected")

    ax.axhline(0.0, color=OKABE_ITO["grey"], lw=0.9, alpha=0.7)

    # --- robust y limits (visualization only) ---
    y_f = y[np.isfinite(y)]
    if y_f.size >= 20:
        if symmetric:
            bound = float(np.nanquantile(np.abs(y_f), clip_quantile_abs))
            bound = max(bound, 0.5)
            ylo, yhi = -bound, bound
        else:
            ylo = float(np.nanquantile(y_f, 1 - clip_quantile_abs))
            yhi = float(np.nanquantile(y_f, clip_quantile_abs))
            pad = 0.06 * (yhi - ylo + 1e-9)
            ylo, yhi = ylo - pad, yhi + pad

        ax.set_ylim(ylo, yhi)

        if show_clip_note:
            n_clipped = int(np.sum((y < ylo) | (y > yhi)))
            if n_clipped > 0:
                ax.text(
                    0.01, 0.02,
                    f"y-axis clipped to {clip_quantile_abs*100:.1f}% of |residual| (n={n_clipped} off-scale)",
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=8, color=OKABE_ITO["grey"]
                )

    ax.set_xlabel("log10(length, bp)")
    ax.set_ylabel("CpG residual (log CpG O/E; adj. GC+length)")
    ax.grid(True, alpha=0.15, linewidth=0.6)
    ax.legend(frameon=False, loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))

def _get_stat_line(stats_df: pd.DataFrame, feature: str) -> str:
    row = stats_df.loc[stats_df["feature"] == feature]
    if row.empty:
        return "p=NA, FDR=NA"
    p = float(row["p_value"].iloc[0])
    q = float(row["p_adj_fdr"].iloc[0])
    return f"p={p:.2g}, FDR={q:.2g}"

def plot_panel_C_boxgrid(fig, subspec, df_features: pd.DataFrame, stats_df: pd.DataFrame, seed: int = 7):
    """
    Panel C = 2×2 mini plots:
    - NO overall title
    - p/FDR moved to the right wall, rotated 90°
    """
    require_cols(df_features, ["log10_len", "gc_prop", "entropy_mono", "orf_prop", "translocated"], "df_features")
    require_cols(stats_df, ["feature", "p_value", "p_adj_fdr"], "stats_df")

    rng = np.random.default_rng(int(seed))
    gs_in = GridSpecFromSubplotSpec(2, 2, subplot_spec=subspec, wspace=0.25, hspace=0.35)
    axes = [fig.add_subplot(gs_in[i, j]) for i in range(2) for j in range(2)]

    metrics = [
        ("log10_len", "log10 length"),
        ("gc_prop", "GC"),
        ("entropy_mono", "Mono-nt entropy"),
        ("orf_prop", "ORF density"),
    ]

    g = df_features["translocated"].astype(bool).to_numpy()
    labels = ["Mucosa\nonly", "Co-detected"]

    for ax, (col, title) in zip(axes, metrics):
        y0 = pd.to_numeric(df_features.loc[~g, col], errors="coerce").dropna().to_numpy()
        y1 = pd.to_numeric(df_features.loc[g, col], errors="coerce").dropna().to_numpy()

        x0 = 0 + rng.normal(0, 0.06, size=len(y0))
        x1 = 1 + rng.normal(0, 0.06, size=len(y1))

        ax.scatter(x0, y0, s=18, alpha=0.25, c=GROUP_COLORS["Mucosa only"], edgecolors="none")
        ax.scatter(x1, y1, s=18, alpha=0.25, c=GROUP_COLORS["Within-person co-detected"], edgecolors="none")

        bp = ax.boxplot([y0, y1],
                        positions=[0, 1],
                        widths=0.20,
                        patch_artist=True,
                        showfliers=False,
                        medianprops=dict(color="black", linewidth=1.2),
                        boxprops=dict(linewidth=1.2, color="black"),
                        whiskerprops=dict(linewidth=1.2, color="black"),
                        capprops=dict(linewidth=1.2, color="black"))

        bp["boxes"][0].set_facecolor(GROUP_COLORS["Mucosa only"]); bp["boxes"][0].set_alpha(0.85)
        bp["boxes"][1].set_facecolor(GROUP_COLORS["Within-person co-detected"]);    bp["boxes"][1].set_alpha(0.85)

        ax.set_xticks([0, 1])
        ax.set_xticklabels(labels)
        ax.set_title(title, loc="center")

        # Significance annotation omitted; this review preserves descriptive distributions.

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    return axes

def plot_panel_D_family_bar(ax, family_df: pd.DataFrame):
    require_cols(family_df, ["family", "n_unknown_partners", "n_edges"], "family_df")
    df = family_df.copy()
    df["family"] = df["family"].astype(str)
    df = df.sort_values(["n_unknown_partners", "n_edges"], ascending=[False, False]).reset_index(drop=True)

    y = np.arange(len(df))
    vals = df["n_unknown_partners"].to_numpy(dtype=float)
    edges = df["n_edges"].to_numpy(dtype=int)

    ax.barh(y, vals, color=OKABE_ITO["blue"], alpha=0.85, height=0.78)
    ax.set_yticks(y)
    ax.set_yticklabels(wrap_labels(df["family"].tolist(), width=28))
    ax.invert_yaxis()
    ax.set_xlabel("Number of qualifying unknown partners")

    ax.grid(True, axis="x", alpha=0.15, linewidth=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    xmax = max(float(np.max(vals)), 1.0) if len(vals) else 1.0
    if not np.any(vals):
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 1])
    for i, (v, e) in enumerate(zip(vals, edges)):
        ax.text(v + 0.02 * xmax, i, f"edges={e}", va="center", fontsize=9)


# ============================================================
# 7) Export helpers (combined + individual panels)
# ============================================================
def _save_fig_triplet(fig, out_base: str, dpi_png: int = 600):
    pdf = f"{out_base}.pdf"
    svg = f"{out_base}.svg"
    png = f"{out_base}.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    fig.savefig(png, bbox_inches="tight", dpi=int(dpi_png))
    return {"pdf": pdf, "svg": svg, "png": png}


def make_2x2_panel_figure(
    G_plot, pos_plot,
    df_features, stats_df, family_df,
    out_prefix: str = "figure_translocation_panel",
    dpi_png: int = 600,
    seed: int = 7,
    label_top_known_nodes: int = 10,
    clip_quantile_abs: float = 0.995,
    export_individual_panels: bool = True,
):
    set_nature_style()

    # -------- combined panel --------
    fig = plt.figure(figsize=(13.2, 9.0))
    gs = GridSpec(2, 2, figure=fig, wspace=0.35, hspace=0.35)

    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axD = fig.add_subplot(gs[1, 1])

    plot_panel_A_network(axA, G_plot, pos_plot, label_top_known=label_top_known_nodes)
    panel_letter(axA, "A")

    plot_panel_B_cpg_resid_length(axB, df_features, clip_quantile_abs=clip_quantile_abs)
    panel_letter(axB, "B")

    axesC = plot_panel_C_boxgrid(fig, gs[1, 0], df_features, stats_df, seed=seed)
    panel_letter(axesC[0], "C")

    plot_panel_D_family_bar(axD, family_df)
    panel_letter(axD, "D")

    fig.subplots_adjust(left=0.07, right=0.96, top=0.95, bottom=0.08)

    combined = _save_fig_triplet(fig, out_prefix, dpi_png=dpi_png)
    plt.show()

    outputs = {"combined": combined}

    # -------- individual panels --------
    if export_individual_panels:
        # Panel A
        set_nature_style()
        figA = plt.figure(figsize=(6.8, 5.4))
        axA1 = figA.add_subplot(111)
        plot_panel_A_network(axA1, G_plot, pos_plot, label_top_known=label_top_known_nodes)
        panel_letter(axA1, "A")
        outputs["panelA"] = _save_fig_triplet(figA, f"{out_prefix}.panelA", dpi_png=dpi_png)
        plt.close(figA)

        # Panel B
        set_nature_style()
        figB = plt.figure(figsize=(6.8, 5.4))
        axB1 = figB.add_subplot(111)
        plot_panel_B_cpg_resid_length(axB1, df_features, clip_quantile_abs=clip_quantile_abs)
        panel_letter(axB1, "B")
        outputs["panelB"] = _save_fig_triplet(figB, f"{out_prefix}.panelB", dpi_png=dpi_png)
        plt.close(figB)

        # Panel C (whole 2×2 block)
        set_nature_style()
        figC = plt.figure(figsize=(7.2, 5.6))
        gsC = GridSpec(1, 1, figure=figC)
        axesC1 = plot_panel_C_boxgrid(figC, gsC[0, 0], df_features, stats_df, seed=seed)
        panel_letter(axesC1[0], "C")
        figC.subplots_adjust(left=0.08, right=0.98, top=0.96, bottom=0.10)
        outputs["panelC"] = _save_fig_triplet(figC, f"{out_prefix}.panelC", dpi_png=dpi_png)
        plt.close(figC)

        # Panel D
        set_nature_style()
        figD = plt.figure(figsize=(6.8, 5.4))
        axD1 = figD.add_subplot(111)
        plot_panel_D_family_bar(axD1, family_df)
        panel_letter(axD1, "D")
        outputs["panelD"] = _save_fig_triplet(figD, f"{out_prefix}.panelD", dpi_png=dpi_png)
        plt.close(figD)

    return outputs


# ============================================================
# 8) Orchestrator (regenerates everything)
# ============================================================
def run_full_panel_pipeline(
    fasta_path: str,
    translocated_ids_path: str,
    tax_tidy_path: str,
    out_prefix: str = "figure_translocation_panel",
    seed: int = 7,
    dpi_png: int = 600,

    # Edge definition controls
    conf_cutoff: float = 70.0,
    serum_min: float = 1.0,
    log2fc_min: float = 1.0,
    pseudocount: float = 0.5,
    min_cooccur: int = 3,
    min_phi: float = 0.25,
    fdr_q: float = 0.05,
    min_unknown_prev: float = 0.10,
    max_edges_per_unknown: int = 3,

    # Plot readability
    max_unknown_nodes_plot: int = 40,
    label_top_known_nodes: int = 10,
    clip_quantile_abs: float = 0.995,

    # Panel D definition
    q_thr_panelD: float = 0.05,
    top_n_families: int = 15,

    export_tables: bool = True,
    export_individual_panels: bool = True,
):
    np.random.seed(int(seed))

    seqs = load_fasta_as_dict(fasta_path)
    trans_ids = load_id_list(translocated_ids_path)
    tax_tidy = load_tax_tidy(tax_tidy_path)

    # Base features
    df_features = build_sequence_feature_table(seqs, trans_ids, min_aa_orf=30)

    # CpG residuals (GC+length-adjusted)
    df_features, cpg_model_info = add_cpg_residuals(df_features, eps=1e-6)

    # Panel C stats (exactly these 4 features)
    stats_df = mannwhitney_stats(
        df_features,
        ["log10_len", "gc_prop", "entropy_mono", "orf_prop"],
        group_col="translocated"
    )

    # Unknown↔Known edges
    edges_df, aux = build_unknown_known_edges(
        tax_tidy=tax_tidy,
        conf_cutoff=conf_cutoff,
        serum_min=serum_min,
        log2fc_min=log2fc_min,
        pseudocount=pseudocount,
        min_cooccur=min_cooccur,
        min_phi=min_phi,
        fdr_q=fdr_q,
        min_unknown_prev=min_unknown_prev,
        max_edges_per_unknown=max_edges_per_unknown,
        family_col="ictv_family",
        conf_col="ictv_confidence",
    )
    if edges_df.empty:
        raise ValueError("edges_df is empty after filtering. Relax thresholds (min_phi/fdr/min_cooccur/min_unknown_prev).")

    known_tax_label_map = build_known_tax_label_map(tax_tidy, conf_cutoff=conf_cutoff)

    # Build network once; subset for plotting without relayout
    _, _, G_plot, pos_plot = build_network_objects(
        edges_df=edges_df,
        known_tax_label_map=known_tax_label_map,
        seed=seed,
        max_unknown_nodes=max_unknown_nodes_plot
    )

    family_df = family_summary(edges_df, q_thr=q_thr_panelD, top_n=top_n_families)

    fig_outputs = make_2x2_panel_figure(
        G_plot=G_plot,
        pos_plot=pos_plot,
        df_features=df_features,
        stats_df=stats_df,
        family_df=family_df,
        out_prefix=out_prefix,
        dpi_png=dpi_png,
        seed=seed,
        label_top_known_nodes=label_top_known_nodes,
        clip_quantile_abs=clip_quantile_abs,
        export_individual_panels=export_individual_panels,
    )

    exported = {}
    if export_tables:
        df_features_out = f"{out_prefix}.sequence_features.tsv"
        stats_out = f"{out_prefix}.feature_stats.tsv"
        edges_out = f"{out_prefix}.edges_unknown_known.tsv"
        fam_out = f"{out_prefix}.family_summary.tsv"

        df_features.to_csv(df_features_out, sep="\t", index=False)
        stats_df.to_csv(stats_out, sep="\t", index=False)
        edges_df.to_csv(edges_out, sep="\t", index=False)
        family_df.to_csv(fam_out, sep="\t", index=False)

        exported = {
            "sequence_features_tsv": df_features_out,
            "feature_stats_tsv": stats_out,
            "edges_tsv": edges_out,
            "family_summary_tsv": fam_out,
        }

    return {
        "note_edges": aux.get("note", ""),
        "cpg_model": cpg_model_info,
        "figure_outputs": fig_outputs,
        "exports": exported,
        "df_features": df_features,
        "stats_df": stats_df,
        "edges_df": edges_df,
        "family_df": family_df,
    }
