"""
BCR repertoire analysis of B cells and antibody-secreting cells (ASCs) in dengue
(continues from the R script Bcell_ASC_dengue_analysis.R, steps 1-4)

    0. Setup
    5. BCR repertoire processing
    6. Clonal expansion
    7. Isotype usage
    8. Integration of BCR repertoire and transcriptional profiles
    9. Statistical analysis and data visualization (shared helpers, defined in 0)

Inputs
    - Cell Ranger VDJ output per sample: <sample>/filtered_contig_annotations.csv
                                         <sample>/filtered_contig.fasta
    - Annotated gene-expression object exported from R: Bcell_annotated.h5ad

Packages: dandelion 0.5.5, scirpy 0.22.3, scanpy, mudata, scipy, scikit-posthocs
"""

# =============================================================================
# 0. Setup
# =============================================================================
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import mudata as mu
import dandelion as ddl
import scirpy as ir
import scikit_posthocs as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

sc.settings.verbosity = 1
mu.set_options(pull_on_update=False)

# ---- Paths ------------------------------------------------------------------
DIR_VDJ = Path("VDJ")                                   # one folder per sample
GEX_H5AD = Path("R_seurat/output/objects/Bcell_annotated.h5ad")
DIR_OUT = Path("BCR_output")
DIR_FIG = DIR_OUT / "figures"
DIR_TAB = DIR_OUT / "tables"
for d in (DIR_OUT, DIR_FIG, DIR_TAB):
    d.mkdir(parents=True, exist_ok=True)

# ---- Samples (one sample per donor) ----------------------------------------
SAMPLES = sorted(p.name for p in DIR_VDJ.iterdir() if p.is_dir())

# ---- Shared labels ------------------------------------------------------------
SEVERITY_ORDER = ["Asymptomatic", "DF", "DHF"]
GROUP_ORDER = ["AD", "SD"]
ASC_TYPES = ["Plasmablast_riboHigh", "Plasmablast_riboLow",
             "Plasma_riboHigh", "Plasma_riboLow", "Plasma_ASS1_IGHA2High"]
ISOTYPES = ["IGHM", "IGHD", "IGHG1", "IGHG2", "IGHG3", "IGHG4",
            "IGHA1", "IGHA2", "IGHE"]


# ---- 9. Statistical helpers (used in steps 7-8) -----------------------------
def p_to_stars(p):
    """p < 0.05 *, < 0.01 **, < 0.001 ***, < 0.0001 ****; otherwise exact p."""
    if pd.isna(p):
        return "NA"
    if p < 0.0001:
        return "****"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return f"p = {p:.3f}"


def compare_groups(df, value, by_cols):
    """Per-donor values: Kruskal-Wallis (AD/DF/DHF) with Dunn's post hoc test
    (BH-adjusted), and Mann-Whitney U (AD vs SD). Returns two tables."""
    overall, dunn_rows = [], []
    for keys, sub in df.groupby(by_cols, observed=True):
        keys = keys if isinstance(keys, tuple) else (keys,)
        row = dict(zip(by_cols, keys))

        sev = [sub.loc[sub.severity == s, value].dropna() for s in SEVERITY_ORDER]
        ok_sev = all(len(x) >= 2 for x in sev)
        row["p_kruskal"] = stats.kruskal(*sev).pvalue if ok_sev else np.nan

        ad = sub.loc[sub.DiseaseGroup == "AD", value].dropna()
        sd = sub.loc[sub.DiseaseGroup == "SD", value].dropna()
        row["p_mannwhitney_AD_vs_SD"] = (
            stats.mannwhitneyu(ad, sd, alternative="two-sided").pvalue
            if len(ad) >= 2 and len(sd) >= 2 else np.nan
        )
        row["n_AD"], row["n_SD"] = len(ad), len(sd)
        overall.append(row)

        if ok_sev:
            dunn = sp.posthoc_dunn(sub.dropna(subset=[value]), val_col=value,
                                   group_col="severity", p_adjust="fdr_bh")
            for i, a in enumerate(SEVERITY_ORDER):
                for b in SEVERITY_ORDER[i + 1:]:
                    dunn_rows.append({**dict(zip(by_cols, keys)),
                                      "group1": a, "group2": b,
                                      "p_adj_dunn": dunn.loc[a, b]})

    overall = pd.DataFrame(overall)
    for col in ("p_kruskal", "p_mannwhitney_AD_vs_SD"):
        mask = overall[col].notna()
        overall.loc[mask, col.replace("p_", "padj_")] = multipletests(
            overall.loc[mask, col], method="fdr_bh")[1]
    overall["signif_AD_vs_SD"] = overall["p_mannwhitney_AD_vs_SD"].map(p_to_stars)
    return overall, pd.DataFrame(dunn_rows)


# =============================================================================
# 5. BCR repertoire processing
# =============================================================================

# ---- 5.1 Format contigs (prefix barcodes with sample ID, drop "-1") --------
ddl.pp.format_fastas(
    SAMPLES,
    prefix=SAMPLES,
    remove_trailing_hyphen_number=True,
    filename_prefix="filtered",
)

# ---- 5.2 Re-annotate with IgBLAST (IMGT) via Change-O -> AIRR format --------
ddl.pp.reannotate_genes(SAMPLES, org="human", filename_prefix="filtered")

# ---- 5.3 Heavy-chain V allele correction per donor (TIgGER) and germline ----
#          reconstruction (Change-O CreateGermlines)
for s in SAMPLES:
    ddl.pp.reassign_alleles(
        [s],
        combined_folder=str(DIR_OUT / "tigger" / s),
        org="human",
        filename_prefix="filtered",
    )

# ---- 5.4 Refine constant-region calls with blastn -----------------------------
ddl.pp.assign_isotypes(SAMPLES, org="human", filename_prefix="filtered", plot=False)

# ---- 5.5 Load, keep contigs with a germline and productive contigs ----------
contigs = pd.concat(
    [pd.read_csv(Path(s) / "dandelion" / "filtered_contig_dandelion.tsv", sep="\t")
     for s in SAMPLES],
    ignore_index=True,
)
n0 = len(contigs)
contigs = contigs[contigs["germline_alignment_d_mask"].notna()
                  & (contigs["germline_alignment_d_mask"] != "")]
contigs = contigs[contigs["productive"].astype(str).isin(["T", "True", "TRUE"])]
print(f"Contigs: {n0} loaded, {len(contigs)} with germline and productive")

vdj = ddl.Dandelion(contigs)

# ---- 5.6 Gene-expression object; link by cell barcode -----------------------
adata = sc.read_h5ad(GEX_H5AD)
adata.obs_names = adata.obs["index_column"].astype(str)   # "<Sample_ID>_<barcode>"
umap_key = next(k for k in adata.obsm if "umap" in k.lower())
adata.obsm["X_umap"] = adata.obsm[umap_key]

# ---- 5.7 Dandelion QC ------------------------------------------------------------
vdj, adata = ddl.pp.check_contigs(vdj, adata)

# ---- 5.8 Scirpy chain pairing -------------------------------------------------
adata_ir = ir.io.from_dandelion(vdj)
mdata = mu.MuData({"gex": adata, "airr": adata_ir})
mu.pp.intersect_obs(mdata)                       # cells with both GEX and BCR
print(f"Cells with GEX and BCR: {mdata.n_obs}")

ir.pp.index_chains(mdata)
ir.tl.chain_qc(mdata)

KEEP_PAIRING = ["single pair", "extra VJ", "extra VDJ", "two full chains"]
print(mdata.obs["airr:chain_pairing"].value_counts())
mu.pp.filter_obs(mdata, "airr:chain_pairing", lambda x: x.isin(KEEP_PAIRING))
mdata.update()
print(f"Cells after chain-pairing filter: {mdata.n_obs}")


# =============================================================================
# 6. Clonal expansion
# =============================================================================
# Clonotypes: junctional CDR3 nucleotide sequence of the primary heavy and light
# chains (both must match), same V and same J gene, >= 85% CDR3 similarity,
# fast-greedy partitioning, restricted within each donor.
SEQUENCE = "nt"
METRIC = "normalized_hamming"   # cutoff in % difference; 15 -> >= 85% similarity
CUTOFF = 15

ir.pp.ir_dist(mdata, metric=METRIC, sequence=SEQUENCE, cutoff=CUTOFF)
ir.tl.define_clonotype_clusters(
    mdata,
    sequence=SEQUENCE,
    metric=METRIC,
    receptor_arms="all",
    dual_ir="primary_only",
    same_v_gene=True,
    same_j_gene=True,
    within_group="gex:Sample_ID",
    partitions="fastgreedy",
    key_added="clone_id",
)
mdata.update()

# Clone size = number of cells in the clonotype
obs = mdata.obs.copy()
obs["clone_id"] = obs["airr:clone_id"].astype(str)
obs["clone_size"] = obs["airr:clone_id_size"].astype(int)
obs["Sample_ID"] = obs["gex:Sample_ID"].astype(str)
obs["Celltype_2"] = obs["gex:Celltype_2"].astype(str)
obs["severity"] = pd.Categorical(obs["gex:severity"].astype(str), SEVERITY_ORDER)
obs["DiseaseGroup"] = pd.Categorical(obs["gex:DiseaseGroup"].astype(str), GROUP_ORDER)

obs["clone_size_cat"] = pd.cut(obs["clone_size"], bins=[0, 1, 2, 5, 20, np.inf],
                               labels=["1", "2", "3-5", "6-20", ">20"])
obs["expanded"] = obs["clone_size"] > 1

# Clone table
clones = (obs.groupby(["Sample_ID", "clone_id"], observed=True)
             .agg(clone_size=("clone_size", "first"),
                  severity=("severity", "first"),
                  DiseaseGroup=("DiseaseGroup", "first"),
                  celltypes=("Celltype_2", lambda x: ";".join(sorted(set(x)))))
             .reset_index())
clones.to_csv(DIR_TAB / "clonotypes.csv", index=False)

# UMAP coloured by clone size
mdata["gex"].obs["clone_size_cat"] = obs["clone_size_cat"].reindex(mdata["gex"].obs_names)
sc.pl.embedding(mdata["gex"], basis="X_umap", color="clone_size_cat",
                palette="viridis", show=False)
plt.savefig(DIR_FIG / "umap_clone_size.pdf", bbox_inches="tight")
plt.close()


# =============================================================================
# 7. Isotype usage
# =============================================================================
# Isotype from the heavy-chain constant-region call; cells without a call excluded.
c_call = ir.get.airr(mdata, "c_call", "VDJ_1")
iso = (c_call.reindex(obs.index).astype(str)
       .str.extract(r"(IGH[MDE]|IGHG[1-4]|IGHA[12])", expand=False))
obs["isotype"] = pd.Categorical(iso, categories=ISOTYPES)
obs_iso = obs.dropna(subset=["isotype"])
print(f"Cells with an isotype call: {len(obs_iso)} / {len(obs)}")

# Per-donor proportion of each isotype within each population
iso_prop = (obs_iso.groupby(["Sample_ID", "severity", "DiseaseGroup",
                             "Celltype_2", "isotype"], observed=True)
                   .size().rename("n").reset_index())
iso_prop = (iso_prop.set_index(["Sample_ID", "severity", "DiseaseGroup",
                                "Celltype_2", "isotype"])["n"]
                    .unstack("isotype", fill_value=0)
                    .reindex(columns=ISOTYPES, fill_value=0)
                    .stack().rename("n").reset_index())
iso_prop["total"] = iso_prop.groupby(["Sample_ID", "Celltype_2"])["n"].transform("sum")
iso_prop = iso_prop[iso_prop["total"] > 0]
iso_prop["percent"] = 100 * iso_prop["n"] / iso_prop["total"]
iso_prop.to_csv(DIR_TAB / "isotype_proportions_per_donor.csv", index=False)

# Statistics: AD vs DF vs DHF (Kruskal-Wallis + Dunn) and AD vs SD (Mann-Whitney)
iso_stats, iso_dunn = compare_groups(iso_prop, "percent", ["Celltype_2", "isotype"])
iso_stats.to_csv(DIR_TAB / "isotype_stats.csv", index=False)
iso_dunn.to_csv(DIR_TAB / "isotype_dunn_posthoc.csv", index=False)

# Plot: ASC subsets, isotype % per donor by severity
asc_iso = iso_prop[iso_prop["Celltype_2"].isin(ASC_TYPES)]
g = sns.catplot(data=asc_iso, x="isotype", y="percent", hue="severity",
                col="Celltype_2", col_wrap=3, kind="box", hue_order=SEVERITY_ORDER,
                showfliers=False, height=3.5, aspect=1.4, sharey=False)
g.map_dataframe(sns.stripplot, x="isotype", y="percent", hue="severity",
                hue_order=SEVERITY_ORDER, dodge=True, color="black", size=2.5)
g.set_xticklabels(rotation=45)
g.set_axis_labels("", "% of cells (per donor)")
g.savefig(DIR_FIG / "isotype_ASC_by_severity.pdf")
plt.close("all")


# =============================================================================
# 8. Integration of BCR repertoire and transcriptional profiles
# =============================================================================

# ---- 8.1 Clonal expansion across populations --------------------------------
expansion = (obs.groupby(["Sample_ID", "severity", "DiseaseGroup", "Celltype_2"],
                         observed=True)
                .agg(n_cells=("expanded", "size"),
                     pct_expanded=("expanded", lambda x: 100 * x.mean()),
                     mean_clone_size=("clone_size", "mean"))
                .reset_index())
expansion.to_csv(DIR_TAB / "clonal_expansion_per_donor.csv", index=False)

exp_stats, exp_dunn = compare_groups(expansion, "pct_expanded", ["Celltype_2"])
exp_stats.to_csv(DIR_TAB / "clonal_expansion_stats.csv", index=False)
exp_dunn.to_csv(DIR_TAB / "clonal_expansion_dunn_posthoc.csv", index=False)

fig, ax = plt.subplots(figsize=(10, 4))
sns.boxplot(data=expansion, x="Celltype_2", y="pct_expanded", hue="DiseaseGroup",
            hue_order=GROUP_ORDER, showfliers=False, ax=ax)
sns.stripplot(data=expansion, x="Celltype_2", y="pct_expanded", hue="DiseaseGroup",
              hue_order=GROUP_ORDER, dodge=True, color="black", size=2.5,
              legend=False, ax=ax)
for i, ct in enumerate(ax.get_xticklabels()):
    p = exp_stats.set_index("Celltype_2")["p_mannwhitney_AD_vs_SD"].get(ct.get_text())
    ax.text(i, ax.get_ylim()[1] * 0.97, p_to_stars(p), ha="center", fontsize=7)
ax.set(xlabel="", ylabel="% cells in expanded clones (size > 1)")
ax.tick_params(axis="x", rotation=45)
fig.savefig(DIR_FIG / "clonal_expansion_by_population.pdf", bbox_inches="tight")
plt.close(fig)

# Clone-size distribution per population (stacked bar)
cs = pd.crosstab(obs["Celltype_2"], obs["clone_size_cat"], normalize="index") * 100
cs.plot(kind="bar", stacked=True, colormap="viridis", figsize=(9, 4))
plt.ylabel("% of cells")
plt.xlabel("")
plt.legend(title="Clone size", bbox_to_anchor=(1.01, 1), loc="upper left")
plt.savefig(DIR_FIG / "clone_size_distribution_by_population.pdf", bbox_inches="tight")
plt.close()

# ---- 8.2 Clonal relationships between populations ----------------------------
# Clones shared between two populations (within donor, by definition)
expanded_clones = obs[obs["expanded"]]
membership = pd.crosstab(expanded_clones["clone_id"], expanded_clones["Celltype_2"]) > 0
shared = membership.T.astype(int) @ membership.astype(int)
shared.to_csv(DIR_TAB / "clonal_sharing_between_populations.csv")

mask = np.triu(np.ones_like(shared, dtype=bool), k=1)
fig, ax = plt.subplots(figsize=(8, 7))
sns.heatmap(shared, mask=mask, annot=True, fmt="d", cmap="Reds", ax=ax,
            cbar_kws={"label": "Number of shared clones"})
ax.set(xlabel="", ylabel="")
fig.savefig(DIR_FIG / "clonal_sharing_heatmap.pdf", bbox_inches="tight")
plt.close(fig)

# ---- 8.3 Heavy-chain V gene usage per population -----------------------------
v_call = ir.get.airr(mdata, "v_call", "VDJ_1").reindex(obs.index).astype(str)
obs["IGHV"] = v_call.str.split(",").str[0].str.split("*").str[0]

v_usage = (pd.crosstab(obs["Celltype_2"], obs["IGHV"], normalize="index") * 100)
top_v = v_usage.mean().sort_values(ascending=False).head(30).index
v_usage.to_csv(DIR_TAB / "IGHV_usage_by_population.csv")

sns.clustermap(v_usage[top_v], cmap="viridis", col_cluster=True, row_cluster=True,
               figsize=(12, 6), cbar_kws={"label": "% of cells"})
plt.savefig(DIR_FIG / "IGHV_usage_heatmap.pdf", bbox_inches="tight")
plt.close("all")

# ---- 8.4 Isotype distribution across populations ------------------------------
iso_ct = pd.crosstab(obs_iso["Celltype_2"], obs_iso["isotype"], normalize="index") * 100
iso_ct = iso_ct.reindex(columns=ISOTYPES, fill_value=0)
iso_ct.plot(kind="bar", stacked=True, colormap="tab10", figsize=(9, 4))
plt.ylabel("% of cells")
plt.xlabel("")
plt.legend(title="Isotype", bbox_to_anchor=(1.01, 1), loc="upper left")
plt.savefig(DIR_FIG / "isotype_by_population.pdf", bbox_inches="tight")
plt.close()

for grp in GROUP_ORDER:
    sub = obs_iso[obs_iso["DiseaseGroup"] == grp]
    t = pd.crosstab(sub["Celltype_2"], sub["isotype"], normalize="index") * 100
    t.reindex(columns=ISOTYPES, fill_value=0).plot(
        kind="bar", stacked=True, colormap="tab10", figsize=(9, 4), title=grp)
    plt.ylabel("% of cells")
    plt.xlabel("")
    plt.legend(title="Isotype", bbox_to_anchor=(1.01, 1), loc="upper left")
    plt.savefig(DIR_FIG / f"isotype_by_population_{grp}.pdf", bbox_inches="tight")
    plt.close()

# ---- Save -------------------------------------------------------------------------
obs.to_csv(DIR_TAB / "cell_level_BCR_metadata.csv")
mdata.write(DIR_OUT / "Bcell_GEX_BCR.h5mu")
