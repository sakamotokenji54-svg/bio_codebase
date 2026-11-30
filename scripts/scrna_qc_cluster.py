#!/usr/bin/env python3
"""
Single-cell RNA-seq QC and clustering with Scanpy.

Takes a 10x filtered matrix (folder or .h5), filters cells and genes,
normalizes, finds clusters, and writes marker genes plus UMAP plots.

    python scrna_qc_cluster.py filtered_feature_bc_matrix/ -o scrna_out
    python scrna_qc_cluster.py sample.h5 -o scrna_out --resolution 0.8
"""

import argparse
from pathlib import Path

import scanpy as sc


def load(path):
    p = Path(path)
    if p.suffix == ".h5":
        return sc.read_10x_h5(p)
    if p.suffix == ".h5ad":
        return sc.read_h5ad(p)
    return sc.read_10x_mtx(p, var_names="gene_symbols", cache=False)


def add_qc_metrics(adata):
    adata.var_names_make_unique()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    return adata


def qc_filter(adata, min_genes, max_genes, max_mt):
    n0 = adata.n_obs
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=3)
    adata = adata[(adata.obs.n_genes_by_counts < max_genes) & (adata.obs.pct_counts_mt < max_mt)].copy()
    print(f"cells kept: {adata.n_obs} / {n0}")
    return adata


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="10x matrix folder, .h5 or .h5ad")
    ap.add_argument("-o", "--outdir", default="scrna_out")
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--max-genes", type=int, default=6000)
    ap.add_argument("--max-mt", type=float, default=15.0, help="max %% mitochondrial counts")
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--resolution", type=float, default=0.5)
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    sc.settings.figdir = out
    sc.settings.set_figure_params(dpi=120, frameon=False)

    adata = add_qc_metrics(load(args.input))
    sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
                 jitter=0.3, multi_panel=True, show=False, save="_qc_before.png")

    adata = qc_filter(adata, args.min_genes, args.max_genes, args.max_mt)

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_hvg, flavor="seurat_v3", layer="counts")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="cluster")

    sc.pl.umap(adata, color=["cluster", "total_counts", "pct_counts_mt"], show=False, save="_clusters.png")

    sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon", use_raw=True)
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers[markers.pvals_adj < 0.05].to_csv(out / "cluster_markers.csv", index=False)
    sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, show=False, save="_markers.png")

    adata.write_h5ad(out / "processed.h5ad")
    print(f"{adata.obs.cluster.nunique()} clusters, results in {out}/")


if __name__ == "__main__":
    main()
