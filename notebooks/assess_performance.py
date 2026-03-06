import marimo

__generated_with = "0.20.4"
app = marimo.App(width="medium")


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    # Assess performance of Salmon under varying amounts of non-uniformity

    Here, we use BEERS2 simulated RNA-Seq data with different amounts of bias, and hence different amounts of non-uniformity in the RNA-Seq coverage.
    The "pos_3prime_bias_high" configuration is what happens when only 3' bias is included in the data and so we use this as our reference / baseline without non-uniformity (apart from 3' bias).
    The "all_bias" configuration includes GC and hexamer sequence biases and so represents the more realistic scenario where some region have significantly lower read depth than others.
    """)
    return


@app.cell
def _():
    import marimo as mo
    import polars as pl
    import lets_plot as lp
    import scipy.stats

    lp.LetsPlot.setup_html()
    return lp, mo, pl, scipy


@app.cell
def _(pl):
    true_tpm = pl.read_parquet("data/beers.true_TPM.parquet") \
        .select(
            "TranscriptID",
            "GeneID",
            bias_mode = pl.col("run"),
            sample_id = pl.format("S{}", "sample"),
            true_TPM = pl.col("TPM"),
        )
    return (true_tpm,)


@app.cell
def _(pl):
    bias_modes = ["all_bias", "pos_3prime_bias_high"]
    sample_ids = [f"S{i}" for i in range(1,9)]
    _temp = []
    for bias_mode in bias_modes:
        for sample_id in sample_ids:
            quants = pl.read_csv(f"processed/{bias_mode}/samples/{sample_id}/quant.sf", separator="\t") \
                .with_columns(bias_mode = pl.lit(bias_mode), sample_id = pl.lit(sample_id))
            _temp.append(quants)
    quants = pl.concat(_temp) \
        .select(
            TranscriptID = pl.col("Name").str.split(".").list.get(0),
            bias_mode = pl.col("bias_mode"),
            sample_id = pl.col("sample_id"),
            est_TPM = pl.col("TPM"),
            est_NumReads = pl.col("NumReads"),
        )
    return (quants,)


@app.cell
def _(quants, true_tpm):
    data = quants.join(true_tpm, on=["TranscriptID", "bias_mode", "sample_id"])
    data
    return (data,)


@app.cell
def _(data, lp):
    (lp.ggplot(data.sample(fraction=0.01), lp.aes(x="true_TPM", y="est_TPM", color="bias_mode")) 
     + lp.geom_density2d()
     #+ lp.geom_point() 
     + lp.scale_x_log10()
     + lp.scale_y_log10()
     + lp.facet_grid(y = "bias_mode", x = "sample_id")
    )
    return


@app.cell
def _(data, pl):
    gene_expr = data.group_by(["GeneID", "sample_id"]).agg(true_TPM = pl.col("true_TPM").sum(), est_TPM = pl.col("est_TPM").sum())
    gene_expr
    #low_expr_genes
    return (gene_expr,)


@app.cell
def _(data, pl):
    num_isoforms = data.group_by(["GeneID"]).agg(num_isos = pl.col("TranscriptID").n_unique())
    single_isoform_genes = num_isoforms.filter(num_isos = 1)['GeneID'].to_list()
    print(f"Identified {len(single_isoform_genes)} single isoform genes")
    return (single_isoform_genes,)


@app.cell
def _(gene_expr, pl):
    low_expr_genes = gene_expr.group_by("GeneID").agg(true_TPM = pl.col("true_TPM").mean()).filter(pl.col("true_TPM")< 1.0)['GeneID'].to_list()
    print(f"Filtering out {len(low_expr_genes)} low-expressed genes")
    return (low_expr_genes,)


@app.cell
def _(data, low_expr_genes, pl, single_isoform_genes):
    # Compute performance metrics
    uniformity = pl.Enum(["uniform", "nonuniform"])
    perf = (data \
     .filter(~pl.col("GeneID").is_in(low_expr_genes))
     .filter(~pl.col("GeneID").is_in(single_isoform_genes))
     .group_by(["bias_mode", "sample_id"]) \
     .agg(
         MARD = ((pl.col("true_TPM") - pl.col("est_TPM")) / (pl.col("true_TPM") + pl.col("est_TPM"))).abs().median(),
         corr = pl.corr(pl.col("est_TPM"), pl.col("true_TPM"), method="spearman"),
     ).with_columns(
         type = pl.col("bias_mode").replace({"all_bias": "nonuniform", "pos_3prime_bias_high": "uniform"}).cast(uniformity)
     )
           )
    perf
    return (perf,)


@app.cell
def _(lp, perf):
    plt = (lp.ggplot(perf, lp.aes(x="bias_mode", y="corr", group="sample_id")) 
        + lp.geom_line()
        + lp.ylim(0,None))
    lp.ggsave(plt, filename="results/uniform_vs_nonuniform.corr.svg")
    plt
    return


@app.cell
def _(lp, perf):
    plt2 = (lp.ggplot(perf, lp.aes(x="type", y="MARD", group="sample_id")) 
        + lp.geom_line() +
        lp.ylim(0, None)
       + lp.xlab('')
       + lp.ylab("MARD (Median Absolute Relative Deviance)"))
    lp.ggsave(plt2, filename="uniform_vs_nonuniform.MARD.svg", path="results/")
    plt2
    return


@app.cell
def _(perf, scipy):
    a = perf.filter(type = "uniform").sort("sample_id")['MARD'].to_numpy()
    b = perf.filter(type = "nonuniform").sort("sample_id")['MARD'].to_numpy()
    test_pvalue = scipy.stats.ttest_rel(
        a,
        b,
    ).pvalue
    print(f"T-test for difference between uniform and non-uniform: {test_pvalue:0.5e}")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Check total read counts
    """)
    return


@app.cell
def _(data, lp, pl):
    (lp.ggplot(data.group_by("bias_mode", "sample_id").agg(NumReads = pl.col("est_NumReads").sum()), lp.aes(x="bias_mode", y="NumReads", group="sample_id")) +lp.geom_point() + lp.geom_line())
    return


if __name__ == "__main__":
    app.run()
