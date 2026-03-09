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


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Preliminaries
    """)
    return


@app.cell
def _():
    import marimo as mo
    import polars as pl
    import lets_plot as lp
    import scipy.stats
    import sqlite3
    GTF_SQLITE = "/project/itmatlab/for_tom/sra_transcripts/data/Mus_musculus.GRCm38.102.gtf.sqlite"
    DUPLICATE_TX_FILE = "/project/itmatlab/index/SALMON-1.9.0_indexes/GRCm38.ensemblv102/salmon_index/duplicate_clusters.tsv"

    lp.LetsPlot.setup_html()
    return DUPLICATE_TX_FILE, GTF_SQLITE, lp, mo, pl, scipy, sqlite3


@app.cell
def _():
    # Small value to add to MADR denominator to make it more stable
    EPSILON = 1e-3
    return (EPSILON,)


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
def _(GTF_SQLITE, pl, sqlite3):
    # Load annotations
    with sqlite3.connect(GTF_SQLITE) as conn:
        tx_df = pl.read_database("SELECT tx_id, gene_id FROM tx", conn)
    return (tx_df,)


@app.cell
def _(DUPLICATE_TX_FILE, pl, true_tpm):
    # Load transcripts that Salmon merged due to identical sequence
    # merge together BEERS true quants if Salmon merged them
    merged_tx = pl.read_csv(DUPLICATE_TX_FILE, separator="\t") \
        .select(
            RetainedRef = pl.col("RetainedRef").str.split(".").list.get(0),
            DuplicateRef = pl.col("DuplicateRef").str.split(".").list.get(0),
        )
    _dups = true_tpm.join(merged_tx, left_on=["TranscriptID"], right_on=["DuplicateRef"], how="inner")
    #merged_quants = quants
    merged_true_tpm = true_tpm.join(
            _dups.drop("TranscriptID"),
            left_on=["sample_id", "TranscriptID", "GeneID", "bias_mode"],
            right_on=["sample_id", "RetainedRef", "GeneID", "bias_mode"],
            how="full",
            coalesce=True,
        ) \
        .fill_null(0) \
        .with_columns(true_TPM  = pl.col("true_TPM") + pl.col("true_TPM_right")) \
        .drop("true_TPM_right") \
        .group_by(["GeneID", "TranscriptID", "bias_mode", "sample_id"])\
        .agg(pl.col("true_TPM").sum()) \
        .filter(~pl.col("TranscriptID").is_in(merged_tx['DuplicateRef'].unique().to_list()))
    return merged_true_tpm, merged_tx


@app.cell
def _(merged_true_tpm, pl, quants, tx_df):
    data = (
        quants
            .join(tx_df.select(TranscriptID = "tx_id", GeneID = "gene_id"), on="TranscriptID", how="full", coalesce=True)
            .join(merged_true_tpm .filter(pl.col("bias_mode").is_in(["all_bias", "pos_3prime_bias_high"])), on=["GeneID", "TranscriptID", "bias_mode", "sample_id"], how="full", coalesce=True)
            .fill_null(0)
    )
    data.filter(sample_id = "S1")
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
    gene_expr = data.group_by(["GeneID", "sample_id", "bias_mode"]).agg(true_TPM = pl.col("true_TPM").sum(), est_TPM = pl.col("est_TPM").sum()).group_by([""])
    gene_expr
    #low_expr_genes
    return (gene_expr,)


@app.cell
def _(data, pl):
    num_isoforms = data.group_by(["GeneID"]).agg(num_isos = pl.col("TranscriptID").n_unique())
    single_isoform_genes = num_isoforms.filter(pl.col("num_isos") <= 1)['GeneID'].to_list()
    print(f"Identified {len(single_isoform_genes)} single isoform genes")
    return (single_isoform_genes,)


@app.cell
def _(gene_expr, pl):
    low_expr_genes = gene_expr.group_by("GeneID").agg(true_TPM = pl.col("true_TPM").mean()).filter(pl.col("true_TPM")< 1.0)['GeneID'].to_list()
    print(f"Filtering out {len(low_expr_genes)} low-expressed genes")
    return (low_expr_genes,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Performance (TPM)
    """)
    return


@app.cell
def _(EPSILON, data, low_expr_genes, pl, single_isoform_genes):
    # Compute performance metrics
    uniformity = pl.Enum(["uniform", "nonuniform"])
    perf = (data \
     .filter(~pl.col("GeneID").is_in(low_expr_genes))
     .filter(~pl.col("GeneID").is_in(single_isoform_genes))
     .with_columns(
         est_TPM = pl.col("est_TPM") / pl.col("est_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
          true_TPM = pl.col("true_TPM") / pl.col("true_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
     )
     .group_by(["bias_mode", "sample_id"]) \
     .agg(
         MARD = ((pl.col("true_TPM") - pl.col("est_TPM")) / (EPSILON + pl.col("true_TPM") + pl.col("est_TPM"))).abs().median(),
         corr = pl.corr(pl.col("est_TPM"), pl.col("true_TPM"), method="spearman"),
     ).with_columns(
         type = pl.col("bias_mode").replace({"all_bias": "nonuniform", "pos_3prime_bias_high": "uniform"}).cast(uniformity)
     )
     .drop_nans()
    )
    perf
    return perf, uniformity


@app.cell
def _(lp, perf):
    plt = (lp.ggplot(perf, lp.aes(x="type", y="corr", group="sample_id")) 
        + lp.geom_line()
          + lp.xlab('')
        + lp.ylim(0,None)
       + lp.ylab("Correlation (Spearman)"))

    lp.ggsave(plt, filename="results/uniform_vs_nonuniform.corr.svg")
    plt
    plt2 = (lp.ggplot(perf, lp.aes(x="type", y="MARD", group="sample_id")) 
        + lp.geom_line() +
        lp.ylim(0, None)
       + lp.xlab('')
       + lp.ylab("MARD (Median Absolute Relative Deviance)"))
    lp.ggsave(plt2, filename="uniform_vs_nonuniform.MARD.svg", path="results/")
    lp.gggrid([plt2, plt]) + lp.ggtitle("Transcript TPM performance")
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


@app.cell
def _(data, low_expr_genes, lp, pl, single_isoform_genes):
    lp.ggplot(
        data.filter(sample_id="S2")
         .filter(~pl.col("GeneID").is_in(low_expr_genes))
         .filter(~pl.col("GeneID").is_in(single_isoform_genes))
         .with_columns(
             est_TPM = pl.col("est_TPM") / pl.col("est_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
              true_TPM = pl.col("true_TPM") / pl.col("true_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
         )
            #.filter(pl.col("true_TPM") > 1)
            .with_columns(ARD = (pl.col("est_TPM") - pl.col("true_TPM")).abs() / (pl.col("est_TPM") + pl.col("true_TPM"))),
        lp.aes(x="ARD", fill="bias_mode")) + lp.geom_density(alpha=0.3)
    return


@app.cell
def _(data, lp):
    _d = data.filter(sample_id = "S1", bias_mode="all_bias").sample(fraction=0.05)
    lp.ggplot(_d, lp.aes(x="true_TPM", y="est_TPM")) + lp.geom_point() + lp.geom_abline(intercept=0, slope=1) + lp.scale_x_log10() + lp.scale_y_log10()
    #_d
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


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Gene-level quants
    """)
    return


@app.cell
def _(data, pl):
    gene_data = (data
        .group_by(["GeneID", "sample_id", "bias_mode"])
        .agg(
            est_TPM = pl.col("est_TPM").sum(),
            est_NumReads = pl.col("est_NumReads").sum(),
            true_TPM = pl.col("true_TPM").sum(),
        )
    )
    gene_data.filter(sample_id = "S1")
    return (gene_data,)


@app.cell
def _(EPSILON, gene_data, pl, single_isoform_genes, uniformity):
    # Compute performance metrics
    gene_perf = (gene_data \
     #.filter(~pl.col("GeneID").is_in(low_expr_genes))
     .filter(~pl.col("GeneID").is_in(single_isoform_genes))
     .with_columns(
         est_TPM = pl.col("est_TPM") / pl.col("est_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
          true_TPM = pl.col("true_TPM") / pl.col("true_TPM").sum().over(["bias_mode", "sample_id"]) * 1e6,
     )
     .group_by(["bias_mode", "sample_id"]) \
     .agg(
         MARD = ((pl.col("true_TPM") - pl.col("est_TPM")) / (EPSILON + pl.col("true_TPM") + pl.col("est_TPM"))).abs().median(),
         corr = pl.corr(pl.col("est_TPM"), pl.col("true_TPM"), method="spearman"),
     ).with_columns(
         type = pl.col("bias_mode").replace({"all_bias": "nonuniform", "pos_3prime_bias_high": "uniform"}).cast(uniformity)
     )
    )
    gene_perf
    return (gene_perf,)


@app.cell
def _(gene_perf, lp):
    _plt = (lp.ggplot(gene_perf, lp.aes(x="type", y="MARD", group="sample_id")) 
        + lp.geom_line() +
        lp.ylim(0, None)
       + lp.xlab('')
       + lp.ylab("MARD (Median Absolute Relative Deviance)")
    )
    _plt2 = (lp.ggplot(gene_perf, lp.aes(x="type", y="corr", group="sample_id")) 
        + lp.geom_line() +
        lp.ylim(0, None)
       + lp.xlab('')
       + lp.ylab("Correlation (Spearman)")
    )
    #lp.ggsave(plt, filename="uniform_vs_nonuniform.MARD.svg", path="results/")
    lp.gggrid([_plt, _plt2]) + lp.ggtitle("Gene TPM performance")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Check what coverage looks like
    """)
    return


@app.cell
def _(pl):
    def _():
        sample = "S1"
        temp = []
        for bias_mode in ["all_bias", "pos_3prime_bias_high"]:
            aligned_cov = pl.read_csv(f"processed/{bias_mode}/samples/{sample}/transcript_coverage.txt.gz", separator="\t")\
                .with_columns(type = pl.lit("aligned"))
            beers_cov = pl.read_csv(f"processed/{bias_mode}/samples/{sample}/transcript_coverage.beers_output.txt.gz", separator="\t")\
                .with_columns(type = pl.lit("true"))
            temp.append(pl.concat([aligned_cov, beers_cov]) \
                .with_columns(
                    cov = (pl.col("start_cov").cum_sum() - pl.col("end_cov").cum_sum()).over(["gene", "sample", "type"]),
                    bias_mode = pl.lit(bias_mode),
                    sample_id = pl.lit(sample),
                ).with_columns(
                    cov_norm = pl.col("cov"),# / pl.col("cov").filter(type="true").max().over(["gene", "sample"])
                )
           )
        return pl.concat(temp)
    cov = _()
    cov
    return (cov,)


@app.cell
def _(cov, lp, pl):
    chosen_genes = ["ENSMUST00000026985", "ENSMUST00000050918", "ENSMUST00000082392"]
    (lp.ggplot(
        cov.filter(pl.col("gene").is_in(chosen_genes)).with_columns(pos = pl.col('pos')/1000),
        lp.aes(x="pos", y="cov_norm", color="type")
        ) +
     lp.facet_wrap(["bias_mode", "gene"], ncol=3, scales="free") +
     lp.geom_line() +
        lp.scale_color_manual(values=["black", 'blue'], breaks=["true", "aligned"]) +
        lp.labs(
            x = "Position (kb)",
            y = "Normalized read depth",
        )
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Check read counts
    """)
    return


@app.cell
def _(merged_tx, pl):
    true_counts = pl.read_parquet("data/beers.true_read_counts.parquet") \
        .select(
            "TranscriptID",
            "GeneID",
            bias_mode = pl.col("run"),
            sample_id = pl.format("S{}", "sample"),
            true_counts = pl.col("read_count"),
        )
    _dups = true_counts.join(merged_tx, left_on=["TranscriptID"], right_on=["DuplicateRef"], how="inner")
    #merged_quants = quants
    merged_true_counts = true_counts.join(_dups.drop("TranscriptID"), left_on=["sample_id", "TranscriptID", "GeneID", "bias_mode"], right_on=["sample_id", "RetainedRef", "GeneID", "bias_mode"], how="full", coalesce=True) \
        .fill_null(0) \
        .with_columns(true_counts  = pl.col("true_counts") + pl.col("true_counts_right")) \
        .drop("true_counts_right")
    return (merged_true_counts,)


@app.cell
def _(merged_true_counts, pl, quants, tx_df):
    count_data = (
        quants
            .join(tx_df.select(TranscriptID = "tx_id", GeneID = "gene_id"), on="TranscriptID", how="full", coalesce=True)
            .join(merged_true_counts .filter(pl.col("bias_mode").is_in(["all_bias", "pos_3prime_bias_high"])), on=["GeneID", "TranscriptID", "bias_mode", "sample_id"], how="full", coalesce=True)
            .fill_null(0)
    )
    count_data.filter(sample_id = "S1")
    return (count_data,)


@app.cell
def _(
    EPSILON,
    count_data,
    low_expr_genes,
    pl,
    single_isoform_genes,
    uniformity,
):
    # Compute performance metrics
    count_perf = (count_data \
     .filter(~pl.col("GeneID").is_in(low_expr_genes))
     .filter(~pl.col("GeneID").is_in(single_isoform_genes))
     .with_columns(
         est_NumReads = pl.col("est_NumReads") / pl.col("est_NumReads").sum().over(["bias_mode", "sample_id"]) * 1e6,
          true_counts = pl.col("true_counts") / pl.col("true_counts").sum().over(["bias_mode", "sample_id"]) * 1e6,
     )
     .group_by(["bias_mode", "sample_id"]) \
     .agg(
         MARD = ((pl.col("true_counts") - pl.col("est_NumReads")) / (EPSILON + pl.col("true_counts") + pl.col("est_NumReads"))).abs().median(),
         corr = pl.corr(pl.col("est_NumReads"), pl.col("true_counts"), method="spearman"),
     ).with_columns(
         type = pl.col("bias_mode").replace({"all_bias": "nonuniform", "pos_3prime_bias_high": "uniform"}).cast(uniformity)
     )
     .drop_nans()
    )
    count_perf
    return (count_perf,)


@app.cell
def _(count_perf, lp):
    def _():
        plt = (lp.ggplot(count_perf, lp.aes(x="type", y="corr", group="sample_id")) 
            + lp.geom_line()
              + lp.xlab('')
            + lp.ylim(0,None)
            + lp.ylab("Correlation (Spearman)"))

        #lp.ggsave(plt, filename="results/uniform_vs_nonuniform.corr.svg")
        plt
        plt2 = (lp.ggplot(count_perf, lp.aes(x="type", y="MARD", group="sample_id")) 
            + lp.geom_line() +
            lp.ylim(0, None)
           + lp.xlab('')
           + lp.ylab("MARD (Median Absolute Relative Deviance)"))
        #lp.ggsave(plt2, filename="uniform_vs_nonuniform.MARD.svg", path="results/")
        return lp.gggrid([plt2, plt]) + lp.ggtitle("Transcript read count performance")
    _()
    return


if __name__ == "__main__":
    app.run()
