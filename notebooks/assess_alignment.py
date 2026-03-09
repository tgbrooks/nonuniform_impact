import marimo

__generated_with = "0.20.4"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import lets_plot as lp
    import polars as pl

    return lp, mo, pl


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Assess alignment
    Here we assess how much non-uniformity arises from alignment by looking at 'ideal' simulated data.
    """)
    return


@app.cell
def _():
    bias_mode = "all_bias"
    return (bias_mode,)


@app.cell
def _(bias_mode, pl):
    samples = [str(i) for i in range(1,9)]
    def _():
        _temp = []
        for sample in samples:
            true = pl.read_csv(f"processed/{bias_mode}/samples/S{sample}/global_valley_score.beers_output.txt", separator="\t")
            aligned = pl.read_csv(f"processed/{bias_mode}/samples/S{sample}/global_valley_score.txt", separator="\t")

            _temp.append(true.with_columns(type=pl.lit("true")))
            _temp.append(aligned.with_columns(type=pl.lit("aligned")))
        return pl.concat(_temp)
    data = _()
    return (data,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Global valley scores
    """)
    return


@app.cell
def _(data, lp):
    (lp.ggplot(data, lp.aes(x="type", y = "global_valley_score", group="sample")) +
         lp.geom_point(color="blue", size=5) +
         lp.geom_line() +
         lp.ylim(0) + lp.ggsize(width=300, height=500))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Investigate what the coverage looks like
    """)
    return


@app.cell
def _(bias_mode, pl):
    sample = "S1"
    aligned_cov = pl.read_csv(f"processed/{bias_mode}/samples/{sample}/transcript_coverage.txt.gz", separator="\t")\
        .with_columns(type = pl.lit("aligned"))
    beers_cov = pl.read_csv(f"processed/{bias_mode}/samples/{sample}/transcript_coverage.beers_output.txt.gz", separator="\t")\
        .with_columns(type = pl.lit("true"))
    cov = pl.concat([aligned_cov, beers_cov]) \
        .with_columns(
            cov = (pl.col("start_cov").cum_sum() - pl.col("end_cov").cum_sum()).over(["gene", "sample", "type"]),
        ).with_columns(
            cov_norm = pl.col("cov") / pl.col("cov").filter(type="true").max().over(["gene", "sample"])
        )
    cov
    return (cov,)


@app.cell
def _(cov, mo):
    genes = sorted(cov['gene'].unique())
    dropdown = mo.ui.dropdown(genes,value=genes[0],searchable=True )
    dropdown
    # Interesting ones to view:
    # ENSMUST00000026985
    # ENSMUST00000050918 - many dropouts
    # ENSMUST00000082392 - edge effects / polyA tail
    return (dropdown,)


@app.cell
def _(dropdown):
    dropdown.value
    return


@app.cell
def _(cov, dropdown, lp, pl):
    (lp.ggplot(cov.filter(gene = dropdown.value).with_columns(pos = pl.col('pos')/1000), lp.aes(x="pos", y="cov_norm", color="type")) +
     lp.geom_line() +
        lp.scale_color_manual(values=["black", 'blue'], breaks=["true", "aligned"]) +
        lp.labs(
            x = "Position (kb)",
            y = "Normalized read depth",
        )
    )
    return


@app.cell
def _(cov, lp, pl):
    chosen_genes = ["ENSMUST00000026985", "ENSMUST00000050918", "ENSMUST00000082392"]
    (lp.ggplot(
        cov.filter(pl.col("gene").is_in(chosen_genes)).with_columns(pos = pl.col('pos')/1000),
        lp.aes(x="pos", y="cov_norm", color="type")
        ) +
     lp.facet_grid("gene", scales="free_x") +
     lp.geom_line() +
        lp.scale_color_manual(values=["black", 'blue'], breaks=["true", "aligned"]) +
        lp.labs(
            x = "Position (kb)",
            y = "Normalized read depth",
        )
    )
    return


if __name__ == "__main__":
    app.run()
