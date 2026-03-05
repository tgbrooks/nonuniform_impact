import sqlite3
import pathlib
import polars as pl

N_GENES = 100  # take this many high-expressed genes

# Load transcript info
with sqlite3.connect(snakemake.input.ensdb) as conn:
    gene = pl.read_database("select * from gene", conn)
    tx = pl.read_database("select * from tx", conn)
    tx2exon = pl.read_database("select * from tx2exon", conn)
    exon = pl.read_database("select * from exon", conn)

single_isoform = (
    tx.group_by("gene_id")
    .agg(pl.col("tx_id").count())
    .filter(pl.col("tx_id") == 1)
    .select("gene_id")
    .join(tx.select("gene_id", "tx_id"), on="gene_id")
    .join(gene, on="gene_id")
    .filter(pl.col("gene_biotype").is_in(["protein_coding", "lincRNA"]))
)

# Load gene-level quants
quant_files = snakemake.input.quants
temp = []
for quant_file in quant_files:
    temp.append(
        pl.read_csv(
            quant_file,
            separator="\t",
            has_header=False,
            new_columns=["gene_id", "unstranded", "forward", "reverse"],
        ).with_columns(
            id=pl.lit(pathlib.Path(quant_file).parent.parent.name),
        )
    )
all_quants = pl.concat(temp)
quants = all_quants.group_by("gene_id").agg(unstranded=pl.col("unstranded").mean())

# Compute transcript lengths
# and filter
tx_lengths = (
    single_isoform.join(
        tx2exon,
        on="tx_id",
    )
    .join(
        exon,
        on="exon_id",
    )
    .group_by(["gene_id", "tx_id"])
    .agg(
        tx_length=(pl.col("exon_seq_end") - pl.col("exon_seq_start") + 1).sum(),
    )
    .filter(
        (pl.col("tx_length") > 300),
    )
)

selected_isoforms = tx_lengths.join(single_isoform, on="tx_id")

high_expr = (
    selected_isoforms.join(
        quants,
        on="gene_id",
    )
    .sort(pl.col("unstranded") / pl.col("tx_length"), descending=True)
    .head(N_GENES)
)

high_expr.select(
    "gene_id",
    pl.col("tx_id").alias("transcript_id"),
    "gene_name",
    pl.col("tx_length").alias("transcript_length"),
).write_csv(
    snakemake.output.outfile,
    separator="\t",
)
