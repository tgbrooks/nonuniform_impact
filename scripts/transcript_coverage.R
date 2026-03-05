library(BSgenome)
library(ensembldb)
library(GenomicRanges)
library(GenomeInfoDb)
library(GenomicAlignments)
library(Rsamtools)
library(tibble)
library(readr)
library(dplyr)

#ensembldb_sqlite <- "/project/itmatlab/for_tom/sra_transcripts/data/Mus_musculus.GRCm38.102.gtf.sqlite"
#bam.file <- "processed/unbiased/samples/S5/beers_output.repaired.Aligned.sortedByCoord.out.bam"
#selected_transcripts_file <- "data/high_expressed_single_isoform_genes.txt"
#outfile <- "temp.txt"
#sample_id <- "SRR30045170"
#paired <- TRUE
#strandedness <- "forward"
#MIN_READ_COUNT <- 20

ensembldb_sqlite <- snakemake@input$ensdb
bam.file <- snakemake@input$bam
selected_transcripts_file <- snakemake@input$transcripts
outfile <- snakemake@output$cov
sample_id <- snakemake@wildcards$sample_id
paired <- snakemake@params$paired
strandedness <- snakemake@params$strandedness
MIN_READ_COUNT <- snakemake@params$min_total_cov


txdb <- EnsDb(ensembldb_sqlite)
txdf <- transcripts(txdb, return.type="DataFrame")
tab <- table(txdf$gene_id)

selected.genes.and.transcripts <- read.csv(selected_transcripts_file, sep="\t")
selected.txs = selected.genes.and.transcripts$transcript_id

ebt0 <- exonsBy(txdb, by="tx")

ebt0 <- keepSeqlevels(ebt0, standardChromosomes(ebt0), pruning.mode="coarse")

ebt.fit <- ebt0[selected.txs]
# Adapted from mikelove/alpine
startLeft <- function(x) {
    if (inherits(x, "GAlignmentPairs")) {
        first.plus <- as.logical(strand(GenomicAlignments::first(x)) == "+")
        ifelse(first.plus, start(GenomicAlignments::first(x)), start(GenomicAlignments::last(x)))
    } else {
        start(x)
    }
}
startRight <- function(x) {
    if (inherits(x, "GAlignmentPairs")) {
        first.plus <- as.logical(strand(GenomicAlignments::first(x)) == "+")
        ifelse(first.plus, end(GenomicAlignments::first(x)), end(GenomicAlignments::last(x)))
    } else {
        end(x)
    }
}
endLeft <- function(x) {
    if (inherits(x, "GAlignmentPairs")) {
        first.plus <- as.logical(strand(GenomicAlignments::first(x)) == "+")
        ifelse(first.plus, start(GenomicAlignments::last(x)), start(GenomicAlignments::first(x)))
    } else {
        start(x)
    }
}
endRight <- function(x) {
    if (inherits(x, "GAlignmentPairs")) {
        first.plus <- as.logical(strand(GenomicAlignments::first(x)) == "+")
        ifelse(first.plus, end(GenomicAlignments::last(x)), end(GenomicAlignments::first(x)))
    } else {
        end(x)
    }
}
mapTxToGenome <- function(exons) {
    strand <- as.character(strand(exons)[1])
    stopifnot(all(exons$exon_rank == seq_along(exons)))

    # Hack to replicate `rev` from old S4Vectors:::fancy_mseq
    if(strand == "-"){
        froms <- start(exons) + width(exons) - 1L
        bys <- -1L

    }else{
        froms <- start(exons)
        bys <- 1L

    }

    bases <- sequence(width(exons), from = froms,
                      by = bys)

    data.frame(tx=seq_along(bases),
               genome=bases,
               exon_rank=rep(exons$exon_rank, width(exons)))
}
genomeToTx <- function(genome, map) map$tx[match(genome, map$genome)]
txToGenome <- function(tx, map) map$genome[match(tx, map$tx)]
txToExon <- function(tx, map) map$exon_rank[match(tx, map$tx)]
gaToReadsOnTx <- function(ga, grl, fco=NULL, connect_reads=TRUE) {
    reads <- list()
    for (i in seq_along(grl)) {
        exons <- grl[[i]]
        strand <- as.character(strand(exons)[1])
        read.idx <- if (is.null(fco)) {
            seq_along(ga)
        } else {
            queryHits(fco)[subjectHits(fco) == i]
        }
        map <- mapTxToGenome(exons)
        if (connect_reads) {
            # depending on strand of gene:
            # start of left will be the first coordinate on the transcript (+ gene)
            # or start of left will be the last coordinate on the transcript (- gene)
            if (strand %in% c("+", "*")) {
                start <- genomeToTx(startLeft(ga[read.idx]), map)
                end <- genomeToTx(endRight(ga[read.idx]), map)
            } else if (strand == "-") {
                start <- genomeToTx(endRight(ga[read.idx]), map)
                end <- genomeToTx(startLeft(ga[read.idx]), map)
            } else {
            }
            valid <- start < end & !is.na(start) & !is.na(end)
            reads[[length(reads)+1]] <- IRanges(start[valid], end[valid])
        } else {
            # depending on strand of gene:
            # start of left will be the first coordinate on the transcript (+ gene)
            # or start of left will be the last coordinate on the transcript (- gene)
            if (strand %in% c("+", "*")) {
                start1 <- genomeToTx(startLeft(ga[read.idx]), map)
                end1 <- genomeToTx(startRight(ga[read.idx]), map)
                start2 <- genomeToTx(endLeft(ga[read.idx]), map)
                end2 <- genomeToTx(endRight(ga[read.idx]), map)
            } else if (strand == "-") {
                start1 <- genomeToTx(endRight(ga[read.idx]), map)
                end1 <- genomeToTx(endLeft(ga[read.idx]), map)
                start2 <- genomeToTx(startRight(ga[read.idx]), map)
                end2 <- genomeToTx(startLeft(ga[read.idx]), map)
            }
            # Add first (5' most) read
            valid <- start1 < end1 & !is.na(start1) & !is.na(end1)
            reads1 <- IRanges(start1[valid], end1[valid])
            # Add second (3' most) read if not completely redundant
            newstart2 <- pmax(start2, end1+1) # Remove overlap with first read
            valid <- newstart2 < end2 & !is.na(newstart2) & !is.na(end2)
            reads2 <- IRanges(newstart2[valid], end2[valid])
            reads[[i]] <- c(reads1, reads2)
        }
    }
    names(reads) <- names(grl)
    reads
}

getCoverage <- function(gene, bam.file, nonunique=FALSE, connect_reads=TRUE, paired=TRUE, strandedness="unstranded") {
    #stopifnot(is(gene, "GRanges"))

    generange <- range(gene)
    strand(generange) <- "*" # not necessary

    if (nonunique) {
        param <- ScanBamParam(which=generange, what=c("flag","mrnm","mpos"), flag=scanBamFlag())
    } else {
        param <- ScanBamParam(which=generange, what=c("flag","mrnm","mpos"), flag=scanBamFlag(isSecondaryAlignment=FALSE))
    }

    if (strandedness == "forward") {
        strand_mode = 1
    } else if (strandedness == "reverse") {
        strand_mode = 2
    } else {
        strand_mode = 0
        strand(gene) <- "*" # Necessary for findCompatibleOverlaps to function with unstranded reads
    }

    ga <- readGAlignments(bam.file, use.names=TRUE, param=param)
    if (paired) {
        ga <- makeGAlignmentPairs(ga, strandMode=strand_mode)
    } else {
        if (strandedness == "reverse") {
            # Invert the case
            strand(ga) <- case_when(
                decode(strand(ga)) == "+" ~ "-",
                decode(strand(ga)) == "-" ~ "+",
                decode(strand(ga)) == "*" ~ "*",
            )
        } else if(strandedness == "unstranded") {
            strand(ga) <- "*"
        }
    }

    ## CHECK FOR BROKEN READS:
    ## only occurs in beers output not normal SAM files
    bad_reads <- (start(GenomicAlignments::first(ga)) > end(GenomicAlignments::last(ga))) | (start(GenomicAlignments::last(ga)) > end(GenomicAlignments::last(ga)))
    ga <- ga[!bad_reads]

    # Check strandedness
    gene_strand <- decode(strand(gene))[[1]] # use strand of first exon - all should be the same
    strand_compatible <- gene_strand == strand(ga)
    ga <- ga[strand_compatible]

    ga <- GenomeInfoDb::keepSeqlevels(ga, as.character(seqnames(gene)[1]))
    fco <- GenomicAlignments::findCompatibleOverlaps(ga, GRangesList(gene))
    reads <- gaToReadsOnTx(ga, GRangesList(gene), fco, connect_reads)[[1]]

    l <- sum(width(gene))

    starts <- start(reads)
    start_cov <- IRanges(starts, starts) |> coverage(width=l)

    ends <- end(reads)
    end_cov <- IRanges(ends, ends) |> coverage(width=l)

    list(start_cov = start_cov, end_cov = end_cov)
}


res <- list()
template <- tibble(sample = "x", gene = "x", pos=1, start_cov=1, end_cov=1, start_cov_nonunique=1, end_cov_nonunique=1, .rows=0)
res[[1]] <- template # To get the row names even in case no genes are used
for (gene_name in names(ebt.fit)) {
    cov <- getCoverage(
        gene=ebt.fit[[gene_name]],
        bam.file=bam.file,
        nonunique=FALSE,
        connect_reads=TRUE,
        paired=paired,
        strandedness=strandedness
    )
    num_unique_reads <- sum(decode(cov$start_cov))
    cov_nonuniq <- getCoverage(
        gene=ebt.fit[[gene_name]],
        bam.file=bam.file,
        nonunique=TRUE,
        connect_reads=TRUE,
        paired=paired,
        strandedness=strandedness
    )
    this_res <- tibble(
        sample = sample_id,
        gene = gene_name,
        pos = 1:length(cov$start_cov),
        start_cov = decode(cov$start_cov),
        end_cov = decode(cov$end_cov),
        start_cov_nonunique = decode(cov_nonuniq$start_cov),
        end_cov_nonunique = decode(cov_nonuniq$end_cov),
    )
    if (num_unique_reads >= MIN_READ_COUNT) {
        res[[gene_name]] <- this_res
    }
}
all <- bind_rows(res)
all |> write_tsv(outfile)

