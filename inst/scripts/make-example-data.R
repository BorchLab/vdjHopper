# Generate the synthetic multi-sample example data shipped in
# inst/extdata/example/
#
# Run from the package root:
#     Rscript inst/scripts/make-example-data.R
#
# Provenance
# ----------
# Seed sequences and annotations come from the 10x Genomics "NSCLC Tumor TCR
# Enrichment from Amplified cDNA" dataset (Cell Ranger 2.2.0), distributed by
# 10x Genomics under CC BY 4.0:
# https://www.10xgenomics.com/datasets/nsclc-tumor-tcr-enrichment-from-amplified-c-dna-1-standard-2-2-0
# The seed files are inst/extdata/all_contig_annotations.csv.gz and
# inst/extdata/all_contig.fasta.gz.
#
# Real contigs (V/D/J/C calls, CDR3s and sequences) are sampled from the seed
# and split across three synthetic samples (S1, S2, S3) that are assumed to
# have been sequenced on the same flow cell. Reads, UMIs, read names and read
# counts are SIMULATED. Barcode hopping is then injected with known ground
# truth:
#
#   * "resolvable" events: every UMI of a donor cell is copied into the next
#     sample with 1 read per UMI, while the donor keeps >= 4 reads per UMI.
#     The dominant-sample fraction is >= 0.8, so vdjHopper should remove the
#     cellUMI from the recipient only. In the recipient, the hopped reads form
#     a "phantom" cell that carries the donor's clonotype.
#   * "ambiguous" events: two UMIs of one donor contig are copied with a
#     similar number of reads. The dominant fraction is < 0.8, so the cellUMI
#     should be removed from both samples.
#   * barcode collisions: a few genuine cells share a cell barcode across
#     samples but have independent UMIs. They must NOT be flagged.
#
# The BAMs also contain a few unmapped reads and secondary alignments so that
# read-level filtering can be exercised. Each sample gets matching R1/R2 FASTQ
# files whose read names equal the BAM QNAMEs.
#
# Outputs (written to inst/extdata/example/):
#   <S>/outs/all_contig.bam (+ .bai)
#   <S>/outs/filtered_contig_annotations.csv
#   <S>/outs/all_contig.fasta
#   fastq/<S>/<S>_S1_L001_R{1,2}_001.fastq.gz
#   hopping_truth.csv

suppressPackageStartupMessages({
    library(data.table)
    library(Biostrings)
    library(Rsamtools)
})

set.seed(20251122)

seed_dir <- file.path("inst", "extdata")
out_dir <- file.path(seed_dir, "example")
samples <- c("S1", "S2", "S3")
read_len <- 60L

unlink(out_dir, recursive = TRUE)
dir.create(out_dir, recursive = TRUE)

## ---------------------------------------------------------------------------
## 1. Seed contigs
## ---------------------------------------------------------------------------
as_lgl <- function(x) x %in% c(TRUE, "True", "TRUE", "true")

seed <- fread(file.path(seed_dir, "all_contig_annotations.csv.gz"))
for (col in c("is_cell", "high_confidence", "full_length", "productive")) {
    set(seed, j = col, value = as_lgl(seed[[col]]))
}
fasta <- readDNAStringSet(file.path(seed_dir, "all_contig.fasta.gz"))

good <- seed[is_cell & high_confidence & productive &
                 chain %in% c("TRA", "TRB") & cdr3 != "None" &
                 contig_id %in% names(fasta)]
good <- good[width(fasta[contig_id]) >= read_len + 10]

per_cell <- good[, .(n_tra = sum(chain == "TRA"), n_trb = sum(chain == "TRB")),
                 by = barcode]
paired_bc <- per_cell[n_tra == 1 & n_trb == 1, barcode]
paired <- good[barcode %in% paired_bc]
setorder(paired, barcode, chain)

clono <- paired[, .(clone = paste(cdr3[chain == "TRA"], cdr3[chain == "TRB"],
                                  sep = "_")), by = barcode]
clone_size <- clono[, .N, by = clone]
expanded <- clone_size[N >= 3][order(-N)][seq_len(4), clone]

## Expanded clones: 3 cells each, each clone kept within one sample.
exp_cells <- rbindlist(lapply(seq_along(expanded), function(i) {
    bcs <- clono[clone == expanded[i], barcode][seq_len(3)]
    data.table(barcode = bcs, sample = samples[(i - 1) %% 3 + 1],
               clone = expanded[i])
}))

## Singletons: 44 per sample + 3 extra cells used for barcode collisions.
singleton_pool <- setdiff(clono[clone %in% clone_size[N == 1, clone], barcode],
                          exp_cells$barcode)
picked <- sample(singleton_pool, 44 * 3 + 3)
single_cells <- data.table(
    barcode = picked[seq_len(132)],
    sample = rep(samples, each = 44),
    clone = NA_character_
)
cells <- rbind(exp_cells, single_cells)
cells[, source_barcode := barcode]

## Barcode collisions: three cells in S2 reuse the barcodes of S1 cells.
collision_src <- picked[133:135]
collision_bc <- single_cells[sample == "S1", barcode][seq_len(3)]
cells <- rbind(cells, data.table(barcode = collision_bc, sample = "S2",
                                 clone = NA_character_,
                                 source_barcode = collision_src))

## Contigs for every genuine cell
contigs <- merge(cells, paired, by.x = "source_barcode", by.y = "barcode",
                 allow.cartesian = TRUE)
contigs[, contig_id := paste0(barcode, "_contig_",
                              ifelse(chain == "TRB", 1L, 2L))]
contigs[, seed_contig := paired[match(paste(contigs$source_barcode,
                                            contigs$chain),
                                      paste(paired$barcode, paired$chain)),
                                contig_id]]

## Drop one chain from a few expanded-clone cells so pairChains() has
## something to impute: TRA from one cell of clones 1 and 2, TRB from clone 3.
drop_tra <- exp_cells[clone %in% expanded[1:2], .SD[1], by = clone]$barcode
drop_trb <- exp_cells[clone == expanded[3], .SD[1], by = clone]$barcode
contigs <- contigs[!(barcode %in% drop_tra & chain == "TRA" &
                         sample %in% exp_cells[barcode %in% drop_tra, sample])]
contigs <- contigs[!(barcode %in% drop_trb & chain == "TRB" &
                         sample %in% exp_cells[barcode %in% drop_trb, sample])]

## ---------------------------------------------------------------------------
## 2. Simulate genuine UMIs and reads
## ---------------------------------------------------------------------------
rand_umi <- function(n) {
    vapply(seq_len(n), function(i) {
        paste(sample(c("A", "C", "G", "T"), 10, replace = TRUE), collapse = "")
    }, character(1))
}

umis <- rbindlist(lapply(seq_len(nrow(contigs)), function(i) {
    n_umi <- sample(3:6, 1)
    data.table(sample = contigs$sample[i], barcode = contigs$barcode[i],
               contig_id = contigs$contig_id[i],
               seed_contig = contigs$seed_contig[i],
               umi = rand_umi(n_umi),
               n_reads = sample(4:10, n_umi, replace = TRUE),
               origin = "genuine")
}))

## ---------------------------------------------------------------------------
## 3. Inject barcode hopping
## ---------------------------------------------------------------------------
next_sample <- setNames(samples[c(2, 3, 1)], samples)
donor_pool <- cells[is.na(clone) & !barcode %in% collision_bc &
                        !barcode %in% collision_src]

## 4 resolvable + 2 ambiguous donors per sample
donors <- donor_pool[, .SD[sample(.N, 6)], by = sample]
donors[, type := rep(c(rep("resolvable", 4), rep("ambiguous", 2)), 3)]
donors[, recipient := next_sample[sample]]

hops <- rbindlist(lapply(seq_len(nrow(donors)), function(i) {
    d <- donors[i]
    src <- umis[sample == d$sample & barcode == d$barcode]
    if (d$type == "resolvable") {
        src[, hop_reads := 1L]
    } else {
        ## pick one contig, make sure it has >= 4 UMIs, hop two of them
        ctg <- src$contig_id[1]
        src <- src[contig_id == ctg]
        src <- src[seq_len(2)]
        src[, hop_reads := pmax(2L, as.integer(round(n_reads * 0.9)))]
    }
    src[, `:=`(recipient = d$recipient, type = d$type)]
    src
}))
## Ambiguous donor contigs keep >= 2 genuine UMIs after removal
amb_ctg <- unique(hops[type == "ambiguous", .(sample, contig_id)])
extra <- rbindlist(lapply(seq_len(nrow(amb_ctg)), function(i) {
    r <- umis[sample == amb_ctg$sample[i] &
                  contig_id == amb_ctg$contig_id[i]][1]
    r[rep(1, 2)][, umi := rand_umi(2)]
}))
umis <- rbind(umis, extra)

hop_umis <- hops[, .(sample = recipient, barcode, contig_id, seed_contig, umi,
                     n_reads = hop_reads, origin = "hopped")]
umis <- rbind(umis, hop_umis)

truth <- hops[, .(cell_umi = paste(barcode, umi, sep = "_"),
                  cell_barcode = barcode, umi_seq = umi, contig_id,
                  source_sample = sample, recipient_sample = recipient,
                  source_reads = n_reads, recipient_reads = hop_reads, type)]
truth[, expected_removal := ifelse(type == "resolvable", "recipient", "both")]

## ---------------------------------------------------------------------------
## 4. Write per-sample outputs
## ---------------------------------------------------------------------------
annot_cols <- names(seed)

for (s in samples) {
    sdir <- file.path(out_dir, s, "outs")
    dir.create(sdir, recursive = TRUE)
    su <- umis[sample == s]

    ## Contig table: genuine contigs + phantom contigs created by hopping
    ctg <- unique(su[, .(barcode, contig_id, seed_contig)])
    cnt <- su[, .(umis = .N, reads = sum(n_reads)), by = contig_id]
    ann <- merge(ctg, cnt, by = "contig_id")
    seed_rows <- seed[match(ann$seed_contig, seed$contig_id)]
    seed_rows[, `:=`(barcode = ann$barcode, contig_id = ann$contig_id,
                     umis = ann$umis, reads = ann$reads)]
    ## Clonotype ids per sample
    cl <- seed_rows[, .(key = paste(sort(cdr3), collapse = "_")), by = barcode]
    cl[, raw_clonotype_id := paste0("clonotype", as.integer(factor(key)))]
    seed_rows[, raw_clonotype_id := cl$raw_clonotype_id[match(barcode,
                                                              cl$barcode)]]
    seed_rows[, raw_consensus_id := paste0(raw_clonotype_id, "_consensus_",
                                           ifelse(chain == "TRB", 1, 2))]
    for (col in c("is_cell", "high_confidence", "full_length", "productive")) {
        set(seed_rows, j = col,
            value = ifelse(seed_rows[[col]], "True", "False"))
    }
    setcolorder(seed_rows, annot_cols)
    setorder(seed_rows, barcode, contig_id)
    fwrite(seed_rows, file.path(sdir, "filtered_contig_annotations.csv"))

    ## Contig FASTA
    seqs <- fasta[ann$seed_contig]
    names(seqs) <- ann$contig_id
    seqs <- seqs[order(names(seqs))]
    writeXStringSet(seqs, file.path(sdir, "all_contig.fasta"))

    ## Reads: expand UMIs to reads
    reads <- su[rep(seq_len(.N), n_reads)]
    reads[, qname := sprintf("%s:1:HSYNTH:1:1101:%05d:1000", s, .I)]
    ctg_len <- width(seqs)[match(reads$contig_id, names(seqs))]
    reads[, pos := vapply(ctg_len - read_len + 1L, function(m) sample(m, 1),
                          integer(1))]
    reads[, seq := as.character(subseq(seqs[contig_id], start = pos,
                                       width = read_len))]
    reads[, flag := 0L]

    ## Unmapped reads (CB/UB present, no contig)
    unm <- data.table(sample = s, barcode = sample(su$barcode, 15),
                      contig_id = NA_character_, seed_contig = NA_character_,
                      umi = rand_umi(15), n_reads = 1L, origin = "unmapped")
    unm[, qname := sprintf("%s:1:HSYNTH:1:1102:%05d:1000", s, .I)]
    unm[, `:=`(pos = 0L, flag = 4L,
               seq = vapply(seq_len(.N), function(i) {
                   paste(sample(c("A", "C", "G", "T"), read_len, TRUE),
                         collapse = "")
               }, character(1)))]

    ## Secondary alignments for a subset of mapped reads
    sec <- reads[sample(.N, 25)]
    sec[, flag := 256L]

    all_reads <- rbind(reads, unm, sec)
    qual <- strrep("F", read_len)
    sam_body <- with(all_reads, paste(
        qname, flag, ifelse(is.na(contig_id), "*", contig_id), pos,
        ifelse(flag == 4L, 0L, 255L),
        ifelse(flag == 4L, "*", paste0(read_len, "M")),
        "*", 0, 0, seq, qual,
        paste0("CB:Z:", barcode), paste0("UB:Z:", umi),
        paste0("CR:Z:", sub("-1$", "", barcode)), paste0("UR:Z:", umi),
        sep = "\t"))
    sam_head <- c("@HD\tVN:1.6\tSO:unsorted",
                  paste0("@SQ\tSN:", names(seqs), "\tLN:", width(seqs)),
                  "@PG\tID:vdjHopper-synthetic\tPN:make-example-data.R")
    sam_file <- tempfile(fileext = ".sam")
    writeLines(c(sam_head, sam_body), sam_file)
    asBam(sam_file, destination = file.path(sdir, "all_contig"),
          overwrite = TRUE, indexDestination = TRUE)
    unlink(sam_file)

    ## FASTQs (primary records only, one entry per read name)
    fq <- rbind(reads, unm)
    fq_dir <- file.path(out_dir, "fastq", s)
    dir.create(fq_dir, recursive = TRUE)
    r1_seq <- paste0(sub("-1$", "", fq$barcode), fq$umi)
    write_fq <- function(ids, sq, path) {
        con <- gzfile(path, "w")
        on.exit(close(con))
        writeLines(paste0("@", ids, "\n", sq, "\n+\n",
                          strrep("F", nchar(sq))), con)
    }
    write_fq(paste(fq$qname, "1:N:0:0"), r1_seq,
             file.path(fq_dir, paste0(s, "_S1_L001_R1_001.fastq.gz")))
    write_fq(paste(fq$qname, "2:N:0:0"), fq$seq,
             file.path(fq_dir, paste0(s, "_S1_L001_R2_001.fastq.gz")))
}

fwrite(truth, file.path(out_dir, "hopping_truth.csv"))

message("Example data written to ", out_dir)
message("Total size: ",
        round(sum(file.size(list.files(out_dir, recursive = TRUE,
                                       full.names = TRUE))) / 1024), " KB")
