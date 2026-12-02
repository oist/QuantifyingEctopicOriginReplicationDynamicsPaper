#!/usr/bin/env Rscript
# Generate DDBJ submission metadata (BioSample + DRA) for the MFA and RNA-seq
# samples listed in eo23.yaml.
#
# Usage (from the repository root):
#   Rscript scripts/ddbj-metadata.R [eo23.yaml] [output-dir]
#
# Outputs (in output-dir, default "ddbj/"):
#   biosample.tsv       BioSample "sample attributes" file for D-way ("Microbe" package)
#   <id>_dra_Submission.xml  DRA SUBMISSION      (DDBJ SRA.submission.xsd 1.6)
#   <id>_dra_Experiment.xml  DRA EXPERIMENT_SET  (DDBJ SRA.experiment.xsd 1.6)
#   <id>_dra_Run.xml         DRA RUN_SET         (DDBJ SRA.run.xsd 1.6)
#   (file names as produced by DDBJ's excel2xml_dra; <id> = DRA submission ID)
#   samples.tsv         Overview: sequencing library -> BioSample -> FASTQ files
#
# Biosample model: every DNA (MFA) sample, exponential or stationary, is its
# own BioSample. The RNA-seq libraries were prepared from the same cultures as
# the LB 37°C exponential-phase DNA samples and therefore reference those
# BioSamples (matched on strain and replicate).

suppressPackageStartupMessages({
  library(yaml)
  library(xml2)
})

args <- commandArgs(trailingOnly=TRUE)
CONFIG.FILE <- if (length(args) >= 1) args[1] else "eo23.yaml"
OUT.DIR     <- if (length(args) >= 2) args[2] else "ddbj"

# ---------------------------------------------------------------------------
# Submission-level settings. Everything marked TODO must be checked/filled in
# before submitting.
# ---------------------------------------------------------------------------

# DRA submission ID assigned by D-way (e.g.
# "myaccount-0001"). DRA object aliases are derived from the submission ID.
DRA.SUBMISSION.ID  <- "florianpflug-0001"
CENTER.NAME        <- "Okinawa Institute of Science and Technology"

# BioProject accession (PRJDBxxxxx) the experiments belong to.
BIOPROJECT         <- "PRJDB46240"

# DRA release (hold) date, "YYYY-MM-DD" (JST). Must not be in the past; DDBJ
# allows at most 2 (or 4, the docs disagree) years and it can be changed later
# in D-way. NA would mean "hold until released by the submitter".
HOLD.DATE          <- "2027-12-31"

# Submission contacts: name = e-mail (notified on errors and status changes).
CONTACTS           <- c("Florian G. Pflug"="florian.pflug@oist.jp")

dra_file <- function(object) paste0(DRA.SUBMISSION.ID, "_dra_", object, ".xml")

# Optional TSV (columns sample_name, accession) mapping BioSample sample_name to
# the SAMD accessions assigned by DDBJ. If absent, the DRA experiments refer to
# BioSamples by sample_name (refname) and must be updated after registration.
BIOSAMPLE.ACCESSIONS.FILE <- file.path(OUT.DIR, "biosample-accessions.tsv")

# Optional TSV (columns filename, md5) with MD5 checksums of the FASTQ files,
# e.g. produced on the cluster by
#   (cd fastq/LB_2023 && md5sum *.fastq.gz) | awk -v OFS='\t' 'BEGIN{print "md5","filename"}{print $1,$2}'
# If absent, checksums are written as "TODO_MD5".
MD5.FILE <- file.path(OUT.DIR, "fastq-md5.tsv")

# Per-dataset collection metadata. collection_date and geo_loc_name are
# mandatory for all DDBJ BioSample packages. Dates are YYYY, YYYY-MM or
# YYYY-MM-DD; geo_loc_name is "<country>[:<region>]" from DDBJ's country list.
# If unknown, a missing value WITH reporting-level term is required (plain
# "missing" is rejected, rule BS_R0137), e.g. "missing: lab stock".
# All samples are lab stock, so both are reported as "missing: lab stock".
DATASET.INFO <- list(
  LB_2023 = list(collection_date = "missing: lab stock",
                 geo_loc_name    = "missing: lab stock",
                 instrument      = "Illumina NovaSeq 6000"), # read names: A00457
  M9_2025 = list(collection_date = "missing: lab stock",
                 geo_loc_name    = "missing: lab stock",
                 instrument      = "Illumina NovaSeq X")     # read names: LH00546
)

# Library construction protocols (DRA LIBRARY_CONSTRUCTION_PROTOCOL)
PROTOCOL.DNA <- paste(
  "Genomic DNA was extracted using the Monarch Spin gDNA Extraction Kit (NEB #T3010).",
  "DNA was fragmented by Covaris sonication and libraries were prepared using the",
  "PCR-free version of the NEBNext Ultra II DNA Library Prep Kit.")
PROTOCOL.RNA <- paste(
  "RNA was extracted using the Monarch Total RNA Miniprep Kit (NEB #T2010).")

ORGANISM      <- "Escherichia coli str. K-12 substr. MG1655"
TAXONOMY.ID   <- 511145

# Strains (all MG1655 derivatives) and genotypes
STRAIN.NAMES <- c(MG1655="MG1655", RCE504="RCe504", RCE567="RCe567",
                  JD1181="JD1181", JD1203="JD1203")
STRAIN.GENOTYPE <- c(
  MG1655 = "wild type",
  RCe504 = "MG1655 with ectopic replication origin oriZ",
  RCe567 = "MG1655 with ectopic replication origin oriZ, delta tus",
  JD1181 = "MG1655 with ectopic replication origin oriX",
  JD1203 = "MG1655 with ectopic replication origin oriX, delta tus")

MEDIA <- c(
  LB  = "LB",
  M9T = "M9-Tris",
  M9M = "M9-MOPS",
  M9P = "P-reduced M9-MOPS")

CULTURE.METHOD <- c(B = "batch culture", C = "continuous culture")
PHASE          <- c(Exp = "exponential", Stat = "stationary",
                    E = "exponential",   S = "stationary")

# ---------------------------------------------------------------------------
# Collect the samples from the pipeline configuration
# ---------------------------------------------------------------------------

config <- read_yaml(CONFIG.FILE)

# Walk a target tree, propagating "override" settings, and return a data frame
# of all sample entries with the effective dataset.
collect_samples <- function(node, inherited=list(), group=NA_character_) {
  if (!is.list(node)) return(NULL)
  settings <- modifyList(inherited, if (is.list(node$override)) node$override else list())
  out <- list()
  if (!is.null(node$targets)) {
    for (t in node$targets) {
      if (!is.null(t$sample))
        out[[length(out) + 1]] <- data.frame(group=group, sample=t$sample,
                                             dataset=settings$dataset)
    }
  }
  for (n in setdiff(names(node), c("override", "targets"))) {
    out[[length(out) + 1]] <- collect_samples(node[[n]], settings, group)
  }
  do.call(rbind, out)
}

SAMPLES <- rbind(
  collect_samples(config$targets$stationary,  group="stationary"),
  collect_samples(config$targets$exponential, group="exponential"),
  collect_samples(config$targets$rna,         group="rna"))
stopifnot(!anyDuplicated(SAMPLES$sample))

# ---------------------------------------------------------------------------
# Parse sample names
# ---------------------------------------------------------------------------

RE.LB <- "^T(17|37)_(DNA|RNA)_([A-Za-z0-9]+)_R([0-9])_(Exp|Stat)_S[0-9]+$"
RE.M9 <- "^S[0-9]+_S[0-9]+_(M9[TMP])_([BC])([ES])_([A-Za-z0-9]+)_R([0-9])_S[0-9]+$"

parse_sample <- function(sample, dataset) {
  if (grepl(RE.LB, sample)) {
    m <- regmatches(sample, regexec(RE.LB, sample))[[1]]
    data.frame(molecule=m[3], temperature=as.integer(m[2]),
               strain=STRAIN.NAMES[[toupper(m[4])]], replicate=as.integer(m[5]),
               medium="LB", culture="B", phase=PHASE[[m[6]]])
  } else if (grepl(RE.M9, sample)) {
    m <- regmatches(sample, regexec(RE.M9, sample))[[1]]
    data.frame(molecule="DNA", temperature=37L,
               strain=STRAIN.NAMES[[toupper(m[5])]], replicate=as.integer(m[6]),
               medium=m[2], culture=m[3], phase=PHASE[[m[4]]])
  } else stop("unrecognised sample name: ", sample)
}

SAMPLES <- cbind(SAMPLES, do.call(rbind, Map(parse_sample, SAMPLES$sample, SAMPLES$dataset)))
rownames(SAMPLES) <- NULL

# Sanity checks: group (from the yaml) must agree with the name
stopifnot(with(SAMPLES, all((group == "rna") == (molecule == "RNA"))))
stopifnot(with(SAMPLES, all(group[molecule == "DNA"] == phase[molecule == "DNA"])))

# BioSample name: one per DNA culture
SAMPLES$biosample <- with(SAMPLES, paste(
  ifelse(medium == "LB", paste0("LB_T", temperature), paste0(medium, "_", culture, "C")),
  strain, ifelse(phase == "exponential", "Exp", "Stat"), paste0("R", replicate), sep="_"))

# RNA-seq samples share the BioSample of the matching LB exponential DNA sample
dna <- SAMPLES[SAMPLES$molecule == "DNA", ]
stopifnot(!anyDuplicated(dna$biosample))
rna <- SAMPLES$molecule == "RNA"
stopifnot(all(SAMPLES$biosample[rna] %in% dna$biosample))

# FASTQ file names; the LB 37°C DNA samples carry an additional lane tag
SAMPLES$fastq_prefix <- ifelse(grepl("^T37_DNA_", SAMPLES$sample),
                               paste0(SAMPLES$sample, "_L001"), SAMPLES$sample)
SAMPLES$fastq_r1 <- paste0(SAMPLES$fastq_prefix, "_R1_001.fastq.gz")
SAMPLES$fastq_r2 <- paste0(SAMPLES$fastq_prefix, "_R2_001.fastq.gz")

# Optional accession / checksum tables
read_map <- function(file, key, value) {
  if (!file.exists(file)) return(setNames(character(0), character(0)))
  t <- read.delim(file, colClasses="character")
  setNames(t[[value]], t[[key]])
}
BIOSAMPLE.ACC <- read_map(BIOSAMPLE.ACCESSIONS.FILE, "sample_name", "accession")
MD5           <- read_map(MD5.FILE, "filename", "md5")

# ---------------------------------------------------------------------------
# BioSample attributes
# ---------------------------------------------------------------------------

biosample_attributes <- function(s) {
  info   <- DATASET.INFO[[s$dataset]]
  medium <- MEDIA[[s$medium]]
  method <- CULTURE.METHOD[[s$culture]]
  title  <- sprintf("E. coli %s, %s phase, %s %s at %dC, replicate %d",
                    s$strain, s$phase, medium, method, s$temperature, s$replicate)
  list(
    sample_name          = s$biosample,
    sample_title         = title,
    description          = sprintf("E. coli K-12 strain %s (%s) grown in %s medium (%s) at %dC and harvested in %s phase; biological replicate %d.",
                                   s$strain, STRAIN.GENOTYPE[[s$strain]], medium, method,
                                   s$temperature, s$phase, s$replicate),
    organism             = ORGANISM,
    taxonomy_id          = as.character(TAXONOMY.ID),
    bioproject_id        = if (startsWith(BIOPROJECT, "TODO")) NULL else BIOPROJECT,
    strain               = s$strain,
    genotype             = STRAIN.GENOTYPE[[s$strain]],
    isolation_source     = "laboratory culture",
    sample_type          = "cell culture",
    collection_date      = info$collection_date,
    geo_loc_name         = info$geo_loc_name,
    temp                 = paste0(s$temperature, " degree Celsius"),
    growth_medium        = medium,
    growth_protocol      = method,
    growth_phase         = s$phase,
    biological_replicate = as.character(s$replicate)
  )
}

BIOSAMPLES <- lapply(seq_len(nrow(dna)), function(i) biosample_attributes(dna[i, ]))
stopifnot(!anyDuplicated(vapply(BIOSAMPLES, `[[`, "", "sample_title")))

dir.create(OUT.DIR, showWarnings=FALSE, recursive=TRUE)

# --- BioSample TSV (D-way "sample attributes" file) ---
# Format (DDBJ BioSample submission guide + ddbj_validator TsvColumnValidator):
#  * the first line must be the header, starting with "sample_name" (no
#    comment/package line; the package is selected in the D-way form)
#  * one header line of plain attribute names (D-way templates mark mandatory
#    ones with a leading "*", but the upload must not contain it)
#  * one sample per line, tab-separated, ASCII only, no HTML
#  * user-defined attributes are added as extra columns on the right
#  * unknown optional attributes are left empty (missing-value terms are only
#    for mandatory ones; collection_date/geo_loc_name need "missing: <term>")
# Columns of the Microbe package (DDBJ package set 1.5.0), in template order.
# "M" = mandatory, "E" = at least one of the group required, "O" = optional.
MICROBE.COLUMNS <- c(
  sample_name="M", sample_title="M", description="O", organism="M",
  taxonomy_id="O", bioproject_id="O", locus_tag_prefix="O", strain="E",
  isolate="E", isolation_source="E", host="E", lab_host="O",
  biomaterial_provider="O", sample_type="M", collection_date="M",
  geo_loc_name="M", lat_lon="O", env_broad_scale="O", depth="O", altitude="O",
  collected_by="O", culture_collection="O", genotype="O",
  host_tissue_sampled="O", identified_by="O", mating_type="O",
  passage_history="O", samp_size="O", serotype="O", serovar="O",
  specimen_voucher="O", temp="O")
bs.cols <- c(names(MICROBE.COLUMNS),
             setdiff(unique(unlist(lapply(BIOSAMPLES, names))), names(MICROBE.COLUMNS)))
bs.rows <- vapply(BIOSAMPLES, function(a) paste(vapply(bs.cols, function(n)
  if (is.null(a[[n]])) "" else a[[n]], ""), collapse="\t"), "")
stopifnot(!any(grepl("[^ -~\t]", bs.rows)))  # BS_R0058: ASCII only
writeLines(c(paste(bs.cols, collapse="\t"), bs.rows),
           file.path(OUT.DIR, "biosample.tsv"))

# ---------------------------------------------------------------------------
# DRA: one experiment and one run per sequencing library
# ---------------------------------------------------------------------------

SAMPLES$experiment <- sprintf("%s_Experiment_%04d", DRA.SUBMISSION.ID, seq_len(nrow(SAMPLES)))
SAMPLES$run        <- sprintf("%s_Run_%04d",        DRA.SUBMISSION.ID, seq_len(nrow(SAMPLES)))

add_ref <- function(parent, name, accession, label, refname) {
  if (!is.na(accession)) {
    r <- xml_add_child(parent, name, accession=accession)
    ids <- xml_add_child(r, "IDENTIFIERS")
    xml_add_child(ids, "PRIMARY_ID", accession, label=label)
  } else {
    xml_add_child(parent, name, refname=refname)
  }
}

# --- Experiments ---
ex.doc <- xml_new_root("EXPERIMENT_SET")
for (i in seq_len(nrow(SAMPLES))) {
  s <- SAMPLES[i, ]
  is.rna <- s$molecule == "RNA"
  medium <- MEDIA[[s$medium]]
  e <- xml_add_child(ex.doc, "EXPERIMENT", alias=s$experiment, center_name=CENTER.NAME)
  xml_add_child(e, "TITLE", sprintf("%s of E. coli %s, %s phase, %s %s at %dC, replicate %d",
    if (is.rna) "RNA-seq" else "Whole-genome sequencing (marker frequency analysis)",
    s$strain, s$phase, medium, CULTURE.METHOD[[s$culture]], s$temperature, s$replicate))
  add_ref(e, "STUDY_REF", if (startsWith(BIOPROJECT, "TODO")) NA else BIOPROJECT,
          "BioProject ID", BIOPROJECT)
  dsg <- xml_add_child(e, "DESIGN")
  xml_add_child(dsg, "DESIGN_DESCRIPTION", if (is.rna)
    "RNA was extracted from exponentially growing cells (same cultures as the corresponding DNA samples), spiked with ERCC RNA spike-in controls, and sequenced paired-end."
  else
    "Genomic DNA was extracted and sequenced paired-end to determine the replication-dependent DNA copy number along the chromosome (marker frequency analysis).")
  acc <- if (s$biosample %in% names(BIOSAMPLE.ACC)) BIOSAMPLE.ACC[[s$biosample]] else NA
  add_ref(dsg, "SAMPLE_DESCRIPTOR", acc, "BioSample ID", s$biosample)
  lib <- xml_add_child(dsg, "LIBRARY_DESCRIPTOR")
  xml_add_child(lib, "LIBRARY_NAME", s$sample)
  xml_add_child(lib, "LIBRARY_STRATEGY",  if (is.rna) "RNA-Seq" else "WGS")
  xml_add_child(lib, "LIBRARY_SOURCE",    if (is.rna) "TRANSCRIPTOMIC" else "GENOMIC")
  xml_add_child(lib, "LIBRARY_SELECTION", if (is.rna) "cDNA" else "RANDOM")
  lay <- xml_add_child(lib, "LIBRARY_LAYOUT")
  xml_add_child(lay, "PAIRED")
  xml_add_child(lib, "LIBRARY_CONSTRUCTION_PROTOCOL", if (is.rna) PROTOCOL.RNA else PROTOCOL.DNA)
  plat <- xml_add_child(e, "PLATFORM")
  ill <- xml_add_child(plat, "ILLUMINA")
  xml_add_child(ill, "INSTRUMENT_MODEL", DATASET.INFO[[s$dataset]]$instrument)
}
write_xml(ex.doc, file.path(OUT.DIR, dra_file("Experiment")))

# --- Runs ---
run.doc <- xml_new_root("RUN_SET")
for (i in seq_len(nrow(SAMPLES))) {
  s <- SAMPLES[i, ]
  r <- xml_add_child(run.doc, "RUN", alias=s$run, center_name=CENTER.NAME)
  xml_add_child(r, "TITLE", s$sample)
  xml_add_child(r, "EXPERIMENT_REF", refcenter=CENTER.NAME, refname=s$experiment)
  db <- xml_add_child(r, "DATA_BLOCK")
  fs <- xml_add_child(db, "FILES")
  # Attributes as written by DDBJ's excel2xml_dra
  for (f in c(s$fastq_r1, s$fastq_r2))
    xml_add_child(fs, "FILE", filename=f, filetype="fastq", checksum_method="MD5",
                  checksum=if (f %in% names(MD5)) MD5[[f]] else "TODO_MD5",
                  ascii_offset="!", quality_encoding="ascii", quality_scoring_system="phred")
}
write_xml(run.doc, file.path(OUT.DIR, dra_file("Run")))

# --- Submission (structure as written by DDBJ's excel2xml_dra) ---
sub.doc <- xml_new_root("SUBMISSION", alias=paste0(DRA.SUBMISSION.ID, "_Submission"),
                        center_name=CENTER.NAME, submission_date=format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz="UTC"))
if (length(CONTACTS) > 0) {
  cs <- xml_add_child(sub.doc, "CONTACTS")
  for (n in names(CONTACTS))
    xml_add_child(cs, "CONTACT", name=n, inform_on_error=CONTACTS[[n]], inform_on_status=CONTACTS[[n]])
}
acts <- xml_add_child(sub.doc, "ACTIONS")
for (schema in c("Experiment", "Run")) {
  a <- xml_add_child(acts, "ACTION")
  xml_add_child(a, "ADD", source=paste0(DRA.SUBMISSION.ID, "_", schema, ".xml"), schema=tolower(schema))
}
a <- xml_add_child(acts, "ACTION")
if (is.na(HOLD.DATE)) {
  xml_add_child(a, "HOLD")
} else {
  stopifnot(as.Date(HOLD.DATE) >= Sys.Date())
  xml_add_child(a, "HOLD", HoldUntilDate=paste0(HOLD.DATE, "+09:00"))
}
write_xml(sub.doc, file.path(OUT.DIR, dra_file("Submission")))

# --- Overview table ---
write.table(SAMPLES[, c("sample", "dataset", "molecule", "strain", "medium", "culture",
                        "temperature", "phase", "replicate", "biosample",
                        "experiment", "run", "fastq_r1", "fastq_r2")],
            file.path(OUT.DIR, "samples.tsv"), sep="\t", quote=FALSE, row.names=FALSE,
            )

cat(sprintf("%d BioSamples, %d DRA experiments/runs (%d DNA, %d RNA) written to %s/\n",
            length(BIOSAMPLES), nrow(SAMPLES), sum(SAMPLES$molecule == "DNA"),
            sum(SAMPLES$molecule == "RNA"), OUT.DIR))
