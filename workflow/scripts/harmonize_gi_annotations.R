#!/usr/bin/env Rscript
# Produce sample-level annotations with explicit, auditable identity matching.
required <- c("jsonlite", "digest", "readxl")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing R packages: ",paste(missing,collapse=", "))
args <- commandArgs(trailingOnly=TRUE)
keys <- c("--manifest", "--cdr", "--sarc", "--absolute", "--aneuploidy", "--output", "--provenance", "--cdr-sha256", "--sarc-sha256", "--absolute-sha256", "--aneuploidy-sha256")
if(length(args) != length(keys)*2 || anyDuplicated(args[seq(1,length(args),2)]) || !setequal(args[seq(1,length(args),2)], keys)) stop("Provide --manifest, --cdr, --sarc, --absolute, --aneuploidy, --output, --provenance and each of --cdr-sha256, --sarc-sha256, --absolute-sha256, --aneuploidy-sha256")
opts <- setNames(as.list(args[seq(2,length(args),2)]),args[seq(1,length(args),2)])
sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
sources <- c("cdr","sarc","absolute","aneuploidy")
hashes <- setNames(vapply(sources,function(s) {
  expected <- tolower(opts[[paste0("--",s,"-sha256")]])
  if (!grepl("^[0-9a-f]{64}$",expected)) stop("Invalid SHA-256 for ",s)
  actual <- sha(opts[[paste0("--",s)]])
  if (!identical(actual,expected)) stop("SHA-256 mismatch for ",s)
  actual
},character(1)),sources)
manifest <- jsonlite::fromJSON(opts[["--manifest"]],simplifyDataFrame=TRUE)
m <- manifest$files
if (!is.data.frame(m) || !nrow(m) || !all(c("sample","patient","project","aliquot","access","data_type") %in% names(m))) stop("Malformed primary manifest")
if (anyNA(m$sample) || anyNA(m$patient) || anyNA(m$aliquot) || anyDuplicated(m$sample) || anyDuplicated(m$patient) ||
    any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$",m$sample)) || any(substr(m$sample,1,12)!=m$patient) ||
    any(substr(m$aliquot,1,16)!=m$sample) || any(m$access!="open") || any(m$data_type!="Masked Copy Number Segment")) stop("Manifest identities, access, or primary samples invalid")

unique_key <- function(x,key,label) {
  x <- x[!is.na(x[[key]]) & nzchar(x[[key]]),,drop=FALSE]
  if (anyDuplicated(x[[key]])) stop("Ambiguous duplicate ",label)
  x
}
read_tab <- function(path,comment="") read.delim(path,check.names=FALSE,comment.char=comment,stringsAsFactors=FALSE,na.strings=c("","NA","NaN","[Not Available]"),quote="")
require_cols <- function(x,cols,label) if(!all(cols %in% names(x))) stop(label," missing columns: ",paste(setdiff(cols,names(x)),collapse=", "))
num <- function(value,label) {
  v <- suppressWarnings(as.numeric(value))
  if(any(!is.na(value) & nzchar(trimws(as.character(value))) & is.na(v))) stop("Non-numeric ",label)
  if(any(!is.na(v) & !is.finite(v))) stop("Non-finite ",label)
  v
}
# TCGA-CDR endpoint values are patient-level; age is at initial diagnosis.
cdr <- as.data.frame(readxl::read_excel(opts[["--cdr"]],sheet="TCGA-CDR",col_types="text",.name_repair="minimal"))
endpoint_cols <- c("OS","OS.time","PFI","PFI.time","DFI","DFI.time","DSS","DSS.time")
require_cols(cdr,c("bcr_patient_barcode","type","age_at_initial_pathologic_diagnosis",endpoint_cols),"TCGA-CDR")
cdr <- unique_key(cdr,"bcr_patient_barcode","TCGA-CDR patient")
idx <- match(m$patient,cdr$bcr_patient_barcode)
nonmissing <- !is.na(idx) & !is.na(cdr$type[idx])
if(any(nonmissing & paste0("TCGA-",cdr$type[idx])!=m$project)) stop("TCGA-CDR project disagrees with manifest")
ans <- data.frame(sample=m$sample,patient=m$patient,project=m$project,histology=NA_character_,
                  purity=NA_real_,ploidy=NA_real_,age=num(cdr$age_at_initial_pathologic_diagnosis[idx],"age"),stringsAsFactors=FALSE)
for (col in endpoint_cols) ans[[col]] <- num(cdr[[col]][idx],col)
for (col in c("OS","PFI","DFI","DSS")) if (any(!is.na(ans[[col]]) & !ans[[col]] %in% c(0,1))) stop("Invalid endpoint event coding ",col)

# Histology data identify the specimen at the 15-character primary sample level.
sarc <- read_tab(opts[["--sarc"]],comment="#")
require_cols(sarc,c("PATIENT_ID","SAMPLE_ID","ONCOTREE_CODE"),"SARC histology")
sarc$key <- substr(sarc$SAMPLE_ID,1,15)
if (any(substr(sarc$SAMPLE_ID,1,12)!=sarc$PATIENT_ID,na.rm=TRUE)) stop("SARC patient/sample mismatch")
sarc <- unique_key(sarc,"key","SARC sample")
idxs <- match(substr(m$sample,1,15),sarc$key)
map <- c(DDLS="DDLPS",LMS="LMS",MFH="UPS",MFS="MFS",MPNST="MPNST",SYNS="SS")
oncotree <- sarc$ONCOTREE_CODE[idxs]
if (any(!is.na(idxs) & m$project!="TCGA-SARC")) stop("SARC sample mapped to non-SARC project")
ans$histology <- unname(map[oncotree])
ans$histology_source <- ifelse(!is.na(ans$histology),"cBioPortal SARC OncoTree",NA_character_)
ans$histology_original_code <- oncotree

# Exact aliquot takes precedence. A unique matching 16-character sample+vial is
# allowed if the aliquot differs; no patient-only or 15-character fallback.
absolute <- read_tab(opts[["--absolute"]])
require_cols(absolute,c("sample","purity","ploidy","call status"),"ABSOLUTE")
absolute <- unique_key(absolute,"sample","ABSOLUTE aliquot")
absolute$vial <- substr(absolute$sample,1,16)
by_vial <- split(seq_len(nrow(absolute)),absolute$vial)
ans$purity_match <- NA_character_; ans$absolute_aliquot <- NA_character_; ans$absolute_call_status <- NA_character_
for (i in seq_len(nrow(m))) {
  k <- match(m$aliquot[i],absolute$sample)
  method <- "exact_aliquot"
  if (is.na(k)) {
    candidates <- by_vial[[m$sample[i]]]
    if (length(candidates) == 1) { k <- candidates; method <- "unique_sample_vial" }
    else { if (length(candidates)>1) ans$purity_match[i] <- "ambiguous_sample_vial"; next }
  }
  ans$purity[i] <- num(absolute$purity[k],"purity"); ans$ploidy[i] <- num(absolute$ploidy[k],"ploidy")
  if (!is.na(ans$purity[i]) && (ans$purity[i]<=0 || ans$purity[i]>1)) stop("Invalid purity")
  if (!is.na(ans$ploidy[i]) && ans$ploidy[i]<=0) stop("Invalid ploidy")
  ans$purity_match[i] <- method; ans$absolute_aliquot[i] <- absolute$sample[k]; ans$absolute_call_status[i] <- absolute[["call status"]][k]
}

# The PanCanAtlas arm resource identifies samples at 15 characters.
aneuploidy <- read_tab(opts[["--aneuploidy"]])
require_cols(aneuploidy,c("Sample","Type","Aneuploidy Score"),"aneuploidy")
aneuploidy$key <- substr(aneuploidy$Sample,1,15)
aneuploidy <- unique_key(aneuploidy,"key","aneuploidy sample")
idxa <- match(substr(m$sample,1,15),aneuploidy$key)
use <- !is.na(idxa) & !is.na(aneuploidy$Type[idxa])
if(any(use & paste0("TCGA-",aneuploidy$Type[idxa])!=m$project)) stop("Aneuploidy project disagrees with manifest")
ans$aneuploidy_score <- num(aneuploidy[["Aneuploidy Score"]][idxa],"aneuploidy score")

# The supplied sources contain no verified uterine LMS labels, MC3 variant
# calls, or gene-level CN. Leave these explicitly unavailable, not wild type.
dir.create(dirname(opts[["--output"]]),recursive=TRUE,showWarnings=FALSE)
write.table(ans,opts[["--output"]],sep="\t",row.names=FALSE,quote=FALSE,na="")
counts <- list(manifest_samples=nrow(ans),cdr_patient_matches=sum(!is.na(idx)),sarc_sample_matches=sum(!is.na(idxs)),histology_mapped=sum(!is.na(ans$histology)),
               exact_aliquot_matches=sum(ans$purity_match=="exact_aliquot",na.rm=TRUE),unique_vial_matches=sum(ans$purity_match=="unique_sample_vial",na.rm=TRUE),
               ambiguous_vial_unmatched=sum(ans$purity_match=="ambiguous_sample_vial",na.rm=TRUE),purity_available=sum(!is.na(ans$purity)),ploidy_available=sum(!is.na(ans$ploidy)),
               aneuploidy_available=sum(!is.na(ans$aneuploidy_score)),os_available=sum(!is.na(ans$OS)&!is.na(ans$OS.time)),pfi_available=sum(!is.na(ans$PFI)&!is.na(ans$PFI.time)))
provenance <- list(manifest_sha256=sha(opts[["--manifest"]]),source_sha256=as.list(hashes),output_sha256=sha(opts[["--output"]]),counts=counts,
  identity_policy="CDR patient; SARC and aneuploidy unique sample-15; ABSOLUTE exact aliquot then unique matching sample-vial-16; never patient-only",
  warnings=c("Unique-vial ABSOLUTE matches may use a different aliquot; match method and source aliquot are retained.","Uterine LMS is not identifiable from these sources.","Mutation and gene-level CN statuses not supplied; missing is not wild type."))
dir.create(dirname(opts[["--provenance"]]),recursive=TRUE,showWarnings=FALSE)
jsonlite::write_json(provenance,opts[["--provenance"]],auto_unbox=TRUE,pretty=TRUE,null="null")
