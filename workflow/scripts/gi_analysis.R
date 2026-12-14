#!/usr/bin/env Rscript
# Report GI only after the locked SARC sanity gate has passed on these exact inputs.
required_packages <- c("jsonlite", "digest", "ggplot2", "survival")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8 || any(!args[c(1,3,5,7)] %in% c("--samples", "--gate", "--outdir", "--config")) || anyDuplicated(args[c(1,3,5,7)])) {
  stop("Usage: gi_analysis.R --samples FILE --gate FILE --outdir DIR --config FILE")
}
opts <- setNames(as.list(args[c(2,4,6,8)]), args[c(1,3,5,7)])
sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
sample_hash <- sha256(opts[["--samples"]]); config_hash <- sha256(opts[["--config"]])
gate <- jsonlite::fromJSON(opts[["--gate"]], simplifyVector = TRUE)
if (!isTRUE(gate$passed) || is.null(gate$sample_sha256) || is.null(gate$config_sha256) ||
    !identical(gate$sample_sha256, sample_hash) || !identical(gate$config_sha256, config_hash)) {
  stop("Sanity gate is absent, failed, or does not match sample and config hashes; no analysis performed")
}
config <- jsonlite::fromJSON(opts[["--config"]], simplifyVector = TRUE)
x <- read.delim(opts[["--samples"]], check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"))
need <- c("sample", "patient", "project", "histology", "purity", "ploidy", "GI", "fraction_genome_altered")
if (!all(need %in% names(x))) stop("Sample table missing required columns: ", paste(setdiff(need, names(x)), collapse = ", "))
if (!nrow(x) || anyNA(x$patient) || anyDuplicated(x$patient) || anyNA(x$GI) || any(!is.finite(x$GI)) || any(x$GI < 0)) stop("Invalid patient IDs or GI values")
out <- opts[["--outdir"]]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
outputs <- character(); notes <- character()
write_table <- function(data, name) {
  data$config_sha256 <- rep(config_hash, nrow(data))
  write.table(data, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  outputs <<- c(outputs, name)
}
plot_save <- function(plot, name, width = 10, height = 6) {
  ggplot2::ggsave(file.path(out, name), plot = plot, width = width, height = height, limitsize = TRUE)
  outputs <<- c(outputs, name)
}
blank_plot <- function(message) ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = message) +
  ggplot2::theme_void() + ggplot2::labs(subtitle = paste("Config SHA-256", config_hash))
plot_subtitle <- paste("GI shown as log10(GI + 1); config SHA-256", config_hash)
category <- function(v) ifelse(is.na(v), NA_character_, ifelse(v < 10, "<10", ifelse(v < 35, "10-<35", ">=35")))
x$category <- category(x$GI)

summary_group <- function(data, group, typ) {
  values <- split(data$GI, as.character(data[[group]]), drop = TRUE)
  values <- values[nzchar(names(values)) & names(values) != "NA"]
  if (!length(values)) return(data.frame(group_type = character(), group = character(), n = integer(), median = double(), q1 = double(), q3 = double(), iqr = double(), fraction_ge10 = double(), fraction_ge35 = double()))
  do.call(rbind, lapply(names(values), function(name) {
    v <- values[[name]]; qs <- stats::quantile(v, c(.25, .75), names = FALSE, type = 7)
    data.frame(group_type = typ, group = name, n = length(v), median = stats::median(v), q1 = qs[1], q3 = qs[2], iqr = qs[2]-qs[1], fraction_ge10 = mean(v >= 10), fraction_ge35 = mean(v >= 35))
  }))
}
sarc <- x[!is.na(x$project) & x$project %in% c("TCGA-SARC", "SARC"), , drop = FALSE]
write_table(rbind(summary_group(x, "project", "project"), summary_group(sarc, "histology", "SARC_histology")), "gi_by_cancer_type.tsv")
plt <- ggplot2::ggplot(x, ggplot2::aes(x = stats::reorder(project, GI, FUN = stats::median), y = log10(GI + 1))) +
  ggplot2::geom_boxplot(outlier.size = .3, na.rm = TRUE) + ggplot2::coord_flip() + ggplot2::theme_bw() +
  ggplot2::labs(x = "Project", y = "log10(GI + 1)", subtitle = plot_subtitle)
plot_save(plt, "gi_by_project.pdf", height = 10)
sarc_hist <- sarc[!is.na(sarc$histology), , drop = FALSE]
plt <- if (nrow(sarc_hist)) ggplot2::ggplot(sarc_hist, ggplot2::aes(x = histology, y = log10(GI+1))) + ggplot2::geom_boxplot(outlier.size=.5) + ggplot2::theme_bw() + ggplot2::labs(x="SARC histology", y="log10(GI + 1)", subtitle=plot_subtitle) else blank_plot("No SARC histology available")
plot_save(plt, "gi_by_sarc_histology.pdf")
for (metric in c("purity", "ploidy")) {
  complete <- is.finite(x[[metric]])
  plt <- if (any(complete)) ggplot2::ggplot(x[complete,,drop=FALSE], ggplot2::aes(x = .data[[metric]], y = log10(GI+1))) + ggplot2::geom_point(alpha=.4, size=.8) + ggplot2::theme_bw() + ggplot2::labs(x=metric, y="log10(GI + 1)", subtitle=plot_subtitle) else blank_plot(paste("No", metric, "available"))
  plot_save(plt, paste0("gi_vs_", metric, ".pdf"))
}
correlation <- function(column) {
  if (!column %in% names(x)) return(data.frame(comparator=column, n=0, spearman=NA_real_, status="column unavailable"))
  v <- suppressWarnings(as.numeric(x[[column]])); ok <- is.finite(v) & is.finite(x$GI)
  if (sum(ok) < 3 || length(unique(v[ok])) < 2 || length(unique(x$GI[ok])) < 2) return(data.frame(comparator=column,n=sum(ok),spearman=NA_real_,status="insufficient paired variation"))
  data.frame(comparator=column,n=sum(ok),spearman=unname(stats::cor(x$GI[ok],v[ok],method="spearman")),status="ok")
}
write_table(do.call(rbind,lapply(c("fraction_genome_altered","aneuploidy_score"),correlation)), "gi_comparators.tsv")

grid <- grep("^gi_(log2|log2_purity_adjusted|absolute_cn)_merge_(on|off)_minsize_", names(x), value=TRUE)
transitions <- do.call(rbind, lapply(grid, function(nm) {
  v <- suppressWarnings(as.numeric(x[[nm]])); alt <- category(v); ok <- !is.na(alt) & is.finite(v)
  data.frame(setting=nm,n_comparable=sum(ok),n_changed=sum(x$category[ok] != alt[ok]),
             fraction_changed=if (any(ok)) mean(x$category[ok] != alt[ok]) else NA_real_, n_missing=sum(!ok))
}))
if (is.null(transitions)) transitions <- data.frame(setting=character(), n_comparable=integer(), n_changed=integer(), fraction_changed=double(), n_missing=integer())
if (length(grid)) {
  comparable <- changed <- rep(FALSE, nrow(x))
  for (nm in grid) {
    v <- suppressWarnings(as.numeric(x[[nm]])); ok <- is.finite(v)
    comparable <- comparable | ok
    changed <- changed | (ok & !is.na(category(v)) & category(v) != x$category)
  }
  transitions <- rbind(transitions, data.frame(setting="ANY_AVAILABLE_SETTING", n_comparable=sum(comparable),
    n_changed=sum(changed), fraction_changed=if (any(comparable)) sum(changed)/sum(comparable) else NA_real_, n_missing=sum(!comparable)))
}
write_table(transitions, "gi_category_robustness.tsv")
transition_detail <- do.call(rbind,lapply(grid,function(nm){
  v <- suppressWarnings(as.numeric(x[[nm]])); alt <- category(v); ok <- !is.na(alt) & is.finite(v)
  if (!any(ok)) return(NULL)
  z <- as.data.frame(table(primary=x$category[ok],sensitivity=alt[ok]), stringsAsFactors=FALSE); z$setting <- nm; z
}))
if (is.null(transition_detail)) transition_detail <- data.frame(primary=character(), sensitivity=character(), Freq=integer(), setting=character())
write_table(transition_detail,"gi_category_transitions.tsv")

# Mutation status is taken only from explicitly supplied annotations: missing is not wild type.
genes <- c("TP53", "RB1", "CDKN2A", "CDKN2B", "PTEN", "NF1")
genotype <- do.call(rbind,lapply(genes,function(g){
  sources <- list(mutation=paste0(g,"_mutation"), copy_number=paste0(g,"_cn"), unspecified=if (g %in% names(x) && any(!is.na(x[[g]]) & nzchar(as.character(x[[g]])))) g else paste0(g,"_status"))
  do.call(rbind,lapply(names(sources), function(kind) {
    col <- sources[[kind]]
    if (!col %in% names(x)) return(data.frame(gene=g,annotation_type=kind,status="unavailable",n=0,median_gi=NA_real_,q1=NA_real_,q3=NA_real_))
    vals <- unique(stats::na.omit(as.character(x[[col]]))); vals <- vals[nzchar(vals)]
    if (!length(vals)) return(data.frame(gene=g,annotation_type=kind,status="unavailable",n=0,median_gi=NA_real_,q1=NA_real_,q3=NA_real_))
    do.call(rbind,lapply(vals,function(v){z <- x$GI[!is.na(x[[col]]) & as.character(x[[col]]) == v]; q <- stats::quantile(z,c(.25,.75),names=FALSE); data.frame(gene=g,annotation_type=kind,status=v,n=length(z),median_gi=stats::median(z),q1=q[1],q3=q[2])}))
  }))
}))
write_table(genotype,"gi_by_genotype.tsv")

# Outcome associations are exploratory: no cut-point or model selection by outcomes.
analysis_cfg <- config$analysis
if (is.null(analysis_cfg$min_cox_n) || is.null(analysis_cfg$min_cox_events)) stop("Cox minimums must be pre-specified in config")
minimum_n <- as.integer(analysis_cfg$min_cox_n)
minimum_events <- as.integer(analysis_cfg$min_cox_events)
if (is.na(minimum_n) || minimum_n < 1 || is.na(minimum_events) || minimum_events < 1) stop("Invalid Cox minimums")
coefs <- list(); model_status <- list()
add_status <- function(cohort, endpoint, model, n, events, status) {
  model_status[[length(model_status)+1]] <<- data.frame(cohort=cohort,endpoint=endpoint,model=model,n=n,events=events,status=status)
}
fit_one <- function(data, cohort, endpoint, model) {
  event_col <- endpoint; time_col <- paste0(endpoint,".time")
  needed <- c(event_col,time_col,"age","purity","histology")
  if (!all(needed %in% names(data))) {add_status(cohort,endpoint,model,0,0,paste("missing columns",paste(setdiff(needed,names(data)),collapse=","))); return(invisible(NULL))}
  d <- data
  for (col in c(event_col,time_col,"age","purity")) d[[col]] <- suppressWarnings(as.numeric(d[[col]]))
  ok <- is.finite(d[[time_col]]) & d[[time_col]] > 0 & is.finite(d[[event_col]]) & d[[event_col]] %in% c(0,1) & is.finite(d$age) & is.finite(d$purity) & d$purity > 0 & d$purity <= 1 & !is.na(d$histology) & nzchar(d$histology)
  d <- d[ok,,drop=FALSE]; events <- sum(d[[event_col]] == 1)
  if (nrow(d)<minimum_n || events<minimum_events) {add_status(cohort,endpoint,model,nrow(d),events,"insufficient patients or events"); return(invisible(NULL))}
  d$histology <- factor(d$histology)
  if (length(unique(d$age))<2 || length(unique(d$purity))<2 || (cohort=="SARC" && nlevels(d$histology)<2)) {add_status(cohort,endpoint,model,nrow(d),events,"adjustment covariate lacks variation"); return(invisible(NULL))}
  d$gi_term <- switch(model, log1p=log1p(d$GI), ge10=factor(d$GI >= 10), ge35=factor(d$GI >= 35), categories=factor(category(d$GI),levels=c("<10","10-<35",">=35")), quartiles={q <- unique(stats::quantile(d$GI,c(.25,.5,.75),names=FALSE)); if (length(q)!=3) rep(NA_character_,nrow(d)) else factor(findInterval(d$GI,q)+1L,levels=1:4)})
  if (anyNA(d$gi_term) || length(unique(d$gi_term)) < 2 || (model=="quartiles" && length(unique(d$gi_term)) != 4)) {add_status(cohort,endpoint,model,nrow(d),events,"GI grouping lacks variation or quartile boundaries are tied"); return(invisible(NULL))}
  if (model == "categories" && !any(category(d$GI) == "<10")) {add_status(cohort,endpoint,model,nrow(d),events,"reference category <10 absent"); return(invisible(NULL))}
  if (is.factor(d$gi_term)) d$gi_term <- droplevels(d$gi_term)
  formula <- if (cohort=="SARC") stats::as.formula(paste0("survival::Surv(`",time_col,"`, `",event_col,"`) ~ gi_term + age + histology + purity")) else stats::as.formula(paste0("survival::Surv(`",time_col,"`, `",event_col,"`) ~ gi_term + age + purity"))
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(survival::coxph(formula,data=d,ties="efron",singular.ok=FALSE),warning=function(w){warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")}),error=function(e)e)
  if (inherits(fit,"error")) {add_status(cohort,endpoint,model,nrow(d),events,paste("model error:",conditionMessage(fit))); return(invisible(NULL))}
  if (any(grepl("converg|infinite", warnings, ignore.case=TRUE))) {add_status(cohort,endpoint,model,nrow(d),events,paste("model did not converge:",paste(warnings,collapse="; "))); return(invisible(NULL))}
  sm <- summary(fit); z <- sm$coefficients; ci <- sm$conf.int
  if (!is.matrix(z) || any(!is.finite(z)) || any(!is.finite(ci))) {add_status(cohort,endpoint,model,nrow(d),events,"non-finite or singular estimates"); return(invisible(NULL))}
  coefs[[length(coefs)+1]] <<- data.frame(cohort=cohort,endpoint=endpoint,model=model,term=rownames(z),hazard_ratio=ci[,"exp(coef)"],lower_95=ci[,"lower .95"],upper_95=ci[,"upper .95"],p_value=z[,"Pr(>|z|)"],n=nrow(d),events=events,warning=paste(warnings,collapse="; "),row.names=NULL)
  add_status(cohort,endpoint,model,nrow(d),events,if(length(warnings)) paste("warning:",paste(warnings,collapse="; ")) else "ok")
}
uterine <- x[!is.na(x$project) & x$project %in% c("TCGA-UCS","UCS","TCGA-UCEC","UCEC") & !is.na(x$histology) & x$histology == "LMS",,drop=FALSE]
for (cohort in c("SARC","uterine_LMS")) for (endpoint in c("PFI","OS")) for (model in c("log1p","ge10","ge35","categories","quartiles")) fit_one(if(cohort=="SARC") sarc else uterine,cohort,endpoint,model)
if (!length(coefs)) cox <- data.frame(cohort=character(),endpoint=character(),model=character(),term=character(),hazard_ratio=double(),lower_95=double(),upper_95=double(),p_value=double(),n=integer(),events=integer(),warning=character()) else cox <- do.call(rbind,coefs)
write_table(cox,"gi_cox_models.tsv"); write_table(do.call(rbind,model_status),"gi_cox_status.tsv")

for (endpoint in c("PFI","OS")) {
  time <- paste0(endpoint,".time"); needed <- c(endpoint,time)
  plot <- blank_plot(paste(endpoint,"Kaplan-Meier unavailable: endpoint missing or insufficient observations"))
  if (all(needed %in% names(sarc))) {
    d <- sarc; d[[endpoint]] <- suppressWarnings(as.numeric(d[[endpoint]])); d[[time]] <- suppressWarnings(as.numeric(d[[time]]))
    d <- d[is.finite(d[[endpoint]]) & d[[endpoint]] %in% c(0,1) & is.finite(d[[time]]) & d[[time]]>0,,drop=FALSE]
    if(nrow(d)>=minimum_n && sum(d[[endpoint]]==1)>=minimum_events && length(unique(d$category))>=2) {
      d$category <- factor(d$category,levels=c("<10","10-<35",">=35"))
      fit <- survival::survfit(stats::as.formula(paste0("survival::Surv(`",time,"`, `",endpoint,"`) ~ category")),data=d)
      z <- summary(fit, censored=TRUE); lines <- data.frame(time=z$time,surv=z$surv,group=sub("^category=","",as.character(z$strata)))
      starts <- data.frame(time=0,surv=1,group=unique(lines$group)); lines <- rbind(starts,lines)
      plot <- ggplot2::ggplot(lines,ggplot2::aes(x=time,y=surv,colour=group)) + ggplot2::geom_step() + ggplot2::theme_bw() + ggplot2::labs(title=paste("TCGA-SARC",endpoint,"by GI category"),x="Time (days)",y="Survival probability",colour="GI",subtitle=paste("Exploratory; config SHA-256",config_hash))
    }
  }
  plot_save(plot,paste0("gi_km_sarc_",tolower(endpoint),".pdf"))
}
notes <- c("All results are exploratory associations in an observational cohort; no cut-points are tuned to outcomes.",
           "TCGA sarcomas are almost all malignant; this assesses prognosis within malignancy and cannot calibrate a benign/malignant cut-off.",
           if(nrow(uterine)) paste("Uterine LMS rows identifiable:",nrow(uterine),"; models adjust for age and purity; histology is constant.") else "Uterine LMS was not identifiable from supplied UCS/UCEC histology annotations.",
           "Cox models use complete cases; SARC models adjust for age, histology and purity, with Efron ties. Kaplan-Meier curves are unadjusted.",
           paste("Cox and Kaplan-Meier minima:",minimum_n,"patients and",minimum_events,"events. Quartile models are unavailable when boundaries are tied or any quartile empty."),
           "Gene status is accepted only when provided; an absent mutation or gene-level CN annotation is explicitly unavailable, never interpreted as wild type. Columns named GENE_mutation and GENE_cn are treated separately; GENE or GENE_status is unspecified.")
writeLines(c("# GI analysis notes", "", paste0("- ",notes), "", paste("Sample SHA-256:",sample_hash), paste("Config SHA-256:",config_hash)),file.path(out,"analysis_notes.md")); outputs <- c(outputs,"analysis_notes.md")
jsonlite::write_json(list(sample_sha256=sample_hash,config_sha256=config_hash,gate_sha256=sha256(opts[["--gate"]]),analysis_script_sha256=sha256("workflow/scripts/gi_analysis.R"),config=config,outputs=outputs,notes=notes),file.path(out,"analysis_provenance.json"),auto_unbox=TRUE,pretty=TRUE,null="null")
