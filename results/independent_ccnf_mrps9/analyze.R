# Run from this result directory after the pinned counts and sample map are prepared.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
    invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages(library(edgeR))
options(stringsAsFactors = FALSE)
write_table <- function(x, name) {
    write.csv(x, file = paste0(name, ".csv"), quote = TRUE, row.names = FALSE,
              na = "", fileEncoding = "UTF-8")
}
logfile <- "model_run.txt"
capture.output(sessionInfo(), file = logfile)
note <- function(...) cat(..., "\n", file = logfile, append = TRUE)

samples <- read.csv("samples.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
dd <- read.delim(gzfile("inputs/guide_counts.tsv.gz"), check.names = FALSE,
                 stringsAsFactors = FALSE, na.strings = "")
stopifnot(all(c("sample", "group", "environment", "round", "replicate", "control_sample") %in%
              colnames(samples)), all(c("guide", "gene") %in% colnames(dd)),
          !anyDuplicated(samples$sample), !anyDuplicated(dd$guide),
          all(samples$sample %in% colnames(dd)))
counts <- as.matrix(dd[, samples$sample, drop = FALSE])
rownames(counts) <- dd$guide
stopifnot(all(is.finite(counts)), all(counts == round(counts)), all(counts >= 0))
neutral <- grepl("^CTRL[0-9]+$", dd$gene)
mapped <- !is.na(dd$gene) & nzchar(dd$gene) & !neutral
gene_counts <- rowsum(counts[mapped, , drop = FALSE], dd$gene[mapped])
targets <- c("CCNF", "MRPS9")
reference <- c("IFNGR1","IFNGR2","JAK1","JAK2","TNFRSF1A")
sample_qc <- data.frame(sample = colnames(counts), reads = colSums(counts),
                guides = nrow(counts), zero_guides = colSums(counts == 0),
                zero_fraction = colMeans(counts == 0),
                median_guide_count = apply(counts, 2, median))
write_table(sample_qc, "qc_samples")
mapping_file <- "inputs/guide_mapping.csv"
if (file.exists(mapping_file)) {
    gd_map <- read.csv(mapping_file, check.names=FALSE, fileEncoding="UTF-8-BOM")
    gd_map <- gd_map[match(dd$guide,gd_map$guide), ]
    stopifnot(identical(as.character(gd_map$guide), as.character(dd$guide)))
    idx <- dd$gene %in% targets | gd_map$gene_s7 %in% targets | gd_map$gene_reference %in% targets
    write_table(cbind(gd_map[idx, ], dd[idx, samples$sample]), "target_guide_counts")
} else {
    write_table(dd[dd$gene %in% targets, c("guide","gene",samples$sample)], "target_guide_counts")
}
note("supplied guides", nrow(dd), "unique assigned gene rows", nrow(gene_counts),
     "non-targeting guides", sum(neutral), "unassigned guides", sum(!mapped & !neutral))
# A preliminary genome-wide QC independent of which of the genes are the study targets.
all_logcpm <- cpm(counts, log = TRUE, prior.count = 0.5)
qc_cor <- cor(all_logcpm)
write_table(data.frame(sample = rownames(qc_cor), qc_cor, check.names = FALSE),
            "qc_library_correlation")

make_fit <- function(s, label, unpaired_ifn=FALSE) {
    # The source names matched cultured pairs separately within IFN, TNF, or each T-cell round.
    s$block <- paste(s$environment, s$replicate, sep = "_")
    s$treated <- s$group != "CTRL"
    pairs <- split(s, s$block)
    for (p in pairs) {
        stopifnot(nrow(p) == 2L, sum(p$treated) == 1L,
                  identical(p$control_sample[p$treated], p$sample[!p$treated]))
    }
    if (unpaired_ifn) s$block[s$environment == "IFN"] <- "IFN_unpaired"
    pair_effects <- model.matrix(~ 0 + factor(s$block))
    colnames(pair_effects) <- paste0("block_", levels(factor(s$block)))
    envs <- unique(s$environment)
    treatments <- do.call(cbind, lapply(envs, function(x) as.integer(s$treated & s$environment == x)))
    colnames(treatments) <- envs
    design <- cbind(pair_effects, treatments)
    rownames(design) <- s$sample
    stopifnot(qr(design)$rank == ncol(design), nrow(design) > ncol(design))
    write_table(data.frame(sample = s$sample, design), paste0("design_", label))
    d <- DGEList(gene_counts[,s$sample, drop = FALSE])
    keep <- filterByExpr(d, group = interaction(s$environment, s$treated, drop = TRUE),
                         min.count = 10, min.total.count = 15)
    d <- normLibSizes(d[keep, , keep.lib.sizes = FALSE], method = "TMM")
    f <- glmQLFit(d, design, robust = TRUE)
    lib_eff <- with(d$samples, lib.size * norm.factors)
    names(lib_eff) <- s$sample
    write_table(data.frame(sample = s$sample, d$samples,
                           effective_lib_size = lib_eff), paste0("normalization_", label))
    note(label, "tested genes", sum(keep), "input genes", length(keep), "observations",
         nrow(design), "parameters", ncol(design), "ordinary residual df",
         nrow(design)-ncol(design), "edgeR NB dispersion", signif(f$dispersion[1L], 6))
    list(fit=f, s=s, envs=envs, keep=keep, lib=lib_eff, label=label)
}

# With nuisance coefficients optimized, invert the same QL F statistic at an arbitrary
# contrast value. QR supplies an orthonormal basis for the null parameter space.
profile_interval <- function(fit, contrast, gene, test) {
    g <- match(gene, rownames(fit))
    x <- fit$design
    y <- fit$counts[g, , drop = FALSE]
    disp <- rep_len(fit$dispersion, nrow(fit))[g] / fit$average.ql.dispersion
    d0 <- x %*% qr.Q(qr(matrix(contrast, ncol=1L)), complete=TRUE)[,-1L,drop=FALSE]
    direction <- drop(x %*% contrast) / sum(contrast^2) * log(2)
    fitted_offset <- as.matrix(fit$offset)[g,,drop=FALSE]
    F_at <- function(theta) {
        constrained <- glmFit(y, design=d0, offset=fitted_offset+direction*theta,
                              dispersion=disp, prior.count=0)
        max(0, (constrained$deviance-fit$deviance[g])/fit$s2.post[g])
    }
    zero_check <- abs(F_at(0) - test$table$F[g])
    stopifnot(is.finite(zero_check), zero_check < 1e-4 * (1 + abs(test$table$F[g])))
    cutoff <- qf(.95, 1, test$df.total[g])
    center <- sum(fit$unshrunk.coefficients[g, ] * contrast)/log(2)
    objective <- function(t) F_at(t)-cutoff
    boundary <- function(sign) {
        step <- 1
        while (objective(center + sign*step) < 0 && step < 64) step <- 2*step
        if (objective(center+sign*step) < 0) return(sign*Inf)
        uniroot(objective, sort(c(center, center+sign*step)), tol=1e-6)$root
    }
    c(low=boundary(-1), high=boundary(1))
}
model_contrast <- function(obj, cn, genes) {
    f <- obj$fit
    test <- glmQLFTest(f, contrast=cn)
    rows <- lapply(genes, function(gene) {
        if (!gene %in% rownames(f)) {
            return(data.frame(gene, log2FC=NA_real_, ci_low=NA_real_, ci_high=NA_real_,
                              p_two_sided=NA_real_, passed_filter=FALSE))
        }
        interval <- profile_interval(f, cn, gene, test)
        data.frame(gene, log2FC=test$table[gene,"logFC"], ci_low=unname(interval[1]),
                   ci_high=unname(interval[2]), p_two_sided=test$table[gene,"PValue"],
                   passed_filter=TRUE)
    })
    do.call(rbind, rows)
}

# Descriptive normalized pair differences, used to check guide/replicate stability.
pair_qc <- function(obj, env) {
    s <- subset(obj$s, environment == env & treated)
    rep_guide <- list()
    rep_gene <- list()
    control_summary <- list()
    all_deltas <- list()
    for (i in seq_len(nrow(s))) {
        t <- s$sample[i]
        ct <- s$control_sample[i]
        lib <- obj$lib
        logratio <- function(m) log2((m[,t]/lib[t] + 0.5/mean(lib)) /
                                      (m[,ct]/lib[ct] + 0.5/mean(lib)))
        delta <- logratio(counts)
        all_deltas[[s$replicate[i]]] <- delta
        take <- dd$gene %in% targets
        common <- data.frame(fit=obj$label, environment=env, replicate=s$replicate[i],
                             treated_sample=t, control_sample=ct)
        rep_guide[[i]] <- cbind(common, data.frame(gene=dd$gene[take],guide=dd$guide[take],
                         treated_reads=counts[take,t],control_reads=counts[take,ct],
                         log2_ratio=unname(delta[take])), row.names=NULL)
        observed <- intersect(targets,rownames(gene_counts))
        rep_gene[[i]] <- cbind(common, data.frame(gene=observed,
                          treated_reads=gene_counts[observed,t],
                          control_reads=gene_counts[observed,ct],
                          log2_ratio=unname(logratio(gene_counts)[observed])), row.names=NULL)
        if (any(neutral)) {
            z <- delta[neutral]
            control_summary[[i]] <- cbind(common, n_guides=length(z), median=median(z),
                    quantile_05=unname(quantile(z,.05)),quantile_95=unname(quantile(z,.95)),
                    fraction_positive=mean(z>0))
        }
    }
    d <- do.call(cbind, all_deltas)
    stopifnot(ncol(d)==2L)
    corr <- data.frame(fit=obj$label, environment=env,
                       pearson_logratio=cor(d[,1],d[,2]), spearman_logratio=cor(d[,1],d[,2],method="spearman"))
    list(guide=do.call(rbind,rep_guide), gene=do.call(rbind,rep_gene),
         neutral=do.call(rbind,control_summary), cor=corr)
}

sample_groups <- samples[samples$environment %in% c("IFN","TNF","Tcell"), ]
primary <- make_fit(subset(sample_groups, environment != "Tcell" | round == 1), "primary")
second <- make_fit(subset(sample_groups, environment == "Tcell" & round == 2), "round2")
sets <- list(primary, second)
all_contrasts <- list()
guides <- list()
cultures <- list()
neutral_qc <- list()
contrast_qc <- list()
for (obj in sets) {
    for (env in obj$envs) {
        cn <- setNames(numeric(ncol(obj$fit$design)), colnames(obj$fit$design))
        cn[env] <- 1
        genes <- if (env=="TNF") c(targets,"TNFRSF1A") else if (env=="IFN")
            c("CCNF",setdiff(reference,"TNFRSF1A")) else "MRPS9"
        key <- paste(obj$label,env,sep="_")
        all_contrasts[[key]] <- cbind(fit=obj$label,environment=env,model_contrast(obj,cn,genes))
        qc <- pair_qc(obj, env)
        guides[[key]] <- qc$guide
        cultures[[key]] <- qc$gene
        neutral_qc[[key]] <- qc$neutral
        contrast_qc[[key]] <- qc$cor
    }
}
tab <- do.call(rbind,all_contrasts)
guide_tab <- do.call(rbind,guides)
cult_tab <- do.call(rbind,cultures)
write_table(guide_tab,"guide_paired_trends")
write_table(cult_tab,"culture_paired_trends")
write_table(do.call(rbind,neutral_qc),"qc_neutral")
write_table(do.call(rbind,contrast_qc),"qc_replicate_effects")
write_table(subset(tab, gene %in% reference),"qc_reference")

effects <- subset(tab, gene %in% targets)
effects$model <- "CRC-09"
effects$source <- "Watterson et al., Table S7 / ERP171215"
effects$scale <- "log2(treatment/matched control), TMM, edgeR QL"
effects$interval_method <- "95% profile QL F inversion, pointwise"
effects$expected_sign <- ifelse(effects$environment=="TNF", -1L, 1L)
effects$both_cultures_same_sign <- FALSE
effects$both_guides_same_sign <- FALSE
effects$all_guide_culture_signs_agree <- FALSE
effects$above_control_floor <- FALSE
for (i in seq_len(nrow(effects))) {
    e <- effects[i, ]
    gd <- subset(guide_tab, fit==e$fit & gene==e$gene & environment==e$environment)
    cu <- subset(cult_tab, fit==e$fit & gene==e$gene & environment==e$environment)
    sgn <- sign(e$log2FC)
    if (nrow(gd) && is.finite(sgn)) {
        by_guide <- tapply(gd$log2_ratio, gd$guide, mean)
        effects$both_guides_same_sign[i] <- length(by_guide)>=2 && all(sign(by_guide)==sgn)
        effects$both_cultures_same_sign[i] <- nrow(cu)>=2 && all(sign(cu$log2_ratio)==sgn)
        effects$all_guide_culture_signs_agree[i] <- length(by_guide)>=2 && nrow(cu)>=2 && all(sign(gd$log2_ratio)==sgn)
    }
    effects$above_control_floor[i] <- any(gd$control_reads >= 10)
}
effects$testable <- effects$passed_filter & effects$above_control_floor
effects$missing_reason <- ifelse(!effects$passed_filter, "absent or failed filterByExpr",
                                 ifelse(!effects$above_control_floor,"all control guide counts < 10",""))
effects$p_direction_conservative <- with(effects,ifelse(!testable,NA_real_,
                             ifelse(sign(log2FC)==expected_sign,p_two_sided,1)))
a <- read.csv("author_crosscheck.csv",check.names=FALSE,fileEncoding="UTF-8-BOM")
a <- subset(a,replicate=="A_B" & gene %in% targets)
keys <- function(g,e,r) paste(g,e,r,sep="/")
idx <- match(keys(effects$gene,effects$environment,ifelse(effects$fit=="round2",2,1)),
             keys(a$gene,a$environment,a$round))
stopifnot(!anyNA(idx))
effects$author_mageck_lfc <- a$author_lfc[idx]
effects$author_sign_agrees <- with(effects, sign(log2FC) == sign(author_mageck_lfc))
effects <- effects[order(effects$gene, -effects$expected_sign), ]
write_table(subset(effects, fit=="primary"),"effects")
write_table(subset(effects, fit=="round2"),"effects_round2")

difference <- setNames(numeric(ncol(primary$fit$design)), colnames(primary$fit$design))
difference[c("IFN","TNF")] <- c(1,-1)
write_table(cbind(comparison="(IFN - own CTRL) - (TNF - own CTRL)",model_contrast(primary,difference,"CCNF")),
            "comparable_contrast")
primary_effects <- subset(effects, fit=="primary")
v <- do.call(rbind,lapply(targets,function(g) {
    e <- subset(primary_effects, gene==g)
    stopifnot(nrow(e)==2L)
    joint <- if(all(e$testable)) max(e$p_direction_conservative) else NA_real_
    data.frame(gene=g, joint_p=joint, holm_p=NA_real_, verdict=NA_character_)
}))
v$holm_p <- p.adjust(v$joint_p, "holm", n=2)
for (i in seq_len(nrow(v))) {
    e <- subset(primary_effects, gene==v$gene[i])
    stable <- e$both_cultures_same_sign & e$both_guides_same_sign
    opposite <- (e$expected_sign > 0 & e$ci_high < 0) | (e$expected_sign < 0 & e$ci_low > 0)
    v$verdict[i] <- if(sum(e$testable)==1) "one_side_only" else if(!all(e$testable))
        "unassessable" else if(any(stable & opposite)) "inconsistent" else if(
        all(sign(e$log2FC)==e$expected_sign)) {
            if(v$holm_p[i]<.05 && all(stable)) "supported" else "direction_only"
        } else "inconclusive"
}
v$verdict_zh <- unname(c(direction_only="主分析两侧方向吻合，证据仍弱",
    inconclusive="尚无定论", inconsistent="在该模型中与预测不符",
    supported="在这个独立模型中支持反转", one_side_only="仅一侧可评估",
    unassessable="无法判断")[v$verdict])
v$author_disagrees_in <- vapply(v$gene,function(g) {
    x <- subset(primary_effects,gene==g & !author_sign_agrees)
    paste(x$environment,collapse="|")
},character(1))
v$limitation_zh <- vapply(v$gene, function(g) {
    if (g=="CCNF") {
        e <- subset(primary_effects,gene==g & environment=="IFN")
        return(sprintf("IFN 富集由一条引导驱动，作者按另一算法得到 %+.3f；两侧区间均跨零。",e$author_mageck_lfc))
    }
    "第一轮 T 细胞侧的两条引导在两次培养间各自改变方向，TNF 的一次培养接近零；两侧区间均跨零。"
}, character(1))
write_table(v,"verdicts")

# S1 QC and the count workbook disagree on IFN CTRL A/B totals. Leave the two IFN
# control identities interchangeable in one sensitivity and ignore IFN pairs in the other.
sens_samples <- primary$s
ifn_controls <- which(sens_samples$environment=="IFN" & sens_samples$group=="CTRL")
stopifnot(length(ifn_controls)==2L)
sens_samples$replicate[ifn_controls] <- rev(sens_samples$replicate[ifn_controls])
ifn_treated <- which(sens_samples$environment=="IFN" & sens_samples$group!="CTRL")
sens_samples$control_sample[ifn_treated] <- sens_samples$sample[ifn_controls][match(
    sens_samples$replicate[ifn_treated], sens_samples$replicate[ifn_controls])]
sens_models <- list(make_fit(sens_samples,"IFN_controls_swapped"),
                    make_fit(primary$s,"IFN_unpaired",unpaired_ifn=TRUE))
sensitivity <- list()
for (m in sens_models) {
    for (env in m$envs) {
        cn <- setNames(numeric(ncol(m$fit$design)),colnames(m$fit$design)); cn[env] <- 1
        gs <- if (env=="TNF") targets else if (env=="IFN") "CCNF" else "MRPS9"
        sres <- model_contrast(m,cn,gs)
        sensitivity[[paste(m$label,env)]] <- cbind(model=m$label,environment=env,sres)
    }
    cn <- setNames(numeric(ncol(m$fit$design)),colnames(m$fit$design)); cn[c("IFN","TNF")] <- c(1,-1)
    sensitivity[[paste(m$label,"difference")]] <- cbind(model=m$label,environment="IFN_minus_TNF",
                                                        model_contrast(m,cn,"CCNF"))
}
write_table(do.call(rbind,sensitivity),"sensitivity_IFN_controls")

