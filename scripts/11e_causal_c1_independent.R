suppressPackageStartupMessages(library(survival))
script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))
out <- file.path(dirname(script), "..", "results", "tables", "causal")
x <- read.csv(file.path(out, "c1_cm025_analysis_set.csv"),fileEncoding="UTF-8-BOM")
y <- read.csv(file.path(out, "c1_cm025_outcomes_LOCKED.csv"),fileEncoding="UTF-8-BOM")
d <- merge(x, y, by="patient_id")
m <- coxph(Surv(os_m,os_event) ~ nivo*cd8+age_z+male+prior_tx+sample_met+strata(mskcc_int), data=d, ties="efron")
s <- summary(m)$coefficients["nivo:cd8",]
write.csv(data.frame(n=m$n,events=m$nevent,interaction_hr=unname(s[2]),p=unname(s[5]),
                     R=R.version.string,survival=as.character(packageVersion("survival")),grf=as.character(packageVersion("grf"))),
          file.path(out,"c1_independent_r_survival.csv"),row.names=FALSE)
