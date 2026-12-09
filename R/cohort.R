# Sourced by ett.R; all table access is through ricu.
library(data.table)
library(ricu)
required <- c("admissions", "patients", "icustays", "omr", "diagnoses_icd")
stopifnot(all(src_tbl_avail("miiv", required)))
read_table <- function(x) as.data.table(load_src(x, "miiv"))
ad <- read_table("admissions")
pt <- read_table("patients")
icu <- read_table("icustays")
stopifnot(!anyDuplicated(ad$hadm_id), !anyDuplicated(pt$subject_id),
          !anyDuplicated(icu$stay_id))
fwrite(data.table(table = c("admissions", "patients", "icustays"),
                 rows = c(nrow(ad), nrow(pt), nrow(icu))), "results/table_counts.csv")
setorder(icu, subject_id, intime, stay_id)
d <- icu[!duplicated(subject_id)]
d <- merge(d, ad, by = c("subject_id", "hadm_id"))
d <- merge(d, pt, by = "subject_id")
d[, age := pmin(90, anchor_age + as.integer(format(admittime, "%Y")) - anchor_year)]
d <- d[age >= 18 & intime >= admittime & intime <= dischtime]
d[, `:=`(sex = factor(gender), death = hospital_expire_flag,
         admission_date = as.IDate(admittime))]
flow <- data.table(step = "First adult ICU stay per patient", n = nrow(d))

omr <- read_table("omr")
fwrite(data.table(table = "omr", rows = nrow(omr)),
       "results/table_counts.csv", append = TRUE)
b <- omr[result_name == "BMI (kg/m2)",
         .(subject_id, bmi_date = as.IDate(chartdate),
           bmi = suppressWarnings(as.numeric(result_value)))]
b <- merge(b, d[, .(subject_id, admission_date)], by = "subject_id")
b <- b[bmi_date < admission_date & bmi_date >= admission_date - 365]
# Keep the latest date even if its measurement is invalid; do not cherry-pick older values.
b <- b[, .(bmi = median(bmi, na.rm = TRUE)), by = .(subject_id, bmi_date)]
setorder(b, subject_id, bmi_date)
b <- b[, .SD[.N], by = subject_id]
d <- merge(d, b, by = "subject_id", all.x = TRUE)
d[, bmi_days := as.integer(admission_date - bmi_date)]
d[, eligible_bmi := is.finite(bmi) & bmi >= 15 & bmi <= 60]
fwrite(d[, .(n = .N, mortality = mean(death, na.rm = TRUE),
              mean_age = mean(age), female = mean(sex == "F")), by = eligible_bmi],
       "results/bmi_selection.csv")
fwrite(data.table(variable = c("bmi_prior_365d", "age", "sex", "death", "admission_type"),
                 missing = c(sum(!is.finite(d$bmi)), sum(is.na(d$age)),
                             sum(is.na(d$sex)), sum(is.na(d$death)),
                             sum(is.na(d$admission_type))), denominator = nrow(d)),
       "results/missingness.csv")
flow <- rbind(flow, data.table(step = "BMI recorded in prior 365 days", n = sum(is.finite(d$bmi))),
              data.table(step = "BMI between 15 and 60", n = sum(d$eligible_bmi)))
d <- d[eligible_bmi & bmi > 18.5 & !is.na(death) & !is.na(sex)]
d[, X := as.integer(bmi > 25)]
stopifnot(all(d$death %in% 0:1), all(d$bmi_date < d$admission_date))

# Only hospital diagnoses from discharges strictly before the BMI measurement.
prior <- merge(ad[, .(subject_id, hadm_id, discharge_date = as.IDate(dischtime))],
               d[, .(subject_id, bmi_date)], by = "subject_id", allow.cartesian = TRUE)
prior <- prior[discharge_date < bmi_date]
dx <- read_table("diagnoses_icd")
fwrite(data.table(table = "diagnoses_icd", rows = nrow(dx)),
       "results/table_counts.csv", append = TRUE)
dx <- merge(dx, prior[, .(subject_id, hadm_id)], by = c("subject_id", "hadm_id"))
domains <- rbindlist(lapply(c(9L, 10L), function(v) {
  x <- dx[icd_version == v]
  if (!nrow(x)) return(NULL)
  as.data.table(comorbidity::comorbidity(x, id = "subject_id", code = "icd_code",
      map = paste0("charlson_icd", v, "_quan"), assign0 = FALSE, labelled = FALSE))
}))
domains <- domains[, lapply(.SD, max), by = subject_id]
domains[, cci := mi + chf + pvd + cevd + dementia + cpd + rheumd + pud +
          pmax(mld, 3 * msld) + pmax(diab, 2 * diabwc) +
          pmax(2 * canc, 6 * metacanc) + 2 * hp + 2 * rend + 6 * aids]
d <- merge(d, domains[, .(subject_id, cci)], by = "subject_id", all.x = TRUE)
d[, history := as.integer(subject_id %in% dx$subject_id)]
# Zero denotes no documented condition, not verified absence of illness.
d[is.na(cci), cci := 0]
d[, age_group := factor(ifelse(age < 65, "18-64", "65+"), levels = c("18-64", "65+"))]
# Admission type is recorded after BMI (post-exposure): used only for descriptive subgroups.
admission_groups <- list(
  `Emergency/urgent` = c("EW EMER.", "DIRECT EMER.", "URGENT"),
  `Surgical/elective` = c("SURGICAL SAME DAY ADMISSION", "ELECTIVE"),
  Observation = c("OBSERVATION ADMIT", "EU OBSERVATION", "DIRECT OBSERVATION", "AMBULATORY OBSERVATION"))
d[, admission_group := NA_character_]
for (g in names(admission_groups)) d[admission_type %in% admission_groups[[g]], admission_group := g]
stopifnot(!anyNA(d$admission_group))
fwrite(d[, .(n = .N, deaths = sum(death)), by = .(admission_group, admission_type)],
       "results/admission_counts.csv")
flow <- rbind(flow, data.table(step = "Binary analysis cohort (BMI >18.5, complete sex and outcome)", n = nrow(d)))
fwrite(flow, "results/cohort_flow.csv")
fwrite(d[, .(n = .N, deaths = sum(death), mortality = mean(death),
              bmi_mean = mean(bmi), bmi_sd = sd(bmi), prior_history = mean(history),
              median_bmi_days = median(bmi_days)), by = .(age_group, sex)],
       "results/cohort_summary.csv")
stopifnot(!anyDuplicated(d$subject_id), nrow(d) > 100,
          !anyNA(d[, .(bmi, age, sex, death, cci, history)]))
