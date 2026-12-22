rm(list = ls())

#Edit working directory file path 
setwd("path/to/NHANES/files")
library(haven)
library(dplyr)
library(survey)
library(purrr)
library(tibble)

#DATA CLEANING
#Import data
CBC <- read_xpt("CBC_L.xpt")
Fertin <- read_xpt("FERTIN_L.xpt")
HSCRP <- read_xpt("HSCRP_L.xpt")
TFR <- read_xpt("TFR_L.xpt")
Dem <- read_xpt("DEMO_L.xpt")
Fast <- read_xpt("FASTQX_L.xpt")
#Merge data
#Retain WTPH2YR (weight) for CBC dataset & remove copies from other lab datasets
merged <- Dem %>%
  left_join(CBC, by = "SEQN") %>%
  left_join(Fertin %>% select(-any_of("WTPH2YR")), by = "SEQN") %>%
  left_join(HSCRP %>% select(-any_of("WTPH2YR")), by = "SEQN") %>%
  left_join(Fast, by = "SEQN") %>%
  left_join(TFR %>% select(-any_of("WTPH2YR")), by = "SEQN")
#Check only one weight variable survived the merge = WTPH2YR
names(merged)[grepl("WTPH2YR", names(merged))]

#FLOW CHART (Figure 1)
#Females aged 20-44
women_age <- merged %>%
  filter(
    RIAGENDR == 2,
    RIDAGEYR >= 20,
    RIDAGEYR <= 44
  )
#Nonpregnant females aged 20-44 (RIDEXPRG: 1 = pregnant, 2 = not pregnant, 3 = cannot ascertain)
women_npreg_age <- women_age %>%
  filter(RIDEXPRG == 2)
#Missing >=1 of the 4 required labs
missing_lab <- is.na(women_npreg_age$LBXFER) | is.na(women_npreg_age$LBXTFR) |
  is.na(women_npreg_age$LBXHSCRP) | is.na(women_npreg_age$LBXHGB)
#Every box of the flow chart in one tibble
#Expected: 11933, 5575, 4855, 1503, 41, 397, 369, 20, 1065, 91, 974
flow_chart <- tibble(
  Step = c(
    "All NHANES participants",
    "Excluded: males",
    "Excluded: females <20 or >44 years",
    "Females aged 20-44",
    "Excluded: pregnant (RIDEXPRG = 1)",
    "Excluded: pregnancy status not ascertained (RIDEXPRG = 3)",
    "  of whom interview-only, never examined (RIDSTATR = 1)",
    "  of whom had a ferritin result",
    "Nonpregnant females aged 20-44",
    "Excluded: missing >=1 of ferritin, sTfR, hs-CRP, Hb",
    "Final analytic sample"
  ),
  N = c(
    nrow(merged),
    sum(merged$RIAGENDR == 1),
    sum(merged$RIAGENDR == 2 & !(merged$RIDAGEYR >= 20 & merged$RIDAGEYR <= 44)),
    nrow(women_age),
    sum(women_age$RIDEXPRG == 1),
    sum(women_age$RIDEXPRG == 3),
    sum(women_age$RIDEXPRG == 3 & women_age$RIDSTATR == 1),
    sum(women_age$RIDEXPRG == 3 & !is.na(women_age$LBXFER)),
    nrow(women_npreg_age),
    sum(missing_lab),
    sum(!missing_lab)
  )
)
print(flow_chart, width = Inf)
#Ferritin & sTfR are missing for the same 83 women
table(
  Ferritin_missing = is.na(women_npreg_age$LBXFER),
  sTfR_missing = is.na(women_npreg_age$LBXTFR)
)
#Breakdown of the 91 missing labs (57 missing all four, 26 missing ferritin/sTfR/CRP, 5 CRP only, 3 Hb only)
women_npreg_age %>%
  filter(missing_lab) %>%
  count(
    Ferritin_sTfR_missing = is.na(LBXFER),
    CRP_missing = is.na(LBXHSCRP),
    Hb_missing = is.na(LBXHGB)
  )

#SURVEY DESIGN
#Build design on all participants with valid phlebotomy weights, then subset to analytic domain
#Subsetting after the design is built keeps the full strata/PSU structure for correct variances
nhanes_design_full <- svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTPH2YR,
  nest = TRUE,
  data = merged %>%
    filter(
      !is.na(WTPH2YR),
      WTPH2YR > 0,
      !is.na(SDMVSTRA),
      !is.na(SDMVPSU)
    )
)
#Define analytic population = nonpregnant females 20-44 with all 4 lab measures
nhanes_design_full <- update(
  nhanes_design_full,
  eligible = (
    RIAGENDR == 2 &
      RIDAGEYR >= 20 &
      RIDAGEYR <= 44 &
      RIDEXPRG == 2 &
      !is.na(LBXFER) &
      !is.na(LBXTFR) &
      !is.na(LBXHSCRP) &
      !is.na(LBXHGB)
  )
)
#Create analytic survey domain
nhanes_design <- subset(nhanes_design_full, eligible %in% TRUE)
#Check sample size = 974
nrow(nhanes_design$variables)
#Check weights (none missing or zero)
summary(weights(nhanes_design))
#Design degrees of freedom = 15 (used for all t-based CIs below)
degf(nhanes_design)
df_design <- degf(nhanes_design)

#DEFINE 5 PHENOTYPES + ANALYSIS VARIABLES
#1 = has phenotype
#0 = does not have phenotype
nhanes_design <- update(
  nhanes_design,
  #Phenotype 1: Hemoglobin-defined anemia
  phenotype1 = as.integer(LBXHGB < 12.0),
  #Phenotype 2: WHO ferritin threshold
  phenotype2 = as.integer(LBXFER < 15),
  #Phenotype 3: Physiologic ferritin threshold
  phenotype3 = as.integer(LBXFER < 25),
  #Phenotype 4: WHO inflammation-adjusted ferritin threshold using CRP alone
  phenotype4 = as.integer(
    (LBXHSCRP <= 5 & LBXFER < 15) |
      (LBXHSCRP > 5 & LBXFER < 70)
  ),
  #Phenotype 5: Ferritin deficiency OR elevated sTfR (97.5th percentile cutoff, NHANES lab manual)
  phenotype5 = as.integer(LBXFER < 15 | LBXTFR > 5.33),
  #Inflammation indicator, same CRP cutoff used in phenotype 4
  inflamed = factor(
    ifelse(LBXHSCRP > 5, "CRP > 5 mg/L", "CRP <= 5 mg/L"),
    levels = c("CRP <= 5 mg/L", "CRP > 5 mg/L")
  ),
  #Elevated sTfR on its own
  elevated_sTfR = as.integer(LBXTFR > 5.33),
  #Fasting time in hours
  fasting_hours = PHAFSTHR + PHAFSTMN / 60,
  fasting_category = factor(
    ifelse(PHAFSTHR + PHAFSTMN / 60 < 8, "<8 hours", "8+ hours"),
    levels = c("<8 hours", "8+ hours")
  ),
  #Exam session: 0 = morning, 1 = afternoon/evening
  exam_session = factor(
    PHDSESNZ,
    levels = c(0, 1),
    labels = c("Morning", "Afternoon/evening")
  ),
  age_group = cut(
    RIDAGEYR,
    breaks = c(20, 30, 40, 45),
    labels = c("20-29", "30-39", "40-44"),
    right = FALSE
  )
)
phenotypes <- paste0("phenotype", 1:5)
#Check phenotype counts = 144, 118, 251, 251, 137
colSums(nhanes_design$variables[phenotypes])
#Check missing phenotype classifications = none missing
colSums(is.na(nhanes_design$variables[phenotypes]))
#Verify phenotype nesting (all 3 should be zero)
#Ferritin <15 should also satisfy ferritin <25
sum(nhanes_design$variables$phenotype2 == 1 & nhanes_design$variables$phenotype3 == 0)
#Ferritin <15 should also satisfy ferritin + CRP
sum(nhanes_design$variables$phenotype2 == 1 & nhanes_design$variables$phenotype4 == 0)
#Ferritin <15 should also satisfy ferritin + sTfR
sum(nhanes_design$variables$phenotype2 == 1 & nhanes_design$variables$phenotype5 == 0)

#TABLE 1: SAMPLE CHARACTERISTICS
#Race/ethnicity labels (RIDRETH3 codes: 1, 2, 3, 4, 6, 7)
nhanes_design <- update(
  nhanes_design,
  race_eth = factor(
    RIDRETH3,
    levels = c(1, 2, 3, 4, 6, 7),
    labels = c("Mexican American", "Other Hispanic", "Non-Hispanic White",
               "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial")
  )
)
#Function for a section header row
header_row <- function(label) {
  tibble(Characteristic = label, n = "", Value = "")
}
#Function for categorical variables: one indented row per level, unweighted n & weighted %
#labels = display names for each level, in level order
cat_rows <- function(var, labels) {
  n_unw <- table(nhanes_design$variables[[var]])
  est <- svymean(as.formula(paste0("~", var)), nhanes_design, na.rm = TRUE)
  tibble(
    Characteristic = paste0("  ", labels),
    n = format(as.integer(n_unw), big.mark = ",", trim = TRUE),
    Value = sprintf("%.1f", 100 * as.numeric(coef(est)))
  )
}
#Function for continuous variables: one indented row, unweighted n & weighted median (IQR)
#digits = decimals (sTfR & CRP need 2, the rest 1)
cont_row <- function(var, label, digits = 1) {
  q <- svyquantile(
    as.formula(paste0("~", var)),
    nhanes_design,
    quantiles = c(0.25, 0.50, 0.75),
    ci = FALSE,
    na.rm = TRUE
  )[[1]]
  f <- paste0("%.", digits, "f")
  tibble(
    Characteristic = paste0("  ", label),
    n = format(sum(!is.na(nhanes_design$variables[[var]])), big.mark = ",", trim = TRUE),
    Value = paste0(sprintf(f, q[2]), " (", sprintf(f, q[1]), "\u2013", sprintf(f, q[3]), ")")
  )
}
#Weighted mean age & 95% CI = 32.5 (31.7-33.2)
age_mean <- svymean(~RIDAGEYR, nhanes_design)
age_ci <- confint(age_mean, df = df_design)
#Build Table 1 top to bottom
table1 <- bind_rows(
  tibble(
    Characteristic = "Age, years, mean (95% CI)",
    n = format(nrow(nhanes_design$variables), big.mark = ",", trim = TRUE),
    Value = sprintf("%.1f (%.1f\u2013%.1f)", coef(age_mean), age_ci[1], age_ci[2])
  ),
  header_row("Age group, years, %"),
  cat_rows("age_group", c("20\u201329", "30\u201339", "40\u201344")),
  header_row("Race and ethnicity, %"),
  cat_rows("race_eth", levels(nhanes_design$variables$race_eth)),
  header_row("Laboratory measures, median (IQR)"),
  cont_row("LBXHGB", "Hemoglobin, g/dL", 1),
  cont_row("LBXFER", "Ferritin, \u00b5g/L", 1),
  cont_row("LBXTFR", "sTfR, mg/L", 2),
  cont_row("LBXHSCRP", "hs-CRP, mg/L", 2),
  header_row("Inflammation, %"),
  cat_rows("inflamed", c("hs-CRP \u22645 mg/L", "hs-CRP >5 mg/L")),
  header_row("Collection conditions"),
  cont_row("fasting_hours", "Fasting duration, hours, median (IQR)", 1),
  cat_rows("fasting_category", c("Fasted <8 hours, %", "Fasted \u22658 hours, %")),
  cat_rows("exam_session", c("Morning session, %", "Afternoon or evening session, %"))
)
names(table1) <- c("Characteristic", "Unweighted n", "Weighted value")
print(table1, n = Inf, width = Inf)
#write.table(table1, "Table1.txt", sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")

#TABLE 2: SURVEY-WEIGHTED PREVALENCE BY PHENOTYPE
prevalence <- svymean(
  ~phenotype1 + phenotype2 + phenotype3 + phenotype4 + phenotype5,
  design = nhanes_design,
  na.rm = TRUE
)
prevalence_ci <- confint(prevalence, df = df_design)
table2 <- tibble(
  Phenotype = c("P1 Hemoglobin only", "P2 Ferritin, epidemiologic", "P3 Ferritin, physiologic",
                "P4 Ferritin + CRP", "P5 Ferritin + sTfR"),
  Rule = c("Hb <12.0 g/dL", "Ferritin <15", "Ferritin <25",
           "Ferritin <15 if CRP <=5; <70 if CRP >5", "Ferritin <15 or sTfR >5.33"),
  N_positive = as.integer(colSums(nhanes_design$variables[phenotypes])),
  Prevalence = round(100 * as.numeric(coef(prevalence)), 1),
  CI_Lower = round(100 * prevalence_ci[, 1], 1),
  CI_Upper = round(100 * prevalence_ci[, 2], 1)
)
print(table2, width = Inf)
#Elevated sTfR alone = 8.5% (6.2-10.7)
stfr <- svymean(~elevated_sTfR, nhanes_design)
stfr_ci <- confint(stfr, df = df_design)
tibble(
  Measure = "Elevated sTfR alone (>5.33 mg/L)",
  N_positive = sum(nhanes_design$variables$elevated_sTfR),
  Prevalence = round(100 * as.numeric(coef(stfr)), 1),
  CI_Lower = round(100 * stfr_ci[1], 1),
  CI_Upper = round(100 * stfr_ci[2], 1)
)

#TABLE 3: PAIRWISE AGREEMENT
#Function to calculate weighted agreement, kappa & positive agreement for one pair
#Works on any design, including the inflammation strata later
calculate_agreement <- function(pair, design) {
  p1 <- pair[1]
  p2 <- pair[2]
  v <- design$variables
  #Create four mutually exclusive classification groups (cells of the 2x2 table)
  #Assigned directly to design$variables to avoid get() scoping issues inside update()
  design$variables$both_negative <- as.integer(v[[p1]] == 0 & v[[p2]] == 0)
  design$variables$first_only <- as.integer(v[[p1]] == 1 & v[[p2]] == 0)
  design$variables$second_only <- as.integer(v[[p1]] == 0 & v[[p2]] == 1)
  design$variables$both_positive <- as.integer(v[[p1]] == 1 & v[[p2]] == 1)
  #Survey-weighted joint probabilities
  joint <- svymean(
    ~both_negative + first_only + second_only + both_positive,
    design
  )
  probs <- as.numeric(coef(joint))
  #Design-based variance-covariance matrix
  V <- vcov(joint)
  #Agreement, kappa & positive agreement as functions of the 4 cell probabilities
  #p[1] = both negative, p[2] = first only, p[3] = second only, p[4] = both positive
  estimate_function <- function(p) {
    po <- p[1] + p[4]
    a <- p[2] + p[4]
    b <- p[3] + p[4]
    pe <- a * b + (1 - a) * (1 - b)
    #Positive agreement = 2 x both positive / (total positive classifications)
    #Less distorted than kappa when prevalence is low or marginals differ (kappa paradox)
    ppos <- 2 * p[4] / (2 * p[4] + p[2] + p[3])
    c(agreement = po, kappa = (po - pe) / (1 - pe), positive_agreement = ppos)
  }
  #Numerical gradients for delta method
  gradient <- function(f, p, h = 1e-6) {
    sapply(seq_along(p), function(i) {
      p_plus <- p
      p_minus <- p
      p_plus[i] <- p_plus[i] + h
      p_minus[i] <- p_minus[i] - h
      (f(p_plus) - f(p_minus)) / (2 * h)
    })
  }
  est <- estimate_function(probs)
  G <- gradient(estimate_function, probs)
  #pmax guards against tiny negative variances when two phenotypes are identical
  SE <- sqrt(pmax(diag(G %*% V %*% t(G)), 0))
  #NHANES design degrees of freedom
  critical_value <- qt(0.975, df = degf(design))
  #Results
  tibble(
    Phenotype_1 = p1,
    Phenotype_2 = p2,
    N = nrow(v),
    Weighted_Agreement = round(est[1] * 100, 1),
    Agreement_CI_Lower = round((est[1] - critical_value * SE[1]) * 100, 1),
    Agreement_CI_Upper = round((est[1] + critical_value * SE[1]) * 100, 1),
    Weighted_Discordance = round((1 - est[1]) * 100, 1),
    Weighted_Kappa = round(est[2], 3),
    #Upper limit capped at 1 (Wald CI can slightly exceed 1)
    Kappa_CI_Lower = round(est[2] - critical_value * SE[2], 3),
    Kappa_CI_Upper = round(min(est[2] + critical_value * SE[2], 1), 3),
    Positive_Agreement = round(est[3], 3),
    #Unweighted & weighted counts classified by only one phenotype (direction of discordance)
    N_First_Only = sum(v[[p1]] == 1 & v[[p2]] == 0),
    N_Second_Only = sum(v[[p1]] == 0 & v[[p2]] == 1),
    Pct_First_Only = round(probs[2] * 100, 1),
    Pct_Second_Only = round(probs[3] * 100, 1)
  )
}
#All 10 pairwise comparisons
phenotype_pairs <- combn(phenotypes, 2, simplify = FALSE)
#Run agreement for full analytic sample
weighted_agreement <- phenotype_pairs %>%
  map_dfr(~calculate_agreement(.x, nhanes_design))
print(weighted_agreement, width = Inf)
#Direction of discordance: survey-weighted McNemar-type test
#Contrast = first only minus second only; nonzero means one phenotype systematically labels more women
#Nested pairs (P2 vs P3/P4/P5) can only disagree in one direction by construction
direction_results <- phenotype_pairs %>%
  map_dfr(function(pair) {
    d <- nhanes_design
    v <- d$variables
    d$variables$first_only <- as.integer(v[[pair[1]]] == 1 & v[[pair[2]]] == 0)
    d$variables$second_only <- as.integer(v[[pair[1]]] == 0 & v[[pair[2]]] == 1)
    m <- svymean(~first_only + second_only, d)
    contrast <- svycontrast(m, c(first_only = 1, second_only = -1))
    est <- as.numeric(contrast)
    se <- sqrt(as.numeric(attr(contrast, "var")))
    tibble(
      Phenotype_1 = pair[1],
      Phenotype_2 = pair[2],
      Net_Difference_pp = round(100 * est, 1),
      P_Value = if (se > 0) signif(2 * pt(-abs(est / se), df = df_design), 3) else NA_real_
    )
  })
print(direction_results, width = Inf)

#TABLE 4: INFLAMMATION-STRATIFIED AGREEMENT (tests the hypothesis)
#Prevalence of each phenotype within each CRP stratum
prevalence_by_crp <- levels(nhanes_design$variables$inflamed) %>%
  map_dfr(function(g) {
    est <- svymean(
      ~phenotype1 + phenotype2 + phenotype3 + phenotype4 + phenotype5,
      subset(nhanes_design, inflamed == g)
    )
    ci <- confint(est, df = df_design)
    tibble(
      Inflammation = g,
      Phenotype = phenotypes,
      Prevalence = round(100 * as.numeric(coef(est)), 1),
      CI_Lower = round(100 * ci[, 1], 1),
      CI_Upper = round(100 * ci[, 2], 1)
    )
  })
print(prevalence_by_crp, n = Inf, width = Inf)
#Agreement & kappa within each stratum (subset keeps full design for correct domain variances)
agreement_by_crp <- levels(nhanes_design$variables$inflamed) %>%
  map_dfr(function(g) {
    stratum <- subset(nhanes_design, inflamed == g)
    phenotype_pairs %>%
      map_dfr(~calculate_agreement(.x, stratum)) %>%
      mutate(Inflammation = g)
  })
print(agreement_by_crp, width = Inf)
#Difference in discordance between strata (inflamed minus not inflamed)
#Risk difference instead of svyglm because some pairs have zero discordance in one stratum
#(e.g. P2 vs P4 are identical when CRP <= 5), which breaks a logistic model
#Pairs involving phenotype 4 differ by inflammation BY CONSTRUCTION -> flagged, interpret separately
discordance_by_crp <- phenotype_pairs %>%
  map_dfr(function(pair) {
    d <- nhanes_design
    d$variables$discordant <- as.integer(d$variables[[pair[1]]] != d$variables[[pair[2]]])
    by_stratum <- svyby(~discordant, ~inflamed, d, svymean, covmat = TRUE)
    difference <- svycontrast(by_stratum, c(-1, 1))
    est <- as.numeric(difference)
    se <- sqrt(as.numeric(attr(difference, "var")))
    critical_value <- qt(0.975, df = df_design)
    tibble(
      Phenotype_1 = pair[1],
      Phenotype_2 = pair[2],
      Discordance_CRP_le5 = round(100 * coef(by_stratum)[1], 1),
      Discordance_CRP_gt5 = round(100 * coef(by_stratum)[2], 1),
      Difference_pp = round(100 * est, 1),
      Diff_CI_Lower = round(100 * (est - critical_value * se), 1),
      Diff_CI_Upper = round(100 * (est + critical_value * se), 1),
      P_Value = signif(2 * pt(-abs(est / se), df = df_design), 3),
      By_Construction = "phenotype4" %in% pair
    )
  })
print(discordance_by_crp, width = Inf)

#TABLE 5: PHENOTYPE 3 VS PHENOTYPE 4 DISCORDANCE GROUPS
#P3 only = ferritin 15-24.9 with CRP <= 5; P4 only = CRP > 5 with ferritin 25-69.9
nhanes_design <- update(
  nhanes_design,
  discordance_3_4 = factor(
    case_when(
      phenotype3 == 0 & phenotype4 == 0 ~ "Both negative",
      phenotype3 == 1 & phenotype4 == 1 ~ "Both positive",
      phenotype3 == 1 & phenotype4 == 0 ~ "Phenotype 3 only",
      phenotype3 == 0 & phenotype4 == 1 ~ "Phenotype 4 only"
    ),
    levels = c("Both negative", "Both positive", "Phenotype 3 only", "Phenotype 4 only")
  )
)
groups_3_4 <- levels(nhanes_design$variables$discordance_3_4)
#Weighted % & 95% CI per group
group_pct <- svymean(~discordance_3_4, nhanes_design)
group_ci <- confint(group_pct, df = df_design)
#Weighted median of each biomarker per group (svyby returns medians first, in formula order)
biomarker_medians <- svyby(
  ~LBXFER + LBXHSCRP + LBXTFR + LBXHGB,
  ~discordance_3_4,
  design = nhanes_design,
  FUN = svyquantile,
  quantiles = 0.5,
  ci = TRUE,
  keep.var = FALSE
)

#Weighted anemia prevalence & 95% CI per group (t distribution, 15 design df)
#Phenotype 4 only CI is wide (1.8-28.5) -> flag as imprecise per NCHS presentation standards
anemia_by_group <- groups_3_4 %>%
  map_dfr(function(g) {
    est <- svymean(~phenotype1, subset(nhanes_design, discordance_3_4 == g))
    ci <- confint(est, df = df_design)
    tibble(
      phenotype1 = as.numeric(coef(est)),
      ci_l = ci[1, 1],
      ci_u = ci[1, 2]
    )
  })

#Combine into one tibble (one row per group)
#Expected n = 622, 150, 101, 101
table5 <- tibble(
  Group = groups_3_4,
  N = as.integer(table(nhanes_design$variables$discordance_3_4)),
  Weighted_Pct = round(100 * as.numeric(coef(group_pct)), 1),
  Pct_CI_Lower = round(100 * group_ci[, 1], 1),
  Pct_CI_Upper = round(100 * group_ci[, 2], 1),
  Median_Ferritin = round(biomarker_medians[[2]], 1),
  Median_CRP = round(biomarker_medians[[3]], 2),
  Median_sTfR = round(biomarker_medians[[4]], 2),
  Median_Hb = round(biomarker_medians[[5]], 1),
  Anemia_Pct = round(100 * anemia_by_group$phenotype1, 1),
  Anemia_CI_Lower = round(100 * anemia_by_group$ci_l, 1),
  Anemia_CI_Upper = round(100 * anemia_by_group$ci_u, 1)
)
print(table5, width = Inf)

#SENSITIVITY ANALYSES
#Fasting & session overlap heavily: 500 of 544 morning draws fasted 8+ hours
#-> treat as one combined check of collection conditions, not two independent ones
nhanes_design$variables %>%
  count(fasting_category, exam_session)
#Function for weighted prevalence of each phenotype within each category of one exposure
prevalence_by <- function(exposure) {
  levels(nhanes_design$variables[[exposure]]) %>%
    map_dfr(function(g) {
      d <- nhanes_design
      d$variables$in_group <- d$variables[[exposure]] == g
      est <- svymean(
        ~phenotype1 + phenotype2 + phenotype3 + phenotype4 + phenotype5,
        subset(d, in_group %in% TRUE)
      )
      ci <- confint(est, df = df_design)
      tibble(
        Exposure = exposure,
        Category = g,
        Phenotype = phenotypes,
        Prevalence = round(100 * as.numeric(coef(est)), 1),
        CI_Lower = round(100 * ci[, 1], 1),
        CI_Upper = round(100 * ci[, 2], 1)
      )
    })
}
#Function to fit survey-weighted logistic regression of each phenotype on one exposure
#Returns OR, design-based 95% CI & p-value
sensitivity_models <- function(exposure) {
  phenotypes %>%
    map_dfr(function(p) {
      model <- svyglm(
        as.formula(paste(p, "~", exposure)),
        design = nhanes_design,
        family = quasibinomial()
      )
      ci <- confint(model)[2, ]
      tibble(
        Phenotype = p,
        Exposure = exposure,
        OR = round(exp(coef(model)[2]), 2),
        CI_Lower = round(exp(ci[1]), 2),
        CI_Upper = round(exp(ci[2]), 2),
        P_Value = round(summary(model)$coefficients[2, 4], 3)
      )
    })
}
#Fasting: prevalence by category & ORs (8+ vs <8 hours)
print(prevalence_by("fasting_category"), n = Inf, width = Inf)
print(sensitivity_models("fasting_category"), width = Inf)
#Exam session: prevalence by session & ORs (afternoon/evening vs morning)
print(prevalence_by("exam_session"), n = Inf, width = Inf)
print(sensitivity_models("exam_session"), width = Inf)
