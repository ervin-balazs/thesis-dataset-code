# ── 0. Libraries ─────────────────────────────────────────────────────────────

install.packages(c(
  "readr", "dplyr", "tidyr", "stringr", "tidyverse",
  "modelsummary", "fixest", "lmtest", "sandwich",
  "ggplot2", "car", "kableExtra", "MatchIt", "cobalt", "plm"
))

library(readr)         # fast CSV import
library(dplyr)         # data manipulation
library(tidyr)         # reshaping
library(stringr)       # string utilities
library(tidyverse)     # meta-package
library(modelsummary)  # publication tables
library(fixest)        # two-way FE with clustered SEs
library(lmtest)        # coefficient tests
library(sandwich)      # robust SEs
library(ggplot2)       # plots
library(car)           # linearHypothesis
library(kableExtra)    # table formatting
library(MatchIt)   # propensity score matching
library(cobalt)    # SMD balance diagnostics and love plot
library(plm)   # panel data models with phtest()
library(did)

 
# ── 1. Data construction ──────────────────────────────────────────────

### 1.1 loading data

panel <- read_csv(
  "../data-collector-parser/data/12_panel/firm_year_panel.csv",
  col_types = cols(firm_id = col_character())
) %>%
  mutate(
    firm_id       = str_pad(firm_id, 10, pad = "0"),
    year          = as.integer(year),
    industry_sic1 = as.integer(industry_sic1),
    naics_code = as.character(naics_code)
  )

hhi_naic <- read_csv(
  "../data/hhi-by-naic.csv")

### 1.2 Panel construction



## Regression Panel


panel_reg <- panel %>%
  filter(
    !is.na(tobin_q),
    !is.na(delta_network_size),
    !is.na(ln_assets),
    !is.na(roa),
    !is.na(leverage),
  ) %>%
  mutate(
    firm_id       = as.factor(firm_id),
    year          = as.factor(year),
    industry_sic1 = as.factor(industry_sic1),
    sic_code = as.factor(sic_code),
    naics2        = as.factor(substr(as.character(naics_code), 1, 2))
  )


hhi_naic <- hhi_naic %>% 
  select(
    naics_code      = 2,
    naics_title     = 3,
    hhi        = 14
  )

hhi_naic <- hhi_naic %>%
  mutate(hhi = as.numeric(gsub(",", "", trimws(hhi)))) %>%
  filter(!is.na(hhi)) %>%
  distinct(naics_code, .keep_all = TRUE)


panel_reg <- panel_reg %>%
  left_join(hhi_naic, by = "naics_code")


firms_b_and_notTreated <- panel_reg %>%
  group_by(firm_id) %>%
  summarise(
    ever_treated     = any(is_treated == 1),
    ever_type_a_or_d = any(is_type_a == 1 | is_type_d == 1),
    .groups = "drop"
  ) %>%
  filter(ever_treated == TRUE | (ever_treated == FALSE & ever_type_a_or_d == FALSE)) %>%
  pull(firm_id)

panel_reg_woutAD <- panel_reg %>%
  filter(firm_id %in% firms_b_and_notTreated)


## DiD Panel


first_treat_year <- panel_reg_woutAD %>%
  filter(is_type_b == 1) %>%
  group_by(firm_id) %>%
  summarise(first_treat_year = min(as.integer(as.character(year))),
            .groups = "drop")


panel_did <- panel_reg_woutAD %>%
  left_join(first_treat_year, by = "firm_id") %>%
  mutate(
    current_year = as.integer(as.character(year)),
    firm_id_num = as.integer(firm_id),
    year_num    = as.integer(as.character(year)),
    first_treat_year = as.numeric(replace_na(first_treat_year, 0)),
    post = case_when(
      is_treated == 1 & first_treat_year != 0 &   # updated guard
        current_year >= first_treat_year ~ 1L,
      TRUE ~ 0L
    )
  )


## Hausmann panel

panel_plm <- panel_reg_woutAD %>%
  filter(!is.na(ln_assets), !is.na(roa), !is.na(leverage)) %>%
  mutate(
    firm_id_num = as.integer(firm_id),
    year_num    = as.integer(as.character(year))
  ) %>%
  group_by(firm_id_num, year_num) %>%
  slice(1) %>%
  ungroup()

## Placebo Panel for DiD

panel_placebo <- panel_did %>%
  filter(!is.na(ln_assets), !is.na(roa), !is.na(leverage)) %>%
  filter(
    (is_treated == 1 & current_year < first_treat_year) |
      (is_treated == 0)
  ) %>%
  group_by(firm_id) %>%
  mutate(
    max_pre_year  = max(current_year),
    placebo_post  = as.integer(current_year == max_pre_year)
  ) %>%
  ungroup()


## PSM data construction

treated_cross <- panel_did %>%
  filter(
    is_treated == 1,
    first_treat_year != 0,      
    !is.na(ln_assets), !is.na(roa), !is.na(naics2)
  ) %>%
  filter(current_year == first_treat_year - 1L) %>%
  group_by(firm_id) %>%
  slice_max(order_by = ln_assets, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(match_year = current_year)



eligible_match_years <- unique(treated_cross$match_year)

control_cross <- panel_did %>%
  filter(
    is_treated == 0,
    current_year %in% eligible_match_years,
    !is.na(ln_assets), !is.na(roa), !is.na(naics2)
  ) %>%
  group_by(firm_id, current_year) %>%
  slice_max(order_by = ln_assets, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(match_year = current_year)



pre_event_cross <- bind_rows(treated_cross, control_cross)


set.seed(42)

psm_match <- matchit(
  is_treated ~ ln_assets + roa + leverage,
  data    = pre_event_cross,
  method  = "nearest",                         
  distance = "logit",                           
  exact   = ~match_year + naics2,       
  ratio   = 1,                                 
  replace = FALSE                               
)

print(summary(psm_match, standardize = TRUE)$sum.matched)


matched_data    <- match.data(psm_match)
matched_firm_ids <- matched_data %>% pull(firm_id)

panel_did_psm <- panel_did %>%
  filter(firm_id %in% matched_firm_ids) %>%
  filter(!is.na(ln_assets), !is.na(roa), !is.na(leverage))


##  ES Panel
panel_es <- panel_did %>%
  filter(!is.na(ln_assets), !is.na(roa), !is.na(leverage)) %>%
  mutate(
    event_time = case_when(
      is_treated == 1 & !is.na(first_treat_year) ~
        as.integer(current_year - first_treat_year),
      TRUE ~ -999L
    ),
    event_time = case_when(
      event_time != -999L ~ as.integer(pmax(-4L, pmin(event_time, 4L))),
      TRUE ~ event_time
    )
  )

## ES Panel with only firms treated once


treatment_counts <- panel_did %>%
  group_by(firm_id) %>%
  summarise(n_treat_years = sum(is_type_b == 1, na.rm = TRUE)) %>%
  ungroup()


single_treat_firms <- treatment_counts %>%
  filter(n_treat_years == 1) %>%
  pull(firm_id)


panel_did_single <- panel_did %>%
  filter(
    firm_id %in% single_treat_firms |    
      first_treat_year == 0         
  )


panel_es_single <- panel_did_single %>%
  filter(!is.na(ln_assets), !is.na(roa), !is.na(leverage)) %>%
  mutate(
    event_time = case_when(
      is_treated == 1 & !is.na(first_treat_year) ~
        as.integer(current_year - first_treat_year),
      TRUE ~ -999L
    ),
    event_time = case_when(
      event_time != -999L ~ as.integer(pmax(-4L, pmin(event_time, 4L))),
      TRUE ~ event_time
    )
  )

## HHI Panel

panel_reg_hhi <- panel_reg_woutAD %>%
  mutate(hhi_decile = ntile(hhi, 10))






# ── 2. Descriptive statistics (Table 1) ─────────────────────────────────────

desc_vars <- panel_reg_woutAD %>%
  select(
    tobin_q, delta_network_size, ln_assets, roa, leverage,
    board_size, is_type_a, is_type_b, is_type_d, same_industry_b,
    hhi
  )

datasummary_skim(
  desc_vars,
  title  = "Table 1: Descriptive Statistics",
  output = "summary_statistics.docx"
)






# ── 3. Tests and Models ──────────────────────────────────────────────





### 3.1 Hausmann test

fe_model <- plm(
  tobin_q ~ delta_network_size + ln_assets + roa + leverage,
  data   = panel_plm,
  index  = c("firm_id_num", "year_num"),
  model  = "within",   
  effect = "twoways"   
)

re_model <- plm(
  tobin_q ~ delta_network_size + ln_assets + roa + leverage,
  data   = panel_plm,
  index  = c("firm_id_num", "year_num"),
  model  = "random",   
  effect = "twoways"   
)

hausman <- phtest(fe_model, re_model)

print(hausman)




### 3.2 Regression models





## Model 1 — Simple OLS
model1 <- feols(
  tobin_q ~ delta_network_size,
  data = panel_reg_woutAD,
  vcov = "HC1"
)

summary(model1)

## Model 2 — Simple OLS with FE
model2 <- feols(
  tobin_q ~ delta_network_size |
    firm_id + year,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(model2)


## Model 3 — OLS with controls
model3 <- feols(
  tobin_q ~ delta_network_size + ln_assets + roa +
    leverage,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(model3)


## Model 4 — OLS with FE and controls
model4 <- feols(
  tobin_q ~ delta_network_size + ln_assets + roa +
    leverage|
    firm_id + year,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(model4)

## Model 5 — OLS with industry FE and controls
model5 <- feols(
  tobin_q ~ delta_network_size + ln_assets + roa +
    leverage|
    firm_id + naics2^year,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(model5)


## Model 6 - H2: OLS with industry FE, controls and is the same industry control

model6 <- feols(
  tobin_q ~ delta_network_size + same_industry_b + delta_network_size:same_industry_b + ln_assets + roa +
    leverage|
    firm_id + naics2^year,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(model6)



### 3.3 DiD models




##  DiD Model 1
did_model1 <- feols(
  tobin_q ~ is_treated:post | firm_id + year,
  data    = panel_did,
  cluster = ~firm_id
)

summary(did_model1)
      
##  DiD Model 2
did_model2 <- feols(
  tobin_q ~ is_treated:post
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_did,
  cluster = ~firm_id
)

summary(did_model2)


##  DiD Model 3 

did_model3 <- feols(
  tobin_q ~ is_treated:post
  + delta_network_size:is_treated:post
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_did,
  cluster = ~firm_id
)


summary(did_model3)


##  DiD Model 4
did_model4 <- feols(
  tobin_q ~ is_treated:post
  + delta_network_size:is_treated:post
  + ln_assets + roa + leverage
  | firm_id + naics2^year,
  data    = panel_did,
  cluster = ~firm_id
)

summary(did_model4)



## Placebo test for DiD

placebo_model <- feols(
  tobin_q ~ is_treated:placebo_post
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_placebo,
  cluster = ~firm_id
)


summary(placebo_model)



### PSM


did_model_psm <- feols(
  tobin_q ~ is_treated:post
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_did_psm,
  cluster = ~firm_id
)

summary(did_model_psm)






### 3.4 Exploratory models


## ES Model

es_model <- feols(
  tobin_q ~ i(event_time, ref = c(-1, -999))
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_es,
  cluster = ~firm_id
)

summary(es_model)



## ES Model single

es_model_single <- feols(
  tobin_q ~ i(event_time, ref = c(-1, -999))
  + ln_assets + roa + leverage
  | firm_id + year,
  data    = panel_es_single,
  cluster = ~firm_id
)

summary(es_model_single)



## Pre-trend test


pre_trend_vars <- paste0("event_time::", c(-4, -3, -2))

pre_trend_test <- wald(es_model, keep = pre_trend_vars)


print(pre_trend_test)


## Callaway & Sant'Anna (2021) estimator

cs_model <- att_gt(yname = "tobin_q",
                   tname = "current_year",
                   idname = "firm_id_num",
                   gname = "first_treat_year",
                   data  = panel_did,
                   control_group = "nevertreated",
                   allow_unbalanced_panel = TRUE)
aggte(cs_model, type = "simple")
aggte(cs_model,
      type  = "dynamic",
      min_e = -4,
      max_e = 4)

   

## CA model single


cs_model_single <- att_gt(
  yname                  = "tobin_q",
  tname                  = "current_year",
  idname                 = "firm_id_num",
  gname                  = "first_treat_year",
  data                   = panel_did_single,
  control_group          = "nevertreated",
  allow_unbalanced_panel = TRUE
)

aggte(cs_model_single, type = "simple")
aggte(cs_model_single, 
      type  = "dynamic",
      min_e = -4,
      max_e = 4)


dynamic_single <- aggte(cs_model_single, type = "dynamic")
ggdid(dynamic_single,
      ylim  = c(-5, 8),
      title = "Event Study: Singly-Treated Firms",
      xlab  = "Event Time (Years Relative to First Treatment)",
      ylab  = "ATT Estimate") +
  xlim(-10, 8)   # truncate unreliable distant horizons


## HHI models

hhi_model <- feols(
  tobin_q ~ delta_network_size:as.factor(hhi_decile) + 
    delta_network_size + as.factor(hhi_decile) + 
    ln_assets + roa + leverage|
    firm_id + naics2^year,
  data = panel_reg_hhi,
  cluster = ~firm_id
)

summary(hhi_model)


panel_reg_woutAD <- panel_reg_woutAD |>
  mutate(delta_network_size_sq = delta_network_size^2)

hhi_quadratic <- feols(
  tobin_q ~ hhi:delta_network_size_sq + delta_network_size_sq +
    hhi:delta_network_size    + delta_network_size + hhi +
    ln_assets + roa + leverage
  | firm_id + naics2^year,
  data = panel_reg_woutAD,
  cluster = ~firm_id
)

summary(hhi_quadratic)


### Board size 
model_boardsize <- feols(
    tobin_q ~ delta_network_size + ln_assets + roa +
      leverage + board_size |
      firm_id + naics2^year,
    data = panel_reg_woutAD,
    cluster = ~firm_id
)

summary(model_boardsize)







# ── 4. Publication Tables ──────────────────────────────────────────────




### 4.1 Hausman specification test publication tables


haus_chi2     <- formatC(unname(hausman$statistic), digits = 3, format = "f")
haus_df       <- formatC(unname(hausman$parameter), format = "d")
haus_p        <- formatC(hausman$p.value,           digits = 4, format = "f")
haus_decision <- ifelse(
  hausman$p.value < 0.05,
  "Reject H0: Fixed Effects preferred",
  "Fail to reject H0: Random Effects consistent and efficient"
)
haus_estimator <- ifelse(
  hausman$p.value < 0.05,
  "Two-way fixed effects",
  "Two-way random effects"
)

modelsummary(
  list(
    "(1) Fixed Effects"  = fe_model,
    "(2) Random Effects" = re_model
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "delta_network_size" = "DeltaNetworkSize",
    "ln_assets"          = "Firm Size (ln Assets)",
    "roa"                = "Return on Assets",
    "leverage"           = "Leverage"
  ),
  gof_map  = list(
    list(raw = "nobs",      clean = "Observations", fmt = 0),
    list(raw = "r.squared", clean = "R2",           fmt = 3)
  ),
  add_rows = tribble(
    ~term,                    ~`(1) Fixed Effects`, ~`(2) Random Effects`,
    "Firm effects",           "Within",             "Random",
    "Year effects",           "Within",             "Random",
    "Hausman chi-squared",    haus_chi2,            haus_chi2,
    "Degrees of freedom",     haus_df,              haus_df,
    "Hausman p-value",        haus_p,               haus_p
  ),
  title = "Table 1: Hausman Specification Test - Fixed vs Random Effects",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels."
  ),
  output = "table_hausman_fe_vs_re.docx"
)

hausman_compact <- tribble(
  ~`Item`,                              ~`Value`,
  "Test",                               "Hausman (1978) specification test",
  "Null hypothesis (H0)",               "Random-effects estimator is consistent",
  "Alternative hypothesis (H1)",        "Fixed-effects estimator is preferred",
  "Estimator (FE)",                     "Two-way within (firm + year)",
  "Estimator (RE)",                     "Two-way random (firm + year)",
  "Chi-squared statistic",              haus_chi2,
  "Degrees of freedom",                 haus_df,
  "p-value",                            haus_p,
  "Decision (alpha = 0.05)",            haus_decision,
  "Estimator adopted in main analysis", haus_estimator
)

datasummary_df(
  hausman_compact,
  title = "Table 2: Hausman Specification Test (Summary)",
  output = "table_hausman_compact.docx"
)




### 4.2 Regression models publication table - H1 (Models 1-5)


get_n_firms <- function(model, data = panel_reg_woutAD, id = "firm_id") {
  fs <- model$fixef_sizes
  if (!is.null(fs) && id %in% names(fs)) {
    return(unname(fs[id]))
  }
  length(unique(data[[id]]))
}

n_firms_h1 <- vapply(
  list(model1, model2, model3, model4, model5),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) OLS"              = model1,
    "(2) OLS + FE"         = model2,
    "(3) OLS + Controls"   = model3,
    "(4) OLS + FE + Ctrl"  = model4,
    "(5) Ind x Year FE"    = model5
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "delta_network_size" = "DeltaNetworkSize",
    "ln_assets"          = "Firm Size (ln Assets)",
    "roa"                = "Return on Assets",
    "leverage"           = "Leverage"
  ),
  gof_map  = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                 ~`(1) OLS`,    ~`(2) OLS + FE`,  ~`(3) OLS + Controls`, ~`(4) OLS + FE + Ctrl`, ~`(5) Ind x Year FE`,
    "Number of firms",     n_firms_h1[1], n_firms_h1[2],    n_firms_h1[3],         n_firms_h1[4],          n_firms_h1[5],
    "Controls",            "No",          "No",             "Yes",                 "Yes",                  "Yes",
    "Firm FE",             "No",          "Yes",            "No",                  "Yes",                  "Yes",
    "Year FE",             "No",          "Yes",            "No",                  "Yes",                  "No",
    "Industry x Year FE",  "No",          "No",             "No",                  "No",                   "Yes",
    "Standard errors",     "HC1 robust",  "Firm-clustered", "Firm-clustered",      "Firm-clustered",       "Firm-clustered"
  ),
  title = "Table 3: Baseline OLS and Fixed Effects Estimates - H1",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels respectively."
  ),
  output = "table3_ols_h1.docx"
)


### 4.3 Regression models publication table - H2 (Model 6)


b_m6  <- coef(model6)
V_m6  <- vcov(model6)
ix_m6 <- "delta_network_size:same_industry_b"

me0_est <- unname(b_m6["delta_network_size"])
me0_se  <- unname(sqrt(V_m6["delta_network_size", "delta_network_size"]))

me1_est <- unname(b_m6["delta_network_size"] + b_m6[ix_m6])
me1_var <- unname(V_m6["delta_network_size", "delta_network_size"] +
                    V_m6[ix_m6, ix_m6] +
                    2 * V_m6["delta_network_size", ix_m6])
me1_se  <- sqrt(me1_var)

G_m6   <- get_n_firms(model6)
df_t   <- G_m6 - 1L
me0_p  <- 2 * pt(-abs(me0_est / me0_se), df = df_t)
me1_p  <- 2 * pt(-abs(me1_est / me1_se), df = df_t)

fmt_me <- function(est, se, p) {
  stars <- ifelse(p < 0.01, "***",
            ifelse(p < 0.05, "**",
              ifelse(p < 0.10, "*", "")))
  paste0(formatC(est, digits = 3, format = "f"), stars,
         " (", formatC(se, digits = 3, format = "f"), ")")
}
me0_str <- fmt_me(me0_est, me0_se, me0_p)
me1_str <- fmt_me(me1_est, me1_se, me1_p)

n_firms_h2 <- vapply(
  list(model5, model6),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) M5: H1 baseline" = model5,
    "(2) M6: H2"          = model6
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "delta_network_size"                 = "DeltaNetworkSize",
    "same_industry_b"                    = "SameIndustryB",
    "delta_network_size:same_industry_b" = "DeltaNetworkSize x SameIndustryB",
    "ln_assets"                          = "Firm Size (ln Assets)",
    "roa"                                = "Return on Assets",
    "leverage"                           = "Leverage"
  ),
  gof_map = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                                 ~`(1) M5: H1 baseline`, ~`(2) M6: H2`,
    "Marginal effect of DeltaNetworkSize", "",                     "",
    "  at SameIndustryB = 0",              "",                     me0_str,
    "  at SameIndustryB = 1",              "",                     me1_str,
    "Number of firms",                     n_firms_h2[1],          n_firms_h2[2],
    "Controls",                            "Yes",                  "Yes",
    "Firm FE",                             "Yes",                  "Yes",
    "Industry x Year FE",                  "Yes",                  "Yes",
    "Standard errors",                     "Firm-clustered",       "Firm-clustered"
  ),
  title = "Table 4: H2 - Industry-Specificity of Network Spillovers",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels respectively."
  ),
  output = "table4_ols_h2.docx"
)


### 4.4 DiD publication

modelsummary(
  list(
    "(1) Baseline"      = did_model1,
    "(2) Main"          = did_model2,
    "(3) Dose-Response" = did_model3,
    "(4) Ind x Year FE" = did_model4,
    "(5) Placebo"       = placebo_model
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "is_treated:post"                       = "Treated x Post",
    "is_treated:post:delta_network_size"    = "DeltaNetworkSize x Treated x Post",
    "is_treated:placebo_post"               = "Treated x Placebo Post",
    "delta_network_size"                    = "DeltaNetworkSize",
    "ln_assets"                             = "Firm Size (ln Assets)",
    "roa"                                   = "Return on Assets",
    "leverage"                              = "Leverage"
  ),
  gof_map  = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                 ~`(1) Baseline`,  ~`(2) Main`,      ~`(3) Dose-Response`,
    ~`(4) Ind x Year FE`,  ~`(5) Placebo`,
    "Sample",              "Full",           "Full",           "Full",
    "Full",                "Pre-event only",
    "Controls",            "No",             "Yes",            "Yes",
    "Yes",                 "Yes",
    "Firm FE",             "Yes",            "Yes",            "Yes",
    "Yes",                 "Yes",
    "Year FE",             "Yes",            "Yes",            "Yes",
    "No",                  "Yes",
    "Industry x Year FE",  "No",             "No",             "No",
    "Yes",                 "No",
    "Standard errors",     "Firm-clustered", "Firm-clustered", "Firm-clustered",
    "Firm-clustered",      "Firm-clustered"
  ),
  title  = "Table 5: DiD Estimates and Placebo Test — H1",
  notes  = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels respectively."
  ),
  output = "table5_did.docx"
)



### 4.5 PSM publication

## Love plot

balance_stats <- summary(psm_match, standardize = TRUE)

smd_before <- balance_stats$sum.all[, "Std. Mean Diff."]
smd_after  <- balance_stats$sum.matched[, "Std. Mean Diff."]

keep_vars  <- c("distance", "ln_assets", "roa", "leverage")
var_labels <- c(
  distance  = "Propensity Score",
  ln_assets = "Firm Size (ln Assets)",
  roa       = "Return on Assets",
  leverage  = "Leverage"
)

love_data <- data.frame(
  variable = keep_vars,
  label    = var_labels[keep_vars],
  before   = abs(smd_before[keep_vars]),
  after    = abs(smd_after[keep_vars])
) %>%
  tidyr::pivot_longer(
    cols      = c(before, after),
    names_to  = "sample",
    values_to = "smd"
  ) %>%
  mutate(
    sample = factor(sample,
                    levels = c("before", "after"),
                    labels = c("Before matching", "After matching")),
    label  = factor(label, levels = rev(var_labels[keep_vars]))
  )

love_plot_obj <- ggplot(love_data,
                        aes(x = smd, y = label, colour = sample,
                            shape = sample)) +
  geom_point(size = 4) +
  geom_vline(xintercept = 0,   colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = 0.1, colour = "black", linewidth = 0.4,
             linetype = "dashed") +
  scale_colour_manual(values = c("Before matching" = "#E06C6C",
                                 "After matching"  = "#4BACC6")) +
  scale_shape_manual(values  = c("Before matching" = 16,
                                 "After matching"  = 17)) +
  scale_x_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(
    x      = "Absolute Standardised Mean Difference",
    y      = NULL,
    colour = NULL,
    shape  = NULL,
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "bottom",
    panel.grid.minor = element_blank(),
    plot.title       = element_text(size = 11, face = "bold")
  )

ggsave(
  "figure_a1_love_plot.png",
  plot   = love_plot_obj,
  width  = 7,
  height = 4.0,
  dpi    = 300
)

## PSM - DiD publication table


n_treat_matched <- sum(matched_data$is_treated == 1)
n_ctrl_matched  <- sum(matched_data$is_treated == 0)
n_treat_all     <- sum(pre_event_cross$is_treated == 1)
n_ctrl_all      <- sum(pre_event_cross$is_treated == 0)
smd_after_psm   <- abs(balance_stats$sum.matched[, "Std. Mean Diff."])
max_smd_after   <- max(smd_after_psm, na.rm = TRUE)


treat_str   <- paste0(formatC(n_treat_matched, format = "d", big.mark = ","),
                      " / ",
                      formatC(n_treat_all,     format = "d", big.mark = ","))
ctrl_str    <- paste0(formatC(n_ctrl_matched,  format = "d", big.mark = ","),
                      " / ",
                      formatC(n_ctrl_all,      format = "d", big.mark = ","))
max_smd_str <- formatC(max_smd_after, digits = 3, format = "f")


n_firms_rob <- vapply(
  list(did_model2, did_model4, did_model_psm),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) Main DiD"      = did_model2,
    "(2) Ind x Year FE" = did_model4,
    "(3) PSM + DiD"     = did_model_psm
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "is_treated:post"     = "Treated x Post",
    "delta_network_size"  = "DeltaNetworkSize",
    "ln_assets"           = "Firm Size (ln Assets)",
    "roa"                 = "Return on Assets",
    "leverage"            = "Leverage"
  ),
  gof_map  = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                          ~`(1) Main DiD`,  ~`(2) Ind x Year FE`, ~`(3) PSM + DiD`,
    "Sample",                       "Full",           "Full",               "PSM-matched",
    "Number of firms",              n_firms_rob[1],   n_firms_rob[2],       n_firms_rob[3],
    "Controls",                     "Yes",            "Yes",                "Yes",
    "Firm FE",                      "Yes",            "Yes",                "Yes",
    "Year FE",                      "Yes",            "No",                 "Yes",
    "Industry x Year FE",           "No",             "Yes",                "No",
    "Standard errors",              "Firm-clustered", "Firm-clustered",     "Firm-clustered",
    "Treated firms (matched/all)",  "",               "",                   treat_str,
    "Control firms (matched/all)",  "",               "",                   ctrl_str,
    "Max post-match SMD",           "",               "",                   max_smd_str
  ),
  title = "Table 6: FE-Saturation and PSM Robustness Checks — H1",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels."
  ),
  output = "table6_robustness.docx"
)

### 4.6 Event Study publication


cs_dyn_main   <- aggte(cs_model,        type = "dynamic")
cs_dyn_single <- aggte(cs_model_single, type = "dynamic")


pre_trend_vars   <- paste0("event_time::", c(-4, -3, -2))
pre_trend_main   <- wald(es_model,        keep = pre_trend_vars)
pre_trend_single <- wald(es_model_single, keep = pre_trend_vars)



fmt_es_cell <- function(est, se, p, is_ref = FALSE) {
  if (isTRUE(is_ref))           return("0.000 (ref)")
  if (is.na(est) || is.na(se))  return("")
  stars <- ifelse(p < 0.01, "***",
            ifelse(p < 0.05, "**",
              ifelse(p < 0.10, "*", "")))
  paste0(formatC(est, digits = 3, format = "f"), stars,
         " (", formatC(se, digits = 3, format = "f"), ")")
}


build_es_coefs <- function(model) {
  broom::tidy(model, conf.int = TRUE) %>%
    filter(grepl("event_time", term)) %>%
    mutate(event_time = as.integer(
      sub("^.*event_time::(-?[0-9]+).*$", "\\1", term)
    )) %>%
    bind_rows(tibble(
      event_time = -1L, estimate = 0, std.error = NA_real_,
      p.value = NA_real_, conf.low = 0, conf.high = 0
    )) %>%
    arrange(event_time) %>%
    select(event_time, estimate, std.error, p.value, conf.low, conf.high)
}


build_cs_coefs <- function(agg, min_e = -4, max_e = 4) {
  tibble(
    event_time = agg$egt,
    estimate   = agg$att.egt,
    std.error  = agg$se.egt
  ) %>%
    mutate(
      z         = estimate / std.error,
      p.value   = 2 * (1 - pnorm(abs(z))),
      conf.low  = estimate - 1.96 * std.error,
      conf.high = estimate + 1.96 * std.error
    ) %>%
    filter(event_time >= min_e, event_time <= max_e) %>%
    arrange(event_time) %>%
    select(event_time, estimate, std.error, p.value, conf.low, conf.high)
}

period_label <- function(e) {
  case_when(
    e == -4 ~ "  t - 4",
    e == -3 ~ "  t - 3",
    e == -2 ~ "  t - 2",
    e == -1 ~ "  t - 1",
    e ==  0 ~ "  t = 0",
    e ==  1 ~ "  t + 1",
    e ==  2 ~ "  t + 2",
    e ==  3 ~ "  t + 3",
    e ==  4 ~ "  t + 4",
    TRUE    ~ paste0("  t + ", e)
  )
}


fmt_p <- function(p) {
  if (is.null(p) || is.na(p)) return("")
  paste0("p = ", formatC(p, digits = 4, format = "f"))
}

event_grid <- tibble(event_time = -4:4)

es_main_coefs   <- event_grid %>% left_join(build_es_coefs(es_model),        by = "event_time")
es_single_coefs <- event_grid %>% left_join(build_es_coefs(es_model_single), by = "event_time")
cs_main_coefs   <- event_grid %>% left_join(build_cs_coefs(cs_dyn_main),     by = "event_time")
cs_single_coefs <- event_grid %>% left_join(build_cs_coefs(cs_dyn_single),   by = "event_time")


build_panel_rows <- function(left_df, right_df, twfe_ref = FALSE) {
  tibble(
    `Event Time`         = period_label(event_grid$event_time),
    `(1) Full Sample`    = mapply(fmt_es_cell,
                                  left_df$estimate, left_df$std.error,
                                  left_df$p.value,
                                  is_ref = (twfe_ref & left_df$event_time == -1),
                                  USE.NAMES = FALSE),
    `(2) Singly-Treated` = mapply(fmt_es_cell,
                                  right_df$estimate, right_df$std.error,
                                  right_df$p.value,
                                  is_ref = (twfe_ref & right_df$event_time == -1),
                                  USE.NAMES = FALSE)
  )
}

panel_a_rows <- build_panel_rows(es_main_coefs, es_single_coefs, twfe_ref = TRUE)
panel_b_rows <- build_panel_rows(cs_main_coefs, cs_single_coefs, twfe_ref = FALSE)


panel_a_footer <- tribble(
  ~`Event Time`,             ~`(1) Full Sample`,                                                   ~`(2) Singly-Treated`,
  "  Joint pre-trend test",  fmt_p(pre_trend_main$p),                                              fmt_p(pre_trend_single$p),
  "  Observations",          formatC(nobs(es_model),         format = "d", big.mark = ","),        formatC(nobs(es_model_single),        format = "d", big.mark = ","),
  "  Number of firms",       formatC(get_n_firms(es_model),  format = "d", big.mark = ","),        formatC(get_n_firms(es_model_single), format = "d", big.mark = ",")
)


cs_pre_main   <- if (!is.null(cs_model$Wpval))        cs_model$Wpval        else NA_real_
cs_pre_single <- if (!is.null(cs_model_single$Wpval)) cs_model_single$Wpval else NA_real_

panel_b_footer <- tribble(
  ~`Event Time`,                       ~`(1) Full Sample`,                                                            ~`(2) Singly-Treated`,
  "  Universal pre-test (CS)",         fmt_p(cs_pre_main),                                                            fmt_p(cs_pre_single),
  "  Group-time ATT(g,t) estimated",   formatC(length(cs_model$att),         format = "d", big.mark = ","),           formatC(length(cs_model_single$att),  format = "d", big.mark = ","),
  "  Number of firms",                 formatC(n_distinct(panel_did$firm_id),    format = "d", big.mark = ","),       formatC(n_distinct(panel_did_single$firm_id), format = "d", big.mark = ",")
)


panel_a_header <- tibble(
  `Event Time`         = "Panel A: TWFE Event Study (relative to t-1)",
  `(1) Full Sample`    = "",
  `(2) Singly-Treated` = ""
)

panel_b_header <- tibble(
  `Event Time`         = "Panel B: Callaway & Sant'Anna Dynamic ATT(e)",
  `(1) Full Sample`    = "",
  `(2) Singly-Treated` = ""
)

spacer <- tibble(
  `Event Time`         = "",
  `(1) Full Sample`    = "",
  `(2) Singly-Treated` = ""
)

es_final <- bind_rows(
  panel_a_header,
  panel_a_rows,
  panel_a_footer,
  spacer,
  panel_b_header,
  panel_b_rows,
  panel_b_footer
)

datasummary_df(
  es_final,
  title = "Table 7: Dynamic Treatment Effects - TWFE Event Study and Callaway-Sant'Anna Estimates",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels"
  ),
  output = "table7_dynamic_effects.docx"
)


combined_coefs <- bind_rows(
  es_main_coefs   %>% mutate(estimator = "TWFE Event Study",   sample = "Full Sample"),
  es_single_coefs %>% mutate(estimator = "TWFE Event Study",   sample = "Singly-Treated"),
  cs_main_coefs   %>% mutate(estimator = "Callaway-Sant'Anna", sample = "Full Sample"),
  cs_single_coefs %>% mutate(estimator = "Callaway-Sant'Anna", sample = "Singly-Treated")
) %>%
  filter(!is.na(estimate))

dynamic_plot <- ggplot(
  combined_coefs,
  aes(x = event_time, y = estimate,
      colour    = sample,
      shape     = estimator,
      linetype  = estimator,
      group     = interaction(estimator, sample))
) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = -0.5, colour = "grey50",
             linewidth = 0.4, linetype = "dotted") +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                width = 0.18, alpha = 0.65,
                position = position_dodge(width = 0.32)) +
  geom_line(linewidth = 0.55, alpha = 0.75,
            position = position_dodge(width = 0.32)) +
  geom_point(size = 2.5,
             position = position_dodge(width = 0.32)) +
  scale_colour_manual(values = c("Full Sample"    = "#2E75B6",
                                 "Singly-Treated" = "#E06C6C")) +
  scale_shape_manual(values = c("TWFE Event Study"   = 16,
                                "Callaway-Sant'Anna" = 17)) +
  scale_linetype_manual(values = c("TWFE Event Study"   = "solid",
                                   "Callaway-Sant'Anna" = "dashed")) +
  scale_x_continuous(
    breaks = -4:4,
    labels = c("-4", "-3", "-2", "-1", "0", "+1", "+2", "+3", "+4")
  ) +
  labs(
    x        = "Years Relative to First Spillover Event",
    y        = "Estimated Effect on Tobin's Q",
    colour   = "Sample",
    shape    = "Estimator",
    linetype = "Estimator"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position  = "bottom",
    legend.box       = "vertical",
    panel.grid.minor = element_blank(),
    plot.title       = element_text(size = 12, face = "bold"),
    plot.subtitle    = element_text(size = 10)
  )

ggsave(
  "figure1_dynamic_effects.png",
  plot   = dynamic_plot,
  width  = 9,
  height = 5.5,
  dpi    = 300
)




### 4.7 HHI heterogeneity publication table

b_hhi  <- coef(hhi_model)
V_hhi  <- vcov(hhi_model)

G_hhi  <- get_n_firms(hhi_model)
df_hhi <- G_hhi - 1L

find_dns_decile_term <- function(coef_names, k) {
  candidates <- c(
    paste0("delta_network_size:as.factor(hhi_decile)", k),
    paste0("as.factor(hhi_decile)", k, ":delta_network_size")
  )
  match_idx <- which(candidates %in% coef_names)
  if (length(match_idx) > 0) candidates[match_idx[1]] else NA_character_
}

hhi_mes <- tibble(
  decile    = 1:10,
  estimate  = NA_real_,
  std.error = NA_real_,
  p.value   = NA_real_
)

for (k in 1:10) {
  if (k == 1L) {
    est <- unname(b_hhi["delta_network_size"])
    se  <- unname(sqrt(V_hhi["delta_network_size", "delta_network_size"]))
  } else {
    ix_name <- find_dns_decile_term(names(b_hhi), k)
    if (is.na(ix_name)) next
    est <- unname(b_hhi["delta_network_size"] + b_hhi[ix_name])
    var <- V_hhi["delta_network_size", "delta_network_size"] +
           V_hhi[ix_name, ix_name] +
           2 * V_hhi["delta_network_size", ix_name]
    se  <- sqrt(unname(var))
  }
  p <- 2 * pt(-abs(est / se), df = df_hhi)
  hhi_mes$estimate[k]  <- est
  hhi_mes$std.error[k] <- se
  hhi_mes$p.value[k]   <- p
}

hhi_joint     <- wald(hhi_model, "delta_network_size:as\\.factor\\(hhi_decile\\)")
hhi_joint_str <- paste0("F(", hhi_joint$df1, ", ", hhi_joint$df2, ") = ",
                        formatC(hhi_joint$stat, digits = 3, format = "f"),
                        ", p = ", formatC(hhi_joint$p, digits = 4, format = "f"))

fmt_me_cell <- function(est, se, p) {
  if (is.na(est) || is.na(se)) return("")
  stars <- ifelse(p < 0.01, "***",
            ifelse(p < 0.05, "**",
              ifelse(p < 0.10, "*", "")))
  paste0(formatC(est, digits = 3, format = "f"), stars,
         " (", formatC(se, digits = 3, format = "f"), ")")
}

hhi_me_strs <- mapply(fmt_me_cell,
                      hhi_mes$estimate, hhi_mes$std.error, hhi_mes$p.value,
                      USE.NAMES = FALSE)

n_firms_hhi <- vapply(
  list(model5, hhi_model),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) Model 5 (H1 baseline)" = model5,
    "(2) HHI heterogeneity"     = hhi_model
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "delta_network_size" = "DeltaNetworkSize",
    "ln_assets"          = "Firm Size (ln Assets)",
    "roa"                = "Return on Assets",
    "leverage"           = "Leverage"
  ),
  gof_map = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                                       ~`(1) Model 5 (H1 baseline)`, ~`(2) HHI heterogeneity`,
    "Marginal effect of DeltaNetworkSize",       "",                            "",
    "  HHI decile 1 (lowest concentration)",     "",                            hhi_me_strs[1],
    "  HHI decile 2",                            "",                            hhi_me_strs[2],
    "  HHI decile 3",                            "",                            hhi_me_strs[3],
    "  HHI decile 4",                            "",                            hhi_me_strs[4],
    "  HHI decile 5",                            "",                            hhi_me_strs[5],
    "  HHI decile 6",                            "",                            hhi_me_strs[6],
    "  HHI decile 7",                            "",                            hhi_me_strs[7],
    "  HHI decile 8",                            "",                            hhi_me_strs[8],
    "  HHI decile 9",                            "",                            hhi_me_strs[9],
    "  HHI decile 10 (highest concentration)",   "",                            hhi_me_strs[10],
    "Joint test: DNS x decile = 0",              "",                            hhi_joint_str,
    "Number of firms",                           n_firms_hhi[1],                n_firms_hhi[2],
    "Controls",                                  "Yes",                         "Yes",
    "Firm FE",                                   "Yes",                         "Yes",
    "Industry x Year FE",                        "Yes",                         "Yes",
    "Standard errors",                           "Firm-clustered",              "Firm-clustered"
  ),
  title = "Table 8: HHI Heterogeneity in the Network-Expansion Effect",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels respectively."
  ),
  output = "table8_hhi_heterogeneity.docx"
)



### 4.7b HHI Quadratic Interaction publication table

joint_moderation <- wald(
  hhi_quadratic,
  "(^hhi:)|(:hhi$)",
  print = FALSE
)
joint_moderation_str <- paste0(
  "F(", joint_moderation[["df1"]], ", ", joint_moderation[["df2"]], ") = ",
  formatC(joint_moderation[["stat"]], digits = 3, format = "f"),
  ", p = ", formatC(joint_moderation[["p"]],    digits = 4, format = "f")
)


joint_curvature <- wald(
  hhi_quadratic,
  "delta_network_size_sq",
  print = FALSE
)
joint_curvature_str <- paste0(
  "F(", joint_curvature[["df1"]], ", ", joint_curvature[["df2"]], ") = ",
  formatC(joint_curvature[["stat"]], digits = 3, format = "f"),
  ", p = ", formatC(joint_curvature[["p"]],    digits = 4, format = "f")
)

n_firms_q <- vapply(
  list(model5, hhi_quadratic),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) Model 5 (H1 baseline)"     = model5,
    "(2) HHI Quadratic Interaction" = hhi_quadratic
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    # --- focal terms (Option B: squared variable precomputed, no I()) ---
    "delta_network_size"          = "DeltaNetworkSize",
    "delta_network_size_sq"       = "DeltaNetworkSize\u00B2",
    "hhi"                         = "HHI",
    "hhi:delta_network_size"      = "HHI \u00D7 DeltaNetworkSize",
    "hhi:delta_network_size_sq"   = "HHI \u00D7 DeltaNetworkSize\u00B2",
    # --- controls ---
    "ln_assets"                   = "Firm Size (ln Assets)",
    "roa"                         = "Return on Assets",
    "leverage"                    = "Leverage"
  ),
  gof_map = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                              ~`(1) Model 5 (H1 baseline)`, ~`(2) HHI Quadratic Interaction`,
    "Joint test: HHI moderation = 0",   "",                            joint_moderation_str,
    "Joint test: curvature = 0",        "",                            joint_curvature_str,
    "Number of firms",                  n_firms_q[1],                  n_firms_q[2],
    "Controls",                         "Yes",                         "Yes",
    "Firm FE",                          "Yes",                         "Yes",
    "Industry x Year FE",               "Yes",                         "Yes",
    "Standard errors",                  "Firm-clustered",              "Firm-clustered"
  ),
  title = "Table 8b: HHI Quadratic Interaction in the Network-Expansion Effect",
  output = "table8b_hhi_quadratic.docx"
)

### 4.8 Board size robustness publication table

n_firms_bs <- vapply(
  list(model5, model_boardsize),
  function(m) formatC(get_n_firms(m), format = "d", big.mark = ","),
  character(1)
)

modelsummary(
  list(
    "(1) Model 5 (H1 baseline)" = model5,
    "(2) Model 5 + Board Size"  = model_boardsize
  ),
  stars    = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  coef_map = c(
    "delta_network_size" = "DeltaNetworkSize",
    "board_size"         = "Board Size",
    "ln_assets"          = "Firm Size (ln Assets)",
    "roa"                = "Return on Assets",
    "leverage"           = "Leverage"
  ),
  gof_map = list(
    list(raw = "nobs",          clean = "Observations", fmt = 0),
    list(raw = "r.squared",     clean = "R2",           fmt = 3),
    list(raw = "adj.r.squared", clean = "Adjusted R2",  fmt = 3)
  ),
  add_rows = tribble(
    ~term,                  ~`(1) Model 5 (H1 baseline)`, ~`(2) Model 5 + Board Size`,
    "Number of firms",      n_firms_bs[1],                 n_firms_bs[2],
    "Controls",             "Yes",                         "Yes",
    "Firm FE",              "Yes",                         "Yes",
    "Industry x Year FE",   "Yes",                         "Yes",
    "Standard errors",      "Firm-clustered",              "Firm-clustered"
  ),
  title = "Table 9: Robustness to Board Size Control",
  notes = paste(
    "*, **, *** denote significance at the 10%, 5%, and 1% levels respectively."
  ),
  output = "table9_board_size.docx"
)

