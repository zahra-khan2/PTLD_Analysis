# Load and clean the MR264 demographics and visits datasets.
#
# Sourced by PTLD_Descriptive_Stats.Rmd and Programs/01_Data_Exploration.qmd:
#   source(here::here("Programs", "00_load_clean_data.R"))
#
# Creates in the calling environment:
#   df_demog, df_visits                 (raw SAS imports)
#   df_demog_clean, df_visits_clean     (recoded, labelled)
#   df_6m_visit, df_eot_imaging, df_baseline_imaging, df_symptom_duration
#   df_master                           (6-month cohort with PTLD derived variables)

library(dplyr)
library(haven)
library(labelled)

# ---- Locate the raw data ----------------------------------------------------
# Checks the PTLD_DATA_DIR environment variable (optionally set in .Renviron),
# then the Windows and macOS Box folders.
find_data_dir <- function() {
  candidates <- c(
    Sys.getenv("PTLD_DATA_DIR"),
    file.path("C:/Users", Sys.getenv("USERNAME"), "Box", "PROJECT 00113062-2□ K23 Cluster Analysis"),
    "/Users/zahrakhan/Library/CloudStorage/Box-Box/PROJECT 00113062-2: K23 Cluster Analysis"
  )
  candidates <- candidates[nzchar(candidates) & dir.exists(candidates)]
  if (length(candidates) == 0) {
    stop("PTLD data folder not found. Set PTLD_DATA_DIR in .Renviron.")
  }
  candidates[1]
}

# Case-insensitive match, since the Rmd and qmd use different capitalisation.
find_sas_file <- function(dir, name) {
  files <- list.files(dir, full.names = TRUE)
  hit <- files[tolower(basename(files)) == tolower(name)]
  if (length(hit) != 1) stop("Expected exactly one file named ", name, " in ", dir)
  hit
}

data_dir <- find_data_dir()

# ---- Import -----------------------------------------------------------------
# read_sas() keeps variable labels and the SAS format *name* only; it does not
# decode value labels (that needs the .sas7bcat catalog). Value labels below are
# transcribed by hand from the data dictionary and checked against observed values.
df_demog <- read_sas(find_sas_file(data_dir, "MR264DEMOG.SAS7BDAT"))
df_visits <- read_sas(find_sas_file(data_dir, "MR264VISITS.SAS7BDAT"))

# ---- Helpers ----------------------------------------------------------------
# factor()/case_when() drop the SAS variable label, so reattach it after recoding.
relabel <- function(new_x, old_x) {
  attr(new_x, "label") <- attr(old_x, "label")
  new_x
}
apply_fmt <- function(x, levels, labels) relabel(factor(x, levels = levels, labels = labels), x)

# History/symptom variables coded 0 = No / 1 = Yes / 99 = Unknown.
yn_unk <- function(x) apply_fmt(x, c(0, 1, 99), c("No", "Yes", "Unknown"))

# Blank out a spirometry-derived value unless its test graded A, B, or C.
grade_restrict <- function(x, grade, ok = c("A", "B", "C")) {
  relabel(if_else(grade %in% ok, x, NA), x)
}

# ---- 1. Demographics --------------------------------------------------------
df_demog_clean <- df_demog |>
  mutate(
    sex_at_birth = apply_fmt(sex_at_birth, c(1, 2, 88, 99), c("Male", "Female", "Other", "Unknown")),
    hivstatus = apply_fmt(hivstatus, c(1, 0, 99), c("Positive", "Negative", "Missing or Testing Planned")),
    tb_category = apply_fmt(tb_category, c(1, 2, 3, 4, 5, 88, 99),
      c("New case", "Relapse", "Treatment after failure", "Treatment after loss to follow-up",
        "Transfer in", "Other", "Unknown")),
    resistance_pattern = apply_fmt(resistance_pattern, c(1, 2, 99),
      c("Drug-susceptible (DS-TB)", "Drug resistant (DR-TB)", "Unknown")),
    # Value 7 ("Not known") is a real response, so all seven codes are kept.
    tb_tx_outcomes = apply_fmt(tb_tx_outcomes, 1:7,
      c("Cure", "Treatment Completed", "Treatment failed", "Died (any cause)",
        "Lost to follow-up", "Transferred out from study site", "Not known")),
    dwelling_location = apply_fmt(dwelling_location, c(1, 2, 3), c("City/urban area", "Peri-urban area", "Rural area")),
    type_of_previous_tb = apply_fmt(type_of_previous_tb, c(1, 2, 3, 99),
      c("Pulmonary", "Extrapulmonary", "Pulmonary and extrapulmonary", "Unknown")),
    recent_tb_tx_outcome = apply_fmt(recent_tb_tx_outcome, c(1, 2, 3, 4, 5, 6, 99),
      c("Cured", "Treatment completed", "Treatment failed", "Lost to follow-up",
        "Transferred out", "Not evaluated", "Unknown")),
    place_death = apply_fmt(place_death, c(1, 2, 88, 99), c("Home", "Hospital", "Other, specify", "Unknown")),
    death_tb_related = apply_fmt(death_tb_related, 1:6,
      c("Related/Defined", "Likely", "Possible", "Unlikely/Doubtful", "Not related", "Not applicable")),
    death_medical_tx = apply_fmt(death_medical_tx, 1:6,
      c("Related/Defined", "Likely", "Possible", "Unlikely/Doubtful", "Not related", "Not applicable")),
    medical_cod = apply_fmt(medical_cod, 1:3,
      c("Antiretroviral treatment", "Antituberculosis treatment", "Other medical treatment, specify")),
    whendied = apply_fmt(whendied, 1:5,
      c("Before month 1", "Before month 2", "Before EOT", "Before 6 month post", "Before 12 month post")),
    duration_intensive = apply_fmt(duration_intensive, c(1, 88), c("2 months (standard)", "Other duration, specify")),
    duration_maintenance = apply_fmt(duration_maintenance, c(1, 88), c("4 months (standard)", "Other duration, specify")),
    death = apply_fmt(death, c(0, 1), c("No", "Yes")),
    across(c(previous_tb_treated, asthma_hx, copd_hx, pulmonary_fibrosis_hx,
             pulmonary_hypertension_hx, diabetes_hx, tb_tx_failure,
             microbiological_testing, additional_chest_xray, sudden_death,
             death_unexpected, RecurrenceAfterEOT, TxFailAfterEOT),
           yn_unk),
    region = apply_fmt(region, c("CA", "CN", "EA", "WA"),
      c("Central Africa", "Central/South America", "East Africa", "West Africa"))
  )

# ---- 2. Visits --------------------------------------------------------------
df_visits_clean <- df_visits |>
  mutate(
    redcap_event_name = apply_fmt(redcap_event_name,
      c("multivisit_forms_arm_1", "baseline_arm_1", "month_1_arm_1", "month_2_arm_1",
        "end_of_tx_arm_1", "6m_posttx_arm_1", "12m_posttx_arm_1", "18m_posttx_arm_1",
        "24m_posttx_arm_1", "tx_frw_arm_1"),
      c("Multi-Visit-Forms", "Baseline", "Month 1", "Month 2", "End of TX", "6-M Post-TX",
        "12-M Post-TX", "18-M Post-TX", "24-M Post-TX", "Tx F/R/W")),
    region = apply_fmt(region, c("CA", "CN", "EA", "WA"),
      c("Central Africa", "Central/South America", "East Africa", "West Africa")),

    # Symptom and test-result flags (0/1)
    AnyRespSymptoms = apply_fmt(AnyRespSymptoms, c(0, 1), c("No", "Yes")),
    PersistentRespSymptoms = apply_fmt(PersistentRespSymptoms, c(0, 1), c("No", "Yes")),
    hypoxemia = apply_fmt(hypoxemia, c(0, 1), c("No", "Yes")),
    S2SExertHypoxemia = apply_fmt(S2SExertHypoxemia, c(0, 1), c("No", "Yes")),
    S2SRestingHypoxemia = apply_fmt(S2SRestingHypoxemia, c(0, 1), c("No", "Yes")),
    CurrentAlcohol = apply_fmt(CurrentAlcohol, c(0, 1), c("No", "Yes")),
    CurrentTobacco = apply_fmt(CurrentTobacco, c(0, 1), c("No", "Yes")),
    CurrentInhalants = apply_fmt(CurrentInhalants, c(0, 1), c("No", "Yes")),

    # Symptom and adherence flags (0/1/99)
    across(c(chest_pain, cough, haemoptysis, dyspnea, ab_pain, missed_tb_dose,
             missed_dose_last_thirty), yn_unk),

    # Spirometry. Value 99 is a real response for the first two variables.
    obstructive_pattern = apply_fmt(obstructive_pattern, c(1, 2, 99), c("Yes", "No", "Unknown")),
    restrictive_pattern = apply_fmt(restrictive_pattern, c(1, 2, 99), c("Yes", "No", "Unknown")),
    # 99 also occurs for broncho_response; not in the data dictionary's format, but
    # treated as Unknown here to match the convention used elsewhere.
    broncho_response = apply_fmt(broncho_response, c(1, 2, 3, 99), c("No change", "Improved", "Normalized", "Unknown")),
    fev1_severity = apply_fmt(fev1_severity, c(1, 2, 3, 4), c("80%-100%", "50-80%", "30-50%", "<30%")),
    spirometry_grade = apply_fmt(spirometry_grade, c(1, 2, 3, 4, 6, 5), c("A", "B", "C", "D", "E", "F")),
    spirometry_grade_2 = apply_fmt(spirometry_grade_2, c(1, 2, 3, 4, 6, 5), c("A", "B", "C", "D", "E", "F")),
    interpreter = apply_fmt(interpreter, c(1, 2, 3, 88, 99),
      c("Spirometry technician", "Pneumologist", "Spirometer itself", "Other", "Unknown")),
    complete_spirometry = apply_fmt(complete_spirometry, c(1, 2, 3), c("Yes", "No", "Not done/not applicable")),
    complete_spirometry_n = apply_fmt(complete_spirometry_n, c(1, 2, 3, 4, 88),
      c("Too sick", "Delirious/Demented/Confused",
        "Has contraindication (recent MI, surgery, PE, hemoptysis)",
        "Attempted, but unable to get good quality test", "Other")),
    complete_sit_test = apply_fmt(complete_sit_test, c(1, 2, 3), c("Yes", "No", "Not done/not applicable")),
    complete_sit_test_n = apply_fmt(complete_sit_test_n, c(1, 2, 3, 88),
      c("Too sick", "Delirious/Demented/Confused",
        "Has lower extremity injury that prevents standing", "Other")),

    # Smoking and tobacco
    Smoker = apply_fmt(Smoker, c(0, 1, 2), c("Never smoker", "Current smoker", "Past smoker")),
    tobacco_hx = apply_fmt(tobacco_hx, c(0, 1, 2), c("Never Used Tobacco", "Current Tobacco User", "Past Tobacco User")),
    current_smoker = apply_fmt(current_smoker, c(1, 2, 99), c("Yes", "No", "Unknown")),
    past_smoker = apply_fmt(past_smoker, c(1, 2, 99), c("Yes", "No", "Unknown")),
    packsperday = apply_fmt(packsperday, 1:5, c("<=1/2 ppd", ">1/2 - 1 ppd", "1 - 1.5 ppd", ">1.5 - 2 ppd", ">2 ppd")),
    number_cigarettes = apply_fmt(number_cigarettes, c(1, 2, 3, 4, 5, 6, 7, 8, 99),
      c("Less than 1", "1-4", "5-10", "11-20", "21-30", "31-40", "More than 40",
        "Other forms of tobacco, not cigarettes", "Unknown")),

    # Chest x-ray
    xray_performed = apply_fmt(xray_performed, c(1, 2, 99), c("Yes", "No", "Unknown")),
    patient_identification = apply_fmt(patient_identification, c(1, 2), c("Appropriate", "Not appropriate")),
    rotation = apply_fmt(rotation, c(1, 2), c("Absence or minimal", "Not acceptable")),
    penetration = apply_fmt(penetration, c(1, 2), c("Good (vertebra visible behind heart)", "Not acceptable")),
    inspiriation = apply_fmt(inspiriation, c(1, 2), c("Good (8th or 9th posterior rib visible)", "Not acceptable")),
    xray_result = apply_fmt(xray_result, c(1, 2), c("Normal (in both lungs)", "Abnormal")),
    defective_lung_flelds = apply_fmt(defective_lung_flelds, c(1, 2, 99), c("Yes", "No", "Unknown")),
    # Value 3 ("Not possible to determine based on test") is a real response here.
    across(c(cavitation, miliary_lesions, alveolar_opacity, interstitial_opacity,
             calcification, adenopathy, cardiac_silhouette, pleural_effusion, nodules_masses),
           ~apply_fmt(., c(1, 2, 3), c("Yes (present)", "No (absent)", "Not possible to determine based on test"))),
    across(c(cavitation_y, alveolar_opacity_y, interstitial_opacity_y),
           ~apply_fmt(., c(1, 2), c("Unilateral", "Bilateral"))),
    nodules_masses_y = apply_fmt(nodules_masses_y, c(1, 2), c("Single", "Multiple")),
    lesion_size = apply_fmt(lesion_size, c(1, 2, 3), c("<1 cm", "1-5 cm", ">5 cm")),

    # PHQ-9
    across(c(phq9_1, phq9_2, phq9_3, phq9_4, phq9_5, phq9_6, phq9_7, phq9_8, phq9_9),
           ~apply_fmt(., c(0, 1, 2, 3), c("Not at all", "Several days", "More than half the days", "Nearly every day"))),
    phq9_how_difficult = apply_fmt(phq9_how_difficult, c(1, 2, 3, 4),
      c("Not difficult at all", "Somewhat difficult", "Very difficult", "Extremely difficult")),

    # SGRQ
    sgrq_curr_health = apply_fmt(sgrq_curr_health, c(1, 2, 3, 4, 5), c("Very good", "Good", "Fair", "Poor", "Very Poor")),
    across(c(sgrq_q1_cough, sgrq_q1_sputum, sgrq_q1_breath, sgrq_q1_attacks),
           ~apply_fmt(., c(1, 2, 3, 4, 0),
                      c("Most days a week", "Several days a week", "A few days a month",
                        "Only with chest infections", "Not at all"))),
    sgrq_attacks = apply_fmt(sgrq_attacks, c(1, 2, 3, 4, 0), c("More than 3 attacks", "3 attacks", "2 attacks", "1 attack", "No attack")),
    sgrq_attack_duration = apply_fmt(sgrq_attack_duration, c(1, 2, 3, 4), c("A week or more", "3 or more days", "1 or 2 days", "Less than a day")),
    sgrq_good_days = apply_fmt(sgrq_good_days, c(0, 1, 2, 3, 4),
      c("No good days", "1 or 2 good days", "3 or 4 good days", "Nearly every day is good", "Every day is good")),
    sgrq_condition = apply_fmt(sgrq_condition, c(1, 2, 3, 4),
      c("The most important problem I have", "Causes me quite a lot of problem", "Causes me a few problems", "Causes no problem")),
    sgrq_employment = apply_fmt(sgrq_employment, c(1, 2, 3),
      c("Chest trouble made me stop work altogether", "Chest trouble interferes with/changed my work", "Chest trouble does not affect my work")),
    sgrq_affecting_chest = apply_fmt(sgrq_affecting_chest, c(1, 2, 3, 4),
      c("Does not stop me doing anything I would like to do",
        "Stops me doing one or two things I would like to do",
        "Stops me doing most of the things I would like to do",
        "Stops me doing everything I would like to do")),
    sgrq_wheeze = apply_fmt(sgrq_wheeze, c(0, 1, 99), c("No", "Yes", "Unknown")),
    # Symptom subscale is built from radio/select items, so NA reflects real item-level
    # missingness (Activity and Impact are mostly checkboxes that default to 0).
    sgrq_genuinely_administered = !is.na(SGRQ_SYMPTOM_SCORE),

    # ASSIST
    across(c(assist3_q1a_sc, assist3_q1b_sc, assist3_q1c_sc, assist3_q1d_sc, assist3_q1e_sc,
             assist3_q1f_sc, assist3_q1g_sc, assist3_q1h_sc, assist3_q1i_sc, assist3_q1j_sc),
           ~apply_fmt(., c(0, 3), c("No", "Yes"))),
    across(c(assist3_q2a_sc, assist3_q2b_sc, assist3_q2c_sc, assist3_q2d_sc, assist3_q2e_sc,
             assist3_q2f_sc, assist3_q2g_sc, assist3_q2h_sc, assist3_q2i_sc, assist3_q2j_sc),
           ~apply_fmt(., c(0, 2, 3, 4, 6), c("Never", "Once or Twice", "Monthly", "Weekly", "Daily or Almost Daily")))
  ) |>
  # Per team meeting guidance: lung-function classification and raw spirometry
  # values are kept only for acceptable quality grades (A, B, C). Pre-bronchodilator
  # measures use spirometry_grade; post-bronchodilator ("_2") use spirometry_grade_2.
  mutate(
    obstructive_pattern = if_else(spirometry_grade %in% c("A", "B", "C"), obstructive_pattern, NA),
    restrictive_pattern = if_else(spirometry_grade %in% c("A", "B", "C"), restrictive_pattern, NA),
    across(c(fev1_liters, fvc_liters, fef_liters, fev1_severity, pef_liters_per_sec),
           ~ grade_restrict(.x, spirometry_grade)),
    across(c(fev1_liters_2, fvc_liters_2, fef_liters_2, pef_liters_per_sec_2),
           ~ grade_restrict(.x, spirometry_grade_2))
  ) |>
  set_variable_labels(
    SGRQ_TOTAL_SCORE = "SGRQ Total Score",
    phq9_total = "PHQ-9 Total Score (Depression)",
    min_completion_rate = "Sit-to-Stand: Repetitions (1 min)",
    S2SExertHypoxemia = "Sit-to-Stand: Exertional Hypoxemia",

    complete_spirometry = "Lung Function Tests Completed",
    obstructive_pattern = "Obstructive Spirometry Pattern",
    restrictive_pattern = "Restrictive Spirometry Pattern",
    hypoxemia = "Resting Hypoxemia (SpO2 < 90%)",
    AnyRespSymptoms = "Any Respiratory Symptoms",
    PersistentRespSymptoms = "Chronic/Persistent Respiratory Symptoms",

    Smoker = "Current Smoking Status",
    tobacco_hx = "Tobacco Use History",
    packsperday = "Packs per Day",
    a1c_percent = "Hemoglobin A1c (%)",
    missed_dose_last_thirty = "Missed TB Dose (Last 30 Days)",
    fev1_liters = "FEV1 (Liters)",
    fvc_liters = "FVC (Liters)"
  )

# ---- 3. Derived visit subsets -----------------------------------------------
df_6m_visit <- df_visits_clean |>
  filter(redcap_event_name == "6-M Post-TX")

df_eot_imaging <- df_visits_clean |>
  filter(redcap_event_name == "End of TX") |>
  select(
    patient,
    eot_cavitation = cavitation,
    eot_nodules_masses = nodules_masses,
    eot_alveolar_opacity = alveolar_opacity,
    eot_pleural_effusion = pleural_effusion,
    eot_percentage_affected_lung = percentage_affected_lung
  ) |>
  set_variable_labels(
    eot_cavitation = "CXR (EOT): Cavitation",
    eot_nodules_masses = "CXR (EOT): Nodules or Masses",
    eot_alveolar_opacity = "CXR (EOT): Alveolar Opacity",
    eot_pleural_effusion = "CXR (EOT): Pleural Effusion"
  )

df_baseline_imaging <- df_visits_clean |>
  filter(redcap_event_name == "Baseline") |>
  select(
    patient,
    baseline_cavitation = cavitation,
    baseline_percentage_affected_lung = percentage_affected_lung
  )

# Duration of symptoms before TB treatment. Contains data-entry problems (negative
# values and durations of several years); included unfiltered and should be
# reviewed before modelling.
df_symptom_duration <- df_demog |>
  transmute(
    patient,
    duration_symptoms_days = as.numeric(date_tb_tx_initiation - symptom_start_date)
  )

# ---- 4. Master cohort and PTLD derived variables ----------------------------
df_master <- df_demog_clean |>
  inner_join(df_6m_visit, by = c("patient", "region")) |>
  left_join(df_eot_imaging, by = "patient") |>
  left_join(df_baseline_imaging, by = "patient") |>
  left_join(df_symptom_duration, by = "patient") |>
  mutate(
    # Antecedent requirements. Missing or "Unknown" recurrence/failure is not disqualifying.
    successful_tx = if_else(tb_tx_outcomes %in% c("Cure", "Treatment Completed"), "Yes", "No"),
    no_active_tb = if_else(is.na(RecurrenceAfterEOT) | RecurrenceAfterEOT != "Yes", "Yes", "No"),
    no_tx_fail = if_else(is.na(TxFailAfterEOT) | TxFailAfterEOT != "Yes", "Yes", "No"),
    antecedent_met = if_else(successful_tx == "Yes" & no_active_tb == "Yes" & no_tx_fail == "Yes", "Yes", "No"),

    # PTLD domains (NA when the underlying data are missing)
    domain_symptoms = case_when(
      PersistentRespSymptoms == "Yes" ~ 1,
      PersistentRespSymptoms == "No" ~ 0,
      TRUE ~ NA_real_
    ),

    domain_lung_function = case_when(
      obstructive_pattern == "Yes" | restrictive_pattern == "Yes" ~ 1,
      obstructive_pattern == "No" & restrictive_pattern == "No" ~ 0,
      TRUE ~ NA_real_
    ),

    # Imaging is not collected at 6 months, so this domain is 0 for the cohort.
    domain_imaging = 0,

    ptld_classification = case_when(
      antecedent_met == "No" ~ "Excluded: Antecedent criteria not met",
      domain_symptoms + domain_lung_function >= 2 ~ "Post-tuberculosis lung disease",
      domain_symptoms + domain_lung_function == 1 ~ "Post-tuberculosis lung abnormality",
      domain_symptoms == 0 & domain_lung_function == 0 ~ "No PTLD or abnormality",
      TRUE ~ NA_character_
    ),

    ptld_subcategory = case_when(
      ptld_classification == "Post-tuberculosis lung disease" ~ "Lung function and symptoms without imaging",
      ptld_classification == "Post-tuberculosis lung abnormality" & domain_lung_function == 1 ~ "Only lung function",
      ptld_classification == "Post-tuberculosis lung abnormality" & domain_symptoms == 1 ~ "Only symptoms",
      TRUE ~ ptld_classification
    )
  ) |>
  set_variable_labels(
    successful_tx = "Requirement 1: Successfully Treated (Cured/Completed)",
    no_active_tb = "Requirement 2a: No Active TB (No Recurrence)",
    no_tx_fail = "Requirement 2b: No Active TB (No Post-EOT Failure)",
    antecedent_met = "ALL Antecedent Requirements Met (Eligible for PTLD Evaluation)",
    domain_symptoms = "PTLD Domain: Persistent Respiratory Symptoms Met",
    domain_lung_function = "PTLD Domain: Abnormal Lung Function Met",
    domain_imaging = "PTLD Domain: Imaging Abnormality Met",
    ptld_classification = "PTLD Consensus Classification",
    ptld_subcategory = "PTLD Sub-category (Domains)",
    duration_symptoms_days = "Duration of Symptoms Prior to TB Treatment (days)",

    region = "Study Region",
    current_age = "Age (years)",
    sex_at_birth = "Sex at Birth",
    hivstatus = "HIV Status",
    bmi = "Body Mass Index",
    bsa = "Body Surface Area",
    tb_category = "Previous TB Classification",
    resistance_pattern = "Drug Susceptibility",
    asthma_hx = "History of Asthma",
    copd_hx = "History of COPD",
    diabetes_hx = "History of Diabetes",
    tb_tx_outcomes = "TB Treatment Outcome",
    dwelling_location = "Dwelling Location",
    previous_tb_treated = "Previous TB Treated"
  )
