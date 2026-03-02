################################################################################
##### AMPSCZ Ultimate Master: Full MRI & Selective Clinical Integration #####
################################################################################

################################################################################
# [AMPSCZ 데이터 병합 및 전처리 주의사항]
#
# 1. ID 정규화 (ID Normalization)
#    - 문제: 사이트/파일별로 ID 포맷(공백, 대문자 등)이 미세하게 달라 Join 실패 발생.
#    - 해결: 모든 ID는 toupper(str_trim()) 처리 후 병합할 것.
#
# 2. Penn CNB: 중복 Baseline 및 알맹이 행 선택
#    - 문제: 참여자당 baseline이 여러 줄 존재하며, 데이터가 없는 '껍데기' 행이 섞여 있음.
#    - 해결: cnb_er40_cr 변수가 NA가 아닌 '실제 데이터 행'만 필터링 후 중복 제거(distinct).
#
# 3. 인종(Race) 변수: 체크박스 매핑 & 안전장치
#    - 문제: REDCap 체크박스(____1~8)가 사이트 파일에 따라 누락되어 에러 유발 가능.
#    - 해결: 존재 여부 체크 후 없는 컬럼은 0으로 생성(Loop 활용) -> 핵심어(White, Black 등) 매핑.
#
# 4. 변수명 표준화 (Harmonization)
#    - 문제: 원본 변수명이 분석 스크립트와 불일치.
#    - 해결: cohort -> phenotype, gender -> sex 로 즉시 변경하여 호환성 유지.
#
# 5. MRI 전수 보존 (Full ROI Integration)
#    - 문제: MRI 변수는 수백 개이므로 선택적 추출이 비효율적임.
#    - 해결: REDCap/CNB는 추려서 가져오되, MRI는 ID 정제 후 파일 전체(everything)를 Join.
#
# 6. 최종 분석군 확정 (Recruited Only)
#    - 문제: 연구 중도 탈락자나 미등록 인원 포함.
#    - 해결: 모든 병합 완료 후 최종 단계에서 recruited == 1 필터로 N수 확정.
################################################################################

################################################################################
##### AMPSCZ 전처리 최종: 모집 인원(Recruited) 엄격 필터링 및 결측치 처리 #####
################################################################################

library(tidyverse)

# 1. 경로 설정
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
cnb_path <- "C:/Users/Hanson Lee/Desktop/NDA3/date_shifted_20241216.csv"

# ==============================================================================
# 2. [단계 1] REDCap 데이터 로드 (기존 동일)
# ==============================================================================
load_and_standardize <- function(filename, site_label) {
  raw <- read_csv(filename, col_types = cols(.default = "c"), show_col_types = FALSE) %>% 
    rename_all(tolower)
  raw <- raw %>%
    mutate(across(everything(), ~ replace(., . %in% c("-300", "-900", "-3", "-9", "-999"), NA)))
  id_col <- intersect(c("subject_id", "subjectid", "src_subject_id"), names(raw))[1]
  df <- data.frame(
    subject_id = toupper(str_trim(str_remove(raw[[id_col]], "sub-"))),
    site       = site_label,
    sex        = if("gender" %in% names(raw)) raw$gender else if("chrdemo_sexassigned" %in% names(raw)) raw$chrdemo_sexassigned else NA_character_,
    phenotype  = if("cohort" %in% names(raw)) toupper(raw$cohort) else NA_character_,
    age_raw    = if("age_at_consent" %in% names(raw)) raw$age_at_consent else NA_character_,
    recruited  = if("recruited" %in% names(raw)) suppressWarnings(as.numeric(raw$recruited)) else NA_real_,
    stringsAsFactors = FALSE
  )
  for (i in 1:15) {
    d1_vars <- c(paste0("chrpsychs_scr_", i, "d1"), paste0("chrpsychs_fu_", i, "d1"), paste0("hcpsychs_fu_", i, "d1"))
    found_d1 <- intersect(d1_vars, names(raw))[1]
    df[[paste0("p_", i, "d1")]] <- if(!is.na(found_d1)) suppressWarnings(as.numeric(raw[[found_d1]])) else NA_real_
    d2_vars <- c(paste0("chrpsychs_scr_", i, "d2"), paste0("chrpsychs_fu_", i, "d2"), paste0("hcpsychs_fu_", i, "d2"))
    found_d2 <- intersect(d2_vars, names(raw))[1]
    df[[paste0("p_", i, "d2")]] <- if(!is.na(found_d2)) suppressWarnings(as.numeric(raw[[found_d2]])) else NA_real_
  }
  df$sofas_curr  <- suppressWarnings(as.numeric(with(raw, coalesce(get0("chrsofas_currscore"), get0("chrsofas_currscore_fu"), get0("chrscid_a74"), get0("sofas_currscore")))))
  df$sofas_low   <- suppressWarnings(as.numeric(with(raw, coalesce(get0("chrsofas_currscore12mo"), get0("chrsofas_currscore12mo_fu"), get0("chrscid_a78")))))
  df$gfs_soc     <- if("chrgfs_gf_social_scale" %in% names(raw)) suppressWarnings(as.numeric(raw$chrgfs_gf_social_scale)) else NA_real_
  df$gfs_overall <- if("chrgfs_overallsat" %in% names(raw)) suppressWarnings(as.numeric(raw$chrgfs_overallsat)) else NA_real_
  df$iq_fsiq <- if("iq_fsiq" %in% names(raw)) suppressWarnings(as.numeric(raw$iq_fsiq)) else NA_real_
  for(k in 1:11) {
    nk <- paste0("chrnsipr_item", k, "_rating")
    df[[paste0("nsi_", k)]] <- if(nk %in% names(raw)) suppressWarnings(as.numeric(raw[[nk]])) else NA_real_
  }
  return(df)
}

df_merged_raw <- bind_rows(
  load_and_standardize("AMPSCZ-combined-redcap_baseline_PRESCIENT-day1to1.csv", "Prescient"),
  load_and_standardize("AMPSCZ-combined-redcap_baseline_ProNET-day1to1.csv", "Pronet")
)

# ==============================================================================
# 3. [단계 2] 필터링 및 임상 점수 계산 (기존 동일)
# ==============================================================================
safe_row_sum <- function(data) ifelse(rowSums(!is.na(data)) == 0, NA_real_, rowSums(data, na.rm = TRUE))

df_clinical_final <- df_merged_raw %>%
  filter(!is.na(recruited) & recruited == 1) %>% 
  mutate(
    psychs_pos_tot = safe_row_sum(select(., matches("^p_\\d+d1$"))),
    sips_p1 = pmax(p_1d1, p_3d1, p_4d1, p_5d1, p_6d1, na.rm = TRUE),
    sips_p2 = p_2d1,
    sips_p3 = pmax(p_7d1, p_8d1, na.rm = TRUE),
    sips_p4 = pmax(p_9d1, p_10d1, p_11d1, p_12d1, p_13d1, p_14d1, na.rm = TRUE),
    sips_p5 = p_15d1,
    sips_pos_tot = safe_row_sum(cbind(sips_p1, sips_p2, sips_p3, sips_p4, sips_p5)),
    caarms_p1 = p_1d1 * p_1d2,
    caarms_p2 = pmax(p_2d1*p_2d2, p_3d1*p_3d2, p_4d1*p_4d2, p_5d1*p_5d2, p_6d1*p_6d2, p_7d1*p_7d2, p_8d1*p_8d2, na.rm = TRUE),
    caarms_p3 = pmax(p_9d1*p_9d2, p_10d1*p_10d2, p_11d1*p_11d2, p_12d1*p_12d2, p_13d1*p_13d2, p_14d1*p_14d2, na.rm = TRUE),
    caarms_p4 = p_15d1 * p_15d2,
    caarms_pos_tot = safe_row_sum(cbind(caarms_p1, caarms_p2, caarms_p3, caarms_p4)),
    nsi_motivation = rowMeans(select(., nsi_1:nsi_7), na.rm = TRUE),
    nsi_expression = rowMeans(select(., nsi_8:nsi_11), na.rm = TRUE),
    nsi_total      = safe_row_sum(select(., nsi_1:nsi_11)),
    age = floor(as.numeric(age_raw))
  )

# ==============================================================================
# 4. [단계 4] MRI 데이터 처리 (업데이트: 피질 부피 volume_... 추가)
# ==============================================================================

# 1) Subcortical GMV 데이터 처리
df_gmv <- read_csv("gmv_data_with_etiv.csv", show_col_types = FALSE) %>% 
  mutate(subject_id = toupper(str_trim(str_remove(subject_id, "sub-")))) %>%
  mutate(estimatedtotalintracranialvol = suppressWarnings(as.numeric(eTIV))) %>%
  distinct(subject_id, .keep_all = TRUE)

# 2) Cortical Volume 데이터 처리 (LOFC, MOFC, Insula 등 부피) [새로 추가]
df_vol <- read_csv("volume_data_with_mean.csv", show_col_types = FALSE) %>% 
  mutate(subject_id = toupper(str_trim(str_remove(subject_id, "sub-")))) %>%
  distinct(subject_id, .keep_all = TRUE)

# 3) Thickness 데이터 처리 및 평균 두께 계산
df_thick <- read_csv("thickness_data_with_mean.csv", show_col_types = FALSE) %>% 
  mutate(subject_id = toupper(str_trim(str_remove(subject_id, "sub-")))) %>%
  distinct(subject_id, .keep_all = TRUE)

lh_cols <- names(df_thick)[str_detect(names(df_thick), "^lh_thick_")]
rh_cols <- names(df_thick)[str_detect(names(df_thick), "^rh_thick_")]
df_thick$lh_meanglobalthickness <- rowMeans(df_thick[, lh_cols], na.rm = TRUE)
df_thick$rh_meanglobalthickness <- rowMeans(df_thick[, rh_cols], na.rm = TRUE)
df_thick$overall_meanthickness <- (df_thick$lh_meanglobalthickness + df_thick$rh_meanglobalthickness) / 2

# 4) MRI 모든 파일 결합 및 ROI 변수 추출
df_mri_final <- df_gmv %>%
  left_join(df_vol, by = "subject_id") %>%
  left_join(df_thick, by = "subject_id") %>%
  select(
    subject_id, 
    estimatedtotalintracranialvol, 
    overall_meanthickness,
    lh_meanglobalthickness, 
    rh_meanglobalthickness,
    
    # [GMV - Subcortical]
    `vol_Left-Accumbens-area`, `vol_Right-Accumbens-area`,
    `vol_Left-Hippocampus`, `vol_Right-Hippocampus`,
    `vol_Left-VentralDC`, `vol_Right-VentralDC`,
    `vol_Left-Amygdala`, `vol_Right-Amygdala`,
    
    # [GMV - Cortical Volume] 추가됨
    lh_volume_lateralorbitofrontal, rh_volume_lateralorbitofrontal,
    lh_volume_medialorbitofrontal, rh_volume_medialorbitofrontal,
    lh_volume_insula, rh_volume_insula,
    lh_volume_rostralanteriorcingulate, rh_volume_rostralanteriorcingulate,
    lh_volume_temporalpole, rh_volume_temporalpole,
    
    # [CT - Thickness]
    lh_thick_lateralorbitofrontal, rh_thick_lateralorbitofrontal,
    lh_thick_medialorbitofrontal, rh_thick_medialorbitofrontal,
    lh_thick_insula, rh_thick_insula,
    lh_thick_rostralanteriorcingulate, rh_thick_rostralanteriorcingulate,
    lh_thick_temporalpole, rh_thick_temporalpole
  )

# ==============================================================================
# 5. [단계 4] CNB 데이터 처리 (기존 동일)
# ==============================================================================
df_cnb_final <- read_csv(cnb_path, show_col_types = FALSE) %>% 
  rename_all(tolower) %>% 
  filter(str_detect(visit, "baseline")) %>%
  mutate(subject_id = toupper(str_trim(str_remove(src_subject_id, "sub-")))) %>%
  arrange(subject_id, is.na(cnb_er40_cr)) %>% 
  select(subject_id, cnb_er40_cr, cnb_er40_rtcr,
         cnb_er40_ang, cnb_er40_fear, cnb_er40_hap, cnb_er40_noe, cnb_er40_sad) %>% 
  distinct(subject_id, .keep_all = TRUE)

# [단계 6] 마스터 파일 합체 섹션 수정
final_master <- df_clinical_final %>%
  left_join(df_mri_final, by = "subject_id") %>%
  left_join(df_cnb_final, by = "subject_id") %>%
  mutate(
    # subject_id의 앞 2글자를 추출하여 univ 칼럼 생성 (예: YA1234 -> YA)
    univ = substr(subject_id, 1, 2)
  ) %>%
  select(
    subject_id, site, univ, phenotype, sex, age, # univ 추가
    psychs_pos_tot, sips_p1, sips_p2, sips_p3, sips_p4, sips_p5, sips_pos_tot,
    caarms_p1, caarms_p2, caarms_p3, caarms_p4, caarms_pos_tot,
    nsi_motivation, nsi_expression, nsi_total,
    sofas_curr, sofas_low, gfs_soc, gfs_overall, iq_fsiq,
    cnb_er40_cr, cnb_er40_rtcr, 
    cnb_er40_ang, cnb_er40_fear, cnb_er40_hap, cnb_er40_noe, cnb_er40_sad,
    estimatedtotalintracranialvol, overall_meanthickness,
    lh_meanglobalthickness, rh_meanglobalthickness,
    everything(), 
    -recruited, -age_raw, 
    -matches("^p_\\d+d[12]$"), 
    -matches("^nsi_\\d+$")
  )

write_csv(final_master, "AMPSCZ_Final_Master_Filtered.csv")

cat("\n--- [마스터 파일 전처리 최종 완료] ---\n")
cat("1. 전체 모집 인원 (Recruited=1):", nrow(final_master), "명\n")
cat("2. 피질 부피(Cortical GMV) 변수 결합 완료\n")







##### demographics분석 2집단 12/1/25 #####
##### Demographics Analysis (ER40 대상자, Rounding applied) #####
##### Updated: 12/1/25 #####

library(tidyverse)
library(rstatix) 

# ==============================================================================
# 1. 데이터 로드 및 전처리
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")

# [수정됨] 통합된 파일 로드
df <- read_csv("AWS_Corrected_AMPSCZ.csv", show_col_types = FALSE)

analysis_df <- df %>%
  # 1. 그룹 필터링
  filter(phenotype %in% c("CHR", "HC")) %>%
  
  # 2. [중요] ER40 점수가 없는 사람(NA) 제외
  filter(!is.na(cnb_er40_cr)) %>%
  # 2-1. AWS에 없는 데이터 빼기기
  filter(excluded == "No") %>%
  
  # 3. 변수 전처리
  mutate(
    phenotype = factor(phenotype, levels = c("HC", "CHR")),
    iq_fsiq = suppressWarnings(as.numeric(iq_fsiq)), 
    age = as.numeric(age)
  )

print("=========================================")
print(paste(">>> 분석 대상 N수 (ER40 점수 보유자):", nrow(analysis_df)))
print(">>> 그룹별 분포:")
print(table(analysis_df$phenotype))
print("=========================================")


# ==============================================================================
# 2. 연속형 변수 분석 함수 (Mean, SD 소수점 2자리 고정)
# ==============================================================================

run_ttest <- function(data, var_name, group_var = "phenotype") {
  
  if(!var_name %in% names(data)) {
    print(paste("Error:", var_name, "변수가 데이터에 없습니다."))
    return(NULL)
  }
  
  formula <- as.formula(paste(var_name, "~", group_var))
  
  # 1) 기술통계 (Mean, SD) - [소수점 2자리 반올림 적용]
  desc <- data %>%
    group_by(!!sym(group_var)) %>%
    summarise(
      # round(값, 2)를 사용하여 둘째 자리까지 표현
      Mean = round(mean(!!sym(var_name), na.rm = TRUE), 2),
      SD   = round(sd(!!sym(var_name), na.rm = TRUE), 2),
      N    = sum(!is.na(!!sym(var_name)))
    )
  
  print(paste(">>> [", var_name, "] Group Statistics <<<"))
  print(desc)
  
  # 2) T-test 수행
  t_res <- t.test(formula, data = data)
  
  # 3) Effect Size
  eff_res <- data %>% 
    cohens_d(formula, var.equal = FALSE)
  
  print(">>> T-test Result <<<")
  print(t_res)
  print(">>> Effect Size (Cohen's d) <<<")
  print(eff_res) 
  
  cat("--------------------------------------------------------\n")
}

# (1) Age 분석
run_ttest(analysis_df, "age")

# (2) IQ (iq_fsiq) 분석
run_ttest(analysis_df, "iq_fsiq")


# ==============================================================================
# 3. 범주형 변수 분석 (Chi-square)
# ==============================================================================
print(">>> [Sex] Chi-square Analysis <<<")

table_sex <- table(analysis_df$sex, analysis_df$phenotype)
print("--- Cross Table ---")
print(table_sex)

chisq_res <- chisq.test(table_sex)
print(chisq_res)

cramer_val <- cramer_v(table_sex)
print(paste(">>> Effect Size (Cramer's V):", round(cramer_val, 3)))

cat("--------------------------------------------------------\n")


# ==============================================================================
# 4. 인종(Race) 빈도 분석
# ==============================================================================
print(">>> [Race] Frequency Analysis <<<")

race_summary <- analysis_df %>%
  filter(!is.na(race)) %>%
  group_by(phenotype, race) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  group_by(phenotype) %>%
  mutate(
    Total = sum(Count),
    # 퍼센트도 소수점 2자리로 반올림
    Percentage = round((Count / Total) * 100, 2)
  ) %>%
  arrange(phenotype, desc(Count))

print("--- Race Summary Table ---")
print(race_summary)

print("--- Race Wide Format ---")
race_wide <- race_summary %>%
  select(phenotype, race, Count) %>%
  pivot_wider(names_from = phenotype, values_from = Count, values_fill = 0)

print(race_wide)









##### 2026-02-19 Bilateral 분석 (최종 통합본) #####
################################################################################
##### AMPSCZ 2-Group Analysis: Bilateral MRI & Full Clinical (Final Fixed) #####
################################################################################

library(tidyverse)
library(broom)
library(emmeans)
library(patchwork)
library(car)

# ==============================================================================
# 1. 데이터 로드 및 Bilateral 변수 생성
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df_raw <- read_csv("AWS_Corrected_AMPSCZ.csv", show_col_types = FALSE)

analysis_df <- df_raw %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  # AWS에 없는 데이터 빼기기
  filter(excluded == "No") %>%
  mutate(
    phenotype = factor(phenotype, levels = c("HC", "CHR")),
    sex = factor(sex),
    univ = factor(univ), # univ를 범주형 변수로 변환 (필수)
    across(where(is.character) & !any_of(c("subject_id", "site", "univ", "sex", "phenotype")), 
           ~ suppressWarnings(as.numeric(.)))
  )

# 안전한 합산/평균 함수
safe_bilat_sum <- function(d, left, right) {
  if(all(c(left, right) %in% names(d))) return(d[[left]] + d[[right]])
  return(rep(NA_real_, nrow(d)))
}

analysis_df <- analysis_df %>%
  mutate(
    # ... Reward Circuit Bilateral (Volume 변수명 수정: lh_volume_... 형식) ...
    bilat_vol_Accumbens = `vol_Left.Accumbens.area` + `vol_Right.Accumbens.area`,
    bilat_vol_Hippocampus = `vol_Left.Hippocampus` + `vol_Right.Hippocampus`,
    bilat_vol_VentralDC = `vol_Left.VentralDC` + `vol_Right.VentralDC`,
    bilat_vol_LatOFC = safe_bilat_sum(., "lh_volume_lateralorbitofrontal", "rh_volume_lateralorbitofrontal"),
    bilat_vol_MedOFC = safe_bilat_sum(., "lh_volume_medialorbitofrontal", "rh_volume_medialorbitofrontal"),
    bilat_thick_LatOFC = (lh_thick_lateralorbitofrontal + rh_thick_lateralorbitofrontal) / 2,
    bilat_thick_MedOFC = (lh_thick_medialorbitofrontal + rh_thick_medialorbitofrontal) / 2,
    
    # ... Emotion Circuit Bilateral (Volume 변수명 수정) ...
    bilat_vol_Amygdala = `vol_Left.Amygdala` + `vol_Right.Amygdala`,
    bilat_vol_Insula = safe_bilat_sum(., "lh_volume_insula", "rh_volume_insula"),
    bilat_vol_rACC = safe_bilat_sum(., "lh_volume_rostralanteriorcingulate", "rh_volume_rostralanteriorcingulate"),
    bilat_vol_TempPole = safe_bilat_sum(., "lh_volume_temporalpole", "rh_volume_temporalpole"),
    bilat_thick_Insula = (lh_thick_insula + rh_thick_insula) / 2,
    bilat_thick_rACC = (lh_thick_rostralanteriorcingulate + rh_thick_rostralanteriorcingulate) / 2,
    bilat_thick_TempPole = (lh_thick_temporalpole + rh_thick_temporalpole) / 2
  )

# ==============================================================================
# 2. 통계 및 시각화 함수
# ==============================================================================

all_stats_results <- list()

run_grouped_ancova <- function(data, var_list, group_name, is_mri = FALSE) {
  valid_vars <- intersect(var_list, names(data))
  if (length(valid_vars) == 0) return(NULL)
  
  results_list <- list()
  for (dv in valid_vars) {
    # [수정] site 대신 더 구체적인 univ를 공변량으로 사용
    cov_add <- if(is_mri) {
      if(str_detect(dv, "vol_")) " + estimatedtotalintracranialvol + univ" 
      else " + overall_meanthickness + univ"
    } else { " + univ" }
    
    formula_str <- paste0("`", dv, "` ~ phenotype + age + sex + iq_fsiq", cov_add)
    temp_data <- data %>% drop_na(all_of(all.vars(as.formula(formula_str))))
    
    # 사이트(univ)당 데이터가 너무 적으면 모델이 안 돌아갈 수 있으므로 체크
    if (nrow(temp_data) < 20) next 
    
    try({
      model <- lm(as.formula(formula_str), data = temp_data)
      anova_res <- car::Anova(model, type = "III")
      f_stat <- anova_res["phenotype", "F value"]; p_val <- anova_res["phenotype", "Pr(>F)"]
      ss_e <- anova_res["phenotype", "Sum Sq"]; ss_r <- anova_res["Residuals", "Sum Sq"]
      results_list[[dv]] <- tibble(Analysis_Group = group_name, Variable = dv, F_stat = f_stat, P_Value = p_val, Eta_Sq = ss_e/(ss_e+ss_r), formula = formula_str)
    }, silent = TRUE)
  }
  
  if (length(results_list) == 0) return(NULL)
  res_df <- bind_rows(results_list) %>% mutate(p_adj_FDR = p.adjust(P_Value, method = "fdr"))
  all_stats_results[[group_name]] <<- res_df
  return(res_df)
}

create_box_plot <- function(data_df, y_var, stats_df) {
  stat_row <- stats_df %>% filter(Variable == y_var)
  if(nrow(stat_row) == 0) return(NULL)
  
  formula_str <- stat_row$formula
  clean_data <- data_df %>% drop_na(all_of(all.vars(as.formula(formula_str))))
  model <- lm(as.formula(formula_str), data = clean_data)
  emm_df <- as.data.frame(emmeans(model, ~ phenotype))
  
  f_val <- sprintf("%.2f", stat_row$F_stat); p_fdr <- stat_row$p_adj_FDR; eta_val <- sprintf("%.3f", stat_row$Eta_Sq)
  
  if(p_fdr < .001) {
    sub_text <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] < ".001" * "," ~ eta[p]^2 == .(eta_val))
  } else {
    p_str <- sub("^0", "", sprintf("%.3f", p_fdr))
    sub_text <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] == .(p_str) * "," ~ eta[p]^2 == .(eta_val))
  }
  
  ggplot(clean_data, aes(x = phenotype, y = .data[[y_var]], fill = phenotype)) +
    geom_boxplot(alpha = 0.4, width = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.3, size = 1.2) +
    geom_point(data = emm_df, aes(x = phenotype, y = emmean), color = "black", size = 3, shape = 18) +
    scale_fill_manual(values = c("HC" = "#5DADE2", "CHR" = "#EC7063")) +
    labs(title = y_var, subtitle = sub_text, y = NULL, x = NULL) +
    theme_classic() + theme(legend.position = "none", plot.title = element_text(size = 8, face = "bold"), plot.subtitle = element_text(size = 8))
}

# ==============================================================================
# 3. 분석 실행 (누락 없이 전체 실행)
# ==============================================================================

# (1) ER40
st_er_m <- run_grouped_ancova(analysis_df, c("cnb_er40_cr", "cnb_er40_rtcr"), "ER40_Main")
if(!is.null(st_er_m)) ggsave("2Group_ER40_Main.png", wrap_plots(map(st_er_m$Variable, ~create_box_plot(analysis_df, .x, st_er_m)), ncol = 2), width = 8, height = 5)

st_er_e <- run_grouped_ancova(analysis_df, c("cnb_er40_ang", "cnb_er40_fear", "cnb_er40_hap", "cnb_er40_noe", "cnb_er40_sad"), "ER40_Emotions")
if(!is.null(st_er_e)) ggsave("2Group_ER40_Emotions.png", wrap_plots(map(st_er_e$Variable, ~create_box_plot(analysis_df, .x, st_er_e)), ncol = 3), width = 12, height = 8)

# (2) MRI Reward & Emotion (Bilateral)
vars_rew_gmv <- c("bilat_vol_LatOFC", "bilat_vol_MedOFC", "bilat_vol_Accumbens", "bilat_vol_VentralDC", "bilat_vol_Hippocampus")
st_rew_gmv <- run_grouped_ancova(analysis_df, vars_rew_gmv, "MRI_Reward_GMV", TRUE)
if(!is.null(st_rew_gmv)) ggsave("2Group_MRI_Reward_GMV.png", wrap_plots(map(st_rew_gmv$Variable, ~create_box_plot(analysis_df, .x, st_rew_gmv)), ncol = 3), width = 12, height = 8)

vars_rew_ct <- c("bilat_thick_LatOFC", "bilat_thick_MedOFC")
st_rew_ct <- run_grouped_ancova(analysis_df, vars_rew_ct, "MRI_Reward_CT", TRUE)
if(!is.null(st_rew_ct)) ggsave("2Group_MRI_Reward_CT.png", wrap_plots(map(st_rew_ct$Variable, ~create_box_plot(analysis_df, .x, st_rew_ct)), ncol = 2), width = 8, height = 5)

vars_emo_gmv <- c("bilat_vol_Insula", "bilat_vol_rACC", "bilat_vol_TempPole", "bilat_vol_Amygdala")
st_emo_gmv <- run_grouped_ancova(analysis_df, vars_emo_gmv, "MRI_Emotion_GMV", TRUE)
if(!is.null(st_emo_gmv)) ggsave("2Group_MRI_Emotion_GMV.png", wrap_plots(map(st_emo_gmv$Variable, ~create_box_plot(analysis_df, .x, st_emo_gmv)), ncol = 2), width = 8, height = 8)

vars_emo_ct <- c("bilat_thick_Insula", "bilat_thick_rACC", "bilat_thick_TempPole")
st_emo_ct <- run_grouped_ancova(analysis_df, vars_emo_ct, "MRI_Emotion_CT", TRUE)
if(!is.null(st_emo_ct)) ggsave("2Group_MRI_Emotion_CT.png", wrap_plots(map(st_emo_ct$Variable, ~create_box_plot(analysis_df, .x, st_emo_ct)), ncol = 3), width = 12, height = 5)

# (3) Clinical & Social
st_pos_t <- run_grouped_ancova(analysis_df, c("psychs_pos_tot", "sips_pos_tot", "caarms_pos_tot"), "Pos_Totals")
if(!is.null(st_pos_t)) ggsave("2Group_Pos_Totals.png", wrap_plots(map(st_pos_t$Variable, ~create_box_plot(analysis_df, .x, st_pos_t)), ncol = 3), width = 12, height = 5)

st_sub <- run_grouped_ancova(analysis_df, c(paste0("sips_p", 1:5), paste0("caarms_p", 1:4)), "Pos_Subscales")
if(!is.null(st_sub)) ggsave("2Group_Pos_Subscales.png", wrap_plots(map(st_sub$Variable, ~create_box_plot(analysis_df, .x, st_sub)), ncol = 3), width = 12, height = 10)

st_soc <- run_grouped_ancova(analysis_df, c("sofas_curr", "gfs_soc"), "Social_Functioning")
if(!is.null(st_soc)) ggsave("2Group_Social_Functioning.png", wrap_plots(map(st_soc$Variable, ~create_box_plot(analysis_df, .x, st_soc)), ncol = 2), width = 8, height = 5)

st_nsi <- run_grouped_ancova(analysis_df, c("nsi_total", "nsi_motivation", "nsi_expression"), "NSI")
if(!is.null(st_nsi)) ggsave("2Group_NSI.png", wrap_plots(map(st_nsi$Variable, ~create_box_plot(analysis_df, .x, st_nsi)), ncol = 3), width = 12, height = 5)

# 4. 통계 통합 저장
final_stats <- bind_rows(all_stats_results) %>%
  select(Analysis_Group, Variable, F_stat, P_Value, p_adj_FDR, Eta_Sq, formula)
write_csv(final_stats, "AMPSCZ_2Group_Bilateral_Full_Stats.csv")

cat("\n✅ 모든 분석 및 시각화 완료!\n")







##### 02/19/26 2 group lh/rh analyses #####
# ==============================================================================
# [Additional Analysis] Hemisphere-Specific (LH/RH) MRI Analysis
# ==============================================================================
# 이 섹션은 좌우 반구를 분리하여 각각의 그룹 간 차이를 분석합니다.

# --- (1) MRI Reward Circuit: GMV (LH & RH) ---
vars_rew_gmv_hemi <- c(
  "lh_volume_lateralorbitofrontal", "rh_volume_lateralorbitofrontal",
  "lh_volume_medialorbitofrontal", "rh_volume_medialorbitofrontal",
  "vol_Left-Accumbens-area", "vol_Right-Accumbens-area",
  "vol_Left-VentralDC", "vol_Right-VentralDC",
  "vol_Left-Hippocampus", "vol_Right-Hippocampus"
)
st_rew_gmv_h <- run_grouped_ancova(analysis_df, vars_rew_gmv_hemi, "MRI_Reward_GMV_Hemi", TRUE)
if(!is.null(st_rew_gmv_h)) {
  ggsave("2Group_MRI_Reward_GMV_Hemi.png", 
         wrap_plots(map(st_rew_gmv_h$Variable, ~create_box_plot(analysis_df, .x, st_rew_gmv_h)), ncol = 4), 
         width = 16, height = 12)
}

# --- (2) MRI Reward Circuit: CT (LH & RH) ---
vars_rew_ct_hemi <- c(
  "lh_thick_lateralorbitofrontal", "rh_thick_lateralorbitofrontal",
  "lh_thick_medialorbitofrontal", "rh_thick_medialorbitofrontal"
)
st_rew_ct_h <- run_grouped_ancova(analysis_df, vars_rew_ct_hemi, "MRI_Reward_CT_Hemi", TRUE)
if(!is.null(st_rew_ct_h)) {
  ggsave("2Group_MRI_Reward_CT_Hemi.png", 
         wrap_plots(map(st_rew_ct_h$Variable, ~create_box_plot(analysis_df, .x, st_rew_ct_h)), ncol = 2), 
         width = 8, height = 8)
}

# --- (3) MRI Emotion Circuit: GMV (LH & RH) ---
vars_emo_gmv_hemi <- c(
  "lh_volume_insula", "rh_volume_insula",
  "lh_volume_rostralanteriorcingulate", "rh_volume_rostralanteriorcingulate",
  "lh_volume_temporalpole", "rh_volume_temporalpole",
  "vol_Left-Amygdala", "vol_Right-Amygdala"
)
st_emo_gmv_h <- run_grouped_ancova(analysis_df, vars_emo_gmv_hemi, "MRI_Emotion_GMV_Hemi", TRUE)
if(!is.null(st_emo_gmv_h)) {
  ggsave("2Group_MRI_Emotion_GMV_Hemi.png", 
         wrap_plots(map(st_emo_gmv_h$Variable, ~create_box_plot(analysis_df, .x, st_emo_gmv_h)), ncol = 4), 
         width = 16, height = 10)
}

# --- (4) MRI Emotion Circuit: CT (LH & RH) ---
vars_emo_ct_hemi <- c(
  "lh_thick_insula", "rh_thick_insula",
  "lh_thick_rostralanteriorcingulate", "rh_thick_rostralanteriorcingulate",
  "lh_thick_temporalpole", "rh_thick_temporalpole"
)
st_emo_ct_h <- run_grouped_ancova(analysis_df, vars_emo_ct_hemi, "MRI_Emotion_CT_Hemi", TRUE)
if(!is.null(st_emo_ct_h)) {
  ggsave("2Group_MRI_Emotion_CT_Hemi.png", 
         wrap_plots(map(st_emo_ct_h$Variable, ~create_box_plot(analysis_df, .x, st_emo_ct_h)), ncol = 3), 
         width = 12, height = 8)
}

# --- [최종 결과 통합 저장] ---
# Bilateral 결과와 Hemisphere 결과를 모두 합쳐서 저장합니다.
final_combined_stats <- bind_rows(all_stats_results) %>%
  select(Analysis_Group, Variable, F_stat, P_Value, p_adj_FDR, Eta_Sq, formula)

write_csv(final_combined_stats, "AMPSCZ_2Group_Full_Analysis_Final.csv")

cat("\n✅ [추가 분석 완료] Bilateral 및 LH/RH 분석 결과가 통합 저장되었습니다.\n")










##### PS, NS, ER, SF 상관 보기 12/1/25 #####
##### Scatter Plot Analysis (Symptom/Function vs ER40) #####
##### Updated: 11/29/25 #####

library(tidyverse)
library(patchwork) # 플롯 결합
library(ggpubr)    # 산점도 위에 상관계수(R, p) 표시용

# ==============================================================================
# 1. 데이터 로드 및 전처리
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df <- read_csv("AWS_Corrected_AMPSCZ.csv", show_col_types = FALSE)

# 분석용 데이터 준비
plot_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  # AWS에 없는 데이터 빼기기
  filter(excluded == "No") %>%
  filter(!is.na(cnb_er40_cr)) %>% # ER40 데이터 있는 사람만
  mutate(
    phenotype = factor(phenotype, levels = c("HC", "CHR")),
    
    # 분석할 변수들 숫자형 변환 (에러 방지)
    across(starts_with("cnb_er40"), as.numeric),
    across(starts_with("psychs"), as.numeric),
    across(starts_with("sips"), as.numeric),
    across(starts_with("caarms"), as.numeric),
    across(starts_with("chrnsipr"), as.numeric),
    across(starts_with("chrsofas"), as.numeric),
    across(starts_with("chrgfs"), as.numeric),
    across(c("nsi_pr_total_score_items", "nsi_pr_total_score_domains"), as.numeric)
  )

print(paste("시각화 대상 N수:", nrow(plot_df)))

# ==============================================================================
# 2. 산점도 생성 함수 정의 (Scatter Plot Function)
# ==============================================================================

# 색상 설정 (기존과 동일)
group_colors <- c("HC" = "skyblue", "CHR" = "pink")

create_scatter_plot <- function(data, x_var, y_var, x_label, y_label) {
  
  # 데이터가 너무 적으면 그리지 않음
  clean_data <- data %>% filter(!is.na(!!sym(x_var)), !is.na(!!sym(y_var)))
  if(nrow(clean_data) < 10) return(NULL)
  
  p <- ggplot(clean_data, aes(x = .data[[x_var]], y = .data[[y_var]], color = phenotype, fill = phenotype)) +
    
    # 1. 점 찍기
    geom_point(alpha = 0.6, size = 2) +
    
    # 2. 회귀선 그리기 (Linear Regression Line)
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
    
    # 3. 상관계수와 P-value 표시 (ggpubr 패키지 기능)
    stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top", 
             show.legend = FALSE, size = 3.5) +
    
    # 4. 스타일링
    scale_color_manual(values = group_colors) +
    scale_fill_manual(values = group_colors) +
    labs(x = x_label, y = y_label) +
    theme_classic() +
    theme(
      legend.position = "top",
      axis.title = element_text(size = 10, face = "bold")
    )
  
  return(p)
}

# ==============================================================================
# 3. 변수 리스트 정의
# ==============================================================================

# X축 변수들 (Clinical & Social Measures)
x_vars_list <- c(
  "nsi_pr_total_score_items",                   # NSI Total
  "chrnsipr_motivation_and_pleasure_dimension", # MAP
  "chrnsipr_diminished_expression_dimension",   # EXP
  "psychs_pos_tot",                             # PSYCHS Total
  "sips_pos_tot",                               # SIPS Total
  "caarms_pos_tot",                             # CAARMS Total
  "chrsofas_currscore",                         # SOFAS Current
  "chrgfs_gf_social_scale"                      # GFS Social
)

# X축 라벨 (그래프에 표시될 이름)
x_labels_list <- c(
  "NSI Total Score", 
  "MAP Dimension", 
  "EXP Dimension", 
  "PSYCHS Pos Total", 
  "SIPS Pos Total", 
  "CAARMS Pos Total", 
  "SOFAS Score", 
  "GFS Social Scale"
)


# ==============================================================================
# 4. 플롯 생성 및 저장
# ==============================================================================

# --- Set A: ER40 Accuracy (cnb_er40_cr) vs Variables ---
print(">>> Generating Scatter Plots for ER40 Accuracy...")

plots_acc <- map2(x_vars_list, x_labels_list, 
                  ~create_scatter_plot(plot_df, .x, "cnb_er40_cr", .y, "ER40 Accuracy (Correct)"))

# 리스트에서 NULL 제거
plots_acc <- plots_acc[!sapply(plots_acc, is.null)]

# 8개를 4열 2행으로 묶어서 저장
combined_acc <- wrap_plots(plots_acc, ncol = 4) + 
  plot_annotation(title = "Correlations: Clinical Measures vs. ER40 Accuracy",
                  theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))

ggsave("Scatter_ER40_Accuracy_Correlations.png", combined_acc, width = 16, height = 8, dpi = 300)
print("저장 완료: Scatter_ER40_Accuracy_Correlations.png")


# --- Set B: ER40 Reaction Time (cnb_er40_rtcr) vs Variables ---
print(">>> Generating Scatter Plots for ER40 Reaction Time...")

plots_rt <- map2(x_vars_list, x_labels_list, 
                 ~create_scatter_plot(plot_df, .x, "cnb_er40_rtcr", .y, "ER40 Reaction Time (ms)"))

plots_rt <- plots_rt[!sapply(plots_rt, is.null)]

combined_rt <- wrap_plots(plots_rt, ncol = 4) + 
  plot_annotation(title = "Correlations: Clinical Measures vs. ER40 Reaction Time",
                  theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))

ggsave("Scatter_ER40_RT_Correlations.png", combined_rt, width = 16, height = 8, dpi = 300)
print("저장 완료: Scatter_ER40_RT_Correlations.png")

print("모든 산점도 작업 완료!")





##### 02/19/26 #####
##### 2026-02-19 AMPSCZ 3-Group Analysis (Part 1) #####
library(tidyverse)
library(broom)
library(emmeans)
library(patchwork)
library(car)
library(ggsignif)

# 1. 데이터 로드 및 3집단(ER Median Split) 설정
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df_raw <- read_csv("AWS_Corrected_AMPSCZ.csv", show_col_types = FALSE)

analysis_df <- df_raw %>%
  # AWS에 없는 데이터 빼기기
  filter(excluded == "No") %>%
  filter(phenotype %in% c("HC", "CHR")) %>%
  mutate(
    univ = factor(substr(subject_id, 1, 2)), # 사이트 보정용 univ 추출
    sex = factor(sex)
  )

# CHR 내에서 ER40 점수 중앙값으로 집단 분할
chr_er_median <- median(analysis_df$cnb_er40_cr[analysis_df$phenotype == "CHR"], na.rm = TRUE)

analysis_df <- analysis_df %>%
  mutate(
    group_3 = case_when(
      phenotype == "HC" ~ "HC",
      phenotype == "CHR" & cnb_er40_cr <= chr_er_median ~ "CHR_Low_ER",
      phenotype == "CHR" & cnb_er40_cr >  chr_er_median ~ "CHR_High_ER"
    ),
    group_3 = factor(group_3, levels = c("HC", "CHR_Low_ER", "CHR_High_ER"))
  ) %>%
  filter(!is.na(group_3))

# Bilateral 변수 생성 (최신 변수명 lh_volume_... 반영)
analysis_df <- analysis_df %>%
  mutate(
    # ... Reward Circuit Bilateral (Volume 변수명 수정: lh_volume_... 형식) ...
    bilat_vol_Accumbens = `vol_Left.Accumbens.area` + `vol_Right.Accumbens.area`,
    bilat_vol_Hippocampus = `vol_Left.Hippocampus` + `vol_Right.Hippocampus`,
    bilat_vol_VentralDC = `vol_Left.VentralDC` + `vol_Right.VentralDC`,
    bilat_vol_LatOFC = safe_bilat_sum(., "lh_volume_lateralorbitofrontal", "rh_volume_lateralorbitofrontal"),
    bilat_vol_MedOFC = safe_bilat_sum(., "lh_volume_medialorbitofrontal", "rh_volume_medialorbitofrontal"),
    bilat_thick_LatOFC = (lh_thick_lateralorbitofrontal + rh_thick_lateralorbitofrontal) / 2,
    bilat_thick_MedOFC = (lh_thick_medialorbitofrontal + rh_thick_medialorbitofrontal) / 2,
    
    # ... Emotion Circuit Bilateral (Volume 변수명 수정) ...
    bilat_vol_Amygdala = `vol_Left.Amygdala` + `vol_Right.Amygdala`,
    bilat_vol_Insula = safe_bilat_sum(., "lh_volume_insula", "rh_volume_insula"),
    bilat_vol_rACC = safe_bilat_sum(., "lh_volume_rostralanteriorcingulate", "rh_volume_rostralanteriorcingulate"),
    bilat_vol_TempPole = safe_bilat_sum(., "lh_volume_temporalpole", "rh_volume_temporalpole"),
    bilat_thick_Insula = (lh_thick_insula + rh_thick_insula) / 2,
    bilat_thick_rACC = (lh_thick_rostralanteriorcingulate + rh_thick_rostralanteriorcingulate) / 2,
    bilat_thick_TempPole = (lh_thick_temporalpole + rh_thick_temporalpole) / 2
  )

# 2. 통계 및 시각화 함수 (2집단 최종본과 양식 동일)
all_stats_results <- list()

run_grouped_ancova_3g <- function(data, var_list, group_name, is_mri = FALSE) {
  valid_vars <- intersect(var_list, names(data))
  results_list <- list()
  for (dv in valid_vars) {
    cov_add <- if(is_mri) {
      if(str_detect(dv, "vol_")) " + estimatedtotalintracranialvol + univ" 
      else " + overall_meanthickness + univ"
    } else { " + univ" }
    
    formula_str <- paste0("`", dv, "` ~ group_3 + age + sex + iq_fsiq", cov_add)
    temp_data <- data %>% drop_na(all_of(all.vars(as.formula(formula_str))))
    if (nrow(temp_data) < 20) next 
    
    try({
      model <- lm(as.formula(formula_str), data = temp_data)
      anova_res <- car::Anova(model, type = "III")
      f_stat <- anova_res["group_3", "F value"]; p_val <- anova_res["group_3", "Pr(>F)"]
      ss_e <- anova_res["group_3", "Sum Sq"]; ss_r <- anova_res["Residuals", "Sum Sq"]
      
      # Post-hoc (Tukey) - 결과 파일 저장용
      emm <- emmeans(model, ~ group_3)
      pairs_df <- as.data.frame(pairs(emm, adjust = "tukey"))
      
      results_list[[dv]] <- tibble(
        Analysis_Group = group_name, Variable = dv, F_stat = f_stat, P_Value = p_val, 
        Eta_Sq = ss_e/(ss_e+ss_r), formula = formula_str,
        P_HC_Low = pairs_df$p.value[1], P_Low_High = pairs_df$p.value[2], P_HC_High = pairs_df$p.value[3]
      )
    }, silent = TRUE)
  }
  res_df <- bind_rows(results_list) %>% mutate(p_adj_FDR = p.adjust(P_Value, method = "fdr"))
  all_stats_results[[group_name]] <<- res_df
  return(res_df)
}

# 2. 사후 검정 별표가 추가된 시각화 함수
create_3group_boxplot <- function(data_df, y_var, stats_df) {
  stat_row <- stats_df %>% filter(Variable == y_var)
  if(nrow(stat_row) == 0) return(NULL)
  
  # 데이터 및 모델 준비
  clean_data <- data_df %>% drop_na(all_of(all.vars(as.formula(stat_row$formula))))
  model <- lm(as.formula(stat_row$formula), data = clean_data)
  emm_df <- as.data.frame(emmeans(model, ~ group_3))
  
  # 통계치 텍스트 준비 (FDR 보정 p값 사용)
  f_val <- sprintf("%.2f", stat_row$F_stat)
  p_fdr <- stat_row$p_adj_FDR
  eta_val <- sprintf("%.3f", stat_row$Eta_Sq)
  
  if(p_fdr < .001) {
    sub_text <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] < ".001" * "," ~ eta[p]^2 == .(eta_val))
  } else {
    p_str <- sub("^0", "", sprintf("%.3f", p_fdr))
    sub_text <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] == .(p_str) * "," ~ eta[p]^2 == .(eta_val))
  }
  
  # 사후 검정 별표 표시를 위한 리스트 준비
  # (p < 0.05인 항목만 선을 긋기 위해 필터링)
  comparisons <- list()
  if(stat_row$P_HC_Low < 0.05) comparisons <- append(comparisons, list(c("HC", "CHR_Low_ER")))
  if(stat_row$P_Low_High < 0.05) comparisons <- append(comparisons, list(c("CHR_Low_ER", "CHR_High_ER")))
  if(stat_row$P_HC_High < 0.05) comparisons <- append(comparisons, list(c("HC", "CHR_High_ER")))
  
  # 기본 그래프 생성
  p <- ggplot(clean_data, aes(x = group_3, y = .data[[y_var]], fill = group_3)) +
    geom_boxplot(alpha = 0.4, width = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.3, size = 1.2) +
    geom_point(data = emm_df, aes(x = group_3, y = emmean), color = "black", size = 3, shape = 18) +
    scale_fill_manual(values = c("HC" = "#5DADE2", "CHR_Low_ER" = "#E74C3C", "CHR_High_ER" = "#F1948A")) +
    labs(title = y_var, subtitle = sub_text, y = NULL, x = NULL) +
    theme_classic() + 
    theme(legend.position = "none", 
          plot.title = element_text(size = 9, face = "bold"), 
          plot.subtitle = element_text(size = 8))
  
  # 유의미한 사후 검정 결과가 있을 때만 선과 별표 추가
  if(length(comparisons) > 0) {
    p <- p + geom_signif(
      comparisons = comparisons,
      map_signif_level = c("***"=0.001, "**"=0.01, "*"=0.05),
      step_increase = 0.1, # 선들이 겹치지 않게 높이 조절
      textsize = 3,
      tip_length = 0.02
    )
  }
  
  return(p)
}

# ==============================================================================
# 3. 분석 실행 (전체 도메인 누락 없이 실행)
# ==============================================================================

# (1) ER40: 인지 기능
st_er_m <- run_grouped_ancova_3g(analysis_df, c("cnb_er40_cr", "cnb_er40_rtcr"), "ER40_Main")
if(!is.null(st_er_m)) ggsave("3Group_ER40_Main.png", wrap_plots(map(st_er_m$Variable, ~create_3group_boxplot(analysis_df, .x, st_er_m)), ncol = 2), width = 8, height = 5)

st_er_e <- run_grouped_ancova_3g(analysis_df, c("cnb_er40_ang", "cnb_er40_fear", "cnb_er40_hap", "cnb_er40_noe", "cnb_er40_sad"), "ER40_Emotions")
if(!is.null(st_er_e)) ggsave("3Group_ER40_Emotions.png", wrap_plots(map(st_er_e$Variable, ~create_3group_boxplot(analysis_df, .x, st_er_e)), ncol = 3), width = 12, height = 8)


# (2) MRI Reward Circuit (Bilateral)
vars_rew_gmv <- c("bilat_vol_LatOFC", "bilat_vol_MedOFC", "bilat_vol_Accumbens", "bilat_vol_VentralDC", "bilat_vol_Hippocampus")
st_rew_gmv <- run_grouped_ancova_3g(analysis_df, vars_rew_gmv, "MRI_Reward_GMV", TRUE)
if(!is.null(st_rew_gmv)) ggsave("3Group_MRI_Reward_GMV.png", wrap_plots(map(st_rew_gmv$Variable, ~create_3group_boxplot(analysis_df, .x, st_rew_gmv)), ncol = 3), width = 12, height = 8)

vars_rew_ct <- c("bilat_thick_LatOFC", "bilat_thick_MedOFC")
st_rew_ct <- run_grouped_ancova_3g(analysis_df, vars_rew_ct, "MRI_Reward_CT", TRUE)
if(!is.null(st_rew_ct)) ggsave("3Group_MRI_Reward_CT.png", wrap_plots(map(st_rew_ct$Variable, ~create_3group_boxplot(analysis_df, .x, st_rew_ct)), ncol = 2), width = 8, height = 5)




# (3) MRI Emotion/Salience Circuit (Bilateral)
vars_emo_gmv <- c("bilat_vol_Insula", "bilat_vol_rACC", "bilat_vol_TempPole", "bilat_vol_Amygdala")
st_emo_gmv <- run_grouped_ancova_3g(analysis_df, vars_emo_gmv, "MRI_Emotion_GMV", TRUE)
if(!is.null(st_emo_gmv)) ggsave("3Group_MRI_Emotion_GMV.png", wrap_plots(map(st_emo_gmv$Variable, ~create_3group_boxplot(analysis_df, .x, st_emo_gmv)), ncol = 2), width = 8, height = 8)

vars_emo_ct <- c("bilat_thick_Insula", "bilat_thick_rACC", "bilat_thick_TempPole")
st_emo_ct <- run_grouped_ancova_3g(analysis_df, vars_emo_ct, "MRI_Emotion_CT", TRUE)
if(!is.null(st_emo_ct)) ggsave("3Group_MRI_Emotion_CT.png", wrap_plots(map(st_emo_ct$Variable, ~create_3group_boxplot(analysis_df, .x, st_emo_ct)), ncol = 3), width = 12, height = 5)




# (4) Clinical: Positive Symptoms
st_pos_t <- run_grouped_ancova_3g(analysis_df, c("psychs_pos_tot", "sips_pos_tot", "caarms_pos_tot"), "Pos_Totals")
if(!is.null(st_pos_t)) ggsave("3Group_Pos_Totals.png", wrap_plots(map(st_pos_t$Variable, ~create_3group_boxplot(analysis_df, .x, st_pos_t)), ncol = 3), width = 12, height = 5)

st_sub <- run_grouped_ancova_3g(analysis_df, c(paste0("sips_p", 1:5), paste0("caarms_p", 1:4)), "Pos_Subscales")
if(!is.null(st_sub)) ggsave("3Group_Pos_Subscales.png", wrap_plots(map(st_sub$Variable, ~create_3group_boxplot(analysis_df, .x, st_sub)), ncol = 3), width = 12, height = 10)


# (5) Clinical: Social & Negative Symptoms
st_soc <- run_grouped_ancova_3g(analysis_df, c("sofas_curr", "gfs_soc"), "Social_Functioning")
if(!is.null(st_soc)) ggsave("3Group_Social_Functioning.png", wrap_plots(map(st_soc$Variable, ~create_3group_boxplot(analysis_df, .x, st_soc)), ncol = 2), width = 8, height = 5)

st_nsi <- run_grouped_ancova_3g(analysis_df, c("nsi_total", "nsi_motivation", "nsi_expression"), "NSI")
if(!is.null(st_nsi)) ggsave("3Group_NSI.png", wrap_plots(map(st_nsi$Variable, ~create_3group_boxplot(analysis_df, .x, st_nsi)), ncol = 3), width = 12, height = 5)


# ==============================================================================
# 4. 최종 통계 통합 저장
# ==============================================================================
final_stats_3g <- bind_rows(all_stats_results) %>%
  select(Analysis_Group, Variable, F_stat, P_Value, p_adj_FDR, Eta_Sq, 
         P_HC_Low, P_Low_High, P_HC_High, formula)

write_csv(final_stats_3g, "AMPSCZ_3Group_Bilateral_Full_Stats.csv")

cat("\n✅ [3집단 Bilateral 분석 완료] CSV 및 PNG 저장 성공!\n")






# ==============================================================================
# [Additional Analysis] 3-Group Hemisphere-Specific (LH/RH) Analysis
# ==============================================================================

# --- (1) Reward GMV Hemi ---
vars_rew_gmv_h <- c("lh_volume_lateralorbitofrontal", "rh_volume_lateralorbitofrontal",
                    "lh_volume_medialorbitofrontal", "rh_volume_medialorbitofrontal",
                    "vol_Left.Accumbens.area", "vol_Right.Accumbens.area",
                    "vol_Left.Hippocampus", "vol_Right.Hippocampus")
st_rew_gmv_h <- run_grouped_ancova_3g(analysis_df, vars_rew_gmv_h, "MRI_Reward_GMV_Hemi", TRUE)
if(!is.null(st_rew_gmv_h)) ggsave("3Group_MRI_Reward_GMV_Hemi.png", wrap_plots(map(st_rew_gmv_h$Variable, ~create_3group_boxplot(analysis_df, .x, st_rew_gmv_h)), ncol = 4), width = 16, height = 10)

# --- (2) Emotion GMV Hemi ---
vars_emo_gmv_h <- c("lh_volume_insula", "rh_volume_insula",
                    "lh_volume_rostralanteriorcingulate", "rh_volume_rostralanteriorcingulate",
                    "vol_Left.Amygdala", "vol_Right.Amygdala")
st_emo_gmv_h <- run_grouped_ancova_3g(analysis_df, vars_emo_gmv_h, "MRI_Emotion_GMV_Hemi", TRUE)
if(!is.null(st_emo_gmv_h)) ggsave("3Group_MRI_Emotion_GMV_Hemi.png", wrap_plots(map(st_emo_gmv_h$Variable, ~create_3group_boxplot(analysis_df, .x, st_emo_gmv_h)), ncol = 3), width = 12, height = 8)

# --- [통계 결과 저장] ---
final_3group_stats <- bind_rows(all_stats_results) %>%
  select(Analysis_Group, Variable, F_stat, P_Value, p_adj_FDR, Eta_Sq, P_HC_Low, P_Low_High, P_HC_High)

write_csv(final_3group_stats, "AMPSCZ_3Group_Full_Analysis_Final.csv")

cat("\n✅ [3집단 분석 완료] 모든 결과가 통합 저장되었습니다.\n")












##### 3 집단 demographics #####
##### Demographics Analysis (3 Groups) with Effect Sizes #####
##### Updated: Eta-squared (Main) & Cohen's d (Pairwise) Added #####

library(tidyverse)
library(rstatix) 

# ==============================================================================
# 1. 데이터 로드 및 3집단 생성
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")

df <- read_csv("AWS_Corrected_AMPSCZ.csv", show_col_types = FALSE)

# (1) 기본 전처리
base_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  # AWS에 없는 데이터 빼기기
  filter(excluded == "No") %>%
  filter(!is.na(cnb_er40_cr)) %>% 
  mutate(
    iq_fsiq = suppressWarnings(as.numeric(iq_fsiq)), 
    age = as.numeric(age)
  )

# (2) Median Split
chr_er_median <- median(base_df$cnb_er40_cr[base_df$phenotype == "CHR"], na.rm = TRUE)

# (3) 3집단 변수 생성
analysis_df <- base_df %>%
  mutate(
    group_3 = case_when(
      phenotype == "HC" ~ "HC",
      phenotype == "CHR" & cnb_er40_cr <= chr_er_median ~ "CHR_Low_ER",
      phenotype == "CHR" & cnb_er40_cr >  chr_er_median ~ "CHR_High_ER"
    ),
    group_3 = factor(group_3, levels = c("HC", "CHR_Low_ER", "CHR_High_ER"))
  )

print("=========================================")
print(paste(">>> 분석 대상 N수:", nrow(analysis_df)))
print(">>> 3집단 분포:")
print(table(analysis_df$group_3))
print("=========================================")


# ==============================================================================
# 2. 연속형 변수 분석 함수 (ANOVA + Eta2 + Pairwise Cohen's d)
# ==============================================================================

run_anova_demographics <- function(data, var_name, group_var = "group_3") {
  
  if(!var_name %in% names(data)) return(NULL)
  
  formula <- as.formula(paste(var_name, "~", group_var))
  
  # 1) 기술통계 (Mean ± SD)
  desc <- data %>%
    group_by(!!sym(group_var)) %>%
    summarise(
      Mean = sprintf("%.2f", mean(!!sym(var_name), na.rm = TRUE)),
      SD   = sprintf("%.2f", sd(!!sym(var_name), na.rm = TRUE)),
      N    = sum(!is.na(!!sym(var_name)))
    )
  
  print(paste(">>> [", var_name, "] Group Statistics <<<"))
  print(desc)
  
  # 2) ANOVA 수행 & Eta Squared (전체 효과크기)
  # effect.size = "pes" (Partial Eta Squared) 옵션 사용
  res_aov <- data %>% anova_test(formula, effect.size = "pes")
  
  print(">>> ANOVA Result (Main Effect) <<<")
  # ges/pes 컬럼이 효과크기(Eta squared)입니다.
  print(res_aov) 
  
  # 3) Pairwise Comparisons (Tukey P-value & Cohen's d)
  # Tukey 보정 P값 계산
  res_tukey <- data %>% tukey_hsd(formula) %>% select(group1, group2, p.adj, p.adj.signif)
  
  # [추가됨] 각 쌍별 Cohen's d 계산
  res_d <- data %>% 
    cohens_d(formula, var.equal = TRUE) %>% # ANOVA 가정에 맞춰 등분산 가정
    select(group1, group2, effsize, magnitude) %>%
    rename(Cohens_d = effsize)
  
  # Tukey 결과와 Cohen's d 합치기
  final_posthoc <- left_join(res_tukey, res_d, by = c("group1", "group2"))
  
  print(">>> Pairwise Comparisons (Tukey p & Cohen's d) <<<")
  print(final_posthoc)
  
  cat("--------------------------------------------------------\n")
}

# (1) Age 분석
run_anova_demographics(analysis_df, "age")

# (2) IQ (iq_fsiq) 분석
run_anova_demographics(analysis_df, "iq_fsiq")


# ==============================================================================
# 3. 범주형 변수 분석 (Chi-square + Cramer's V)
# ==============================================================================
print(">>> [Sex] Chi-square Analysis (3 Groups) <<<")

# 교차표
table_sex <- table(analysis_df$sex, analysis_df$group_3)
print("--- Cross Table (Count) ---")
print(table_sex)

# 카이제곱 검정
chisq_res <- chisq.test(table_sex)
print(chisq_res)

# Effect Size (Cramer's V) - 범주형의 효과크기
cramer_val <- cramer_v(table_sex)
print(paste(">>> Effect Size (Cramer's V):", sprintf("%.3f", cramer_val)))

cat("--------------------------------------------------------\n")


# ==============================================================================
# 4. 인종(Race) 빈도 분석
# ==============================================================================
print(">>> [Race] Frequency Analysis (3 Groups) <<<")

race_summary <- analysis_df %>%
  filter(!is.na(race)) %>%
  group_by(group_3, race) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  group_by(group_3) %>%
  mutate(
    Total = sum(Count),
    Percentage = sprintf("%.2f", (Count / Total) * 100)
  ) %>%
  arrange(group_3, desc(Count))

print("--- Race Summary Table ---")
print(race_summary)

print("--- Race Wide Format ---")
race_wide <- race_summary %>%
  select(group_3, race, Count) %>%
  pivot_wider(names_from = group_3, values_from = Count, values_fill = 0)

print(race_wide)






##### ***3집단 데이터 분포 보기 시각화*** #####
##### 3-Group Partial Correlation & Scatter Plots #####
##### Controlling for: Age, Sex, IQ #####
##### Updated: 11/29/25 #####

library(tidyverse)
library(ppcor)      # 편상관분석 패키지
library(patchwork)  # 플롯 결합

# ==============================================================================
# 1. 데이터 로드 및 3집단 생성 (이전과 동일)
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE)

# 기본 전처리
base_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  filter(!is.na(cnb_er40_cr)) %>% 
  mutate(
    # 편상관분석을 위해 Sex를 숫자형(0, 1)으로 변환해야 함
    sex_numeric = ifelse(sex == "M", 1, 0), 
    sex = factor(sex),
    age = as.numeric(age),
    iq_fsiq = suppressWarnings(as.numeric(iq_fsiq)),
    
    # 종속변수 숫자 변환
    across(starts_with("psychs"), as.numeric),
    across(starts_with("sips"), as.numeric),
    across(starts_with("caarms"), as.numeric),
    across(starts_with("chrnsipr"), as.numeric),
    across(starts_with("chrsofas"), as.numeric),
    across(starts_with("chrgfs"), as.numeric),
    across(starts_with("cnb_er40"), as.numeric),
    across(any_of(c("nsi_pr_total_score_items", "nsi_pr_total_score_domains", "chrcdss_total")), as.numeric)
  )

# Median Split (CHR 내에서)
chr_er_median <- median(base_df$cnb_er40_cr[base_df$phenotype == "CHR"], na.rm = TRUE)

# 그룹 할당
plot_df <- base_df %>%
  mutate(
    group_3 = case_when(
      phenotype == "HC" ~ "HC",
      phenotype == "CHR" & cnb_er40_cr <= chr_er_median ~ "CHR_Low_ER",
      phenotype == "CHR" & cnb_er40_cr >  chr_er_median ~ "CHR_High_ER"
    ),
    group_3 = factor(group_3, levels = c("HC", "CHR_Low_ER", "CHR_High_ER"))
  ) %>%
  filter(!is.na(group_3)) # 혹시 모를 결측 제거

print(">>> 분석 대상 그룹 분포:")
print(table(plot_df$group_3))


# ==============================================================================
# 2. 편상관분석 및 플롯 생성 함수
# ==============================================================================

# 색상 정의 (3그룹)
group_colors_3 <- c(
  "HC" = "skyblue", 
  "CHR_Low_ER" = "#e31a1c",  # Bad Performance
  "CHR_High_ER" = "#fb9a99"  # Good Performance
)

create_partial_corr_plot <- function(data, x_var, y_var, x_label, y_label) {
  
  # 데이터 유효성 검사 (결측치 제거)
  # 편상관분석을 위해 공변량까지 모두 있어야 함
  clean_data <- data %>% 
    filter(!is.na(!!sym(x_var)), !is.na(!!sym(y_var)), 
           !is.na(age), !is.na(sex_numeric), !is.na(iq_fsiq))
  
  if(nrow(clean_data) < 10) return(NULL)
  
  # --- 그룹별 편상관 계수 계산 ---
  stats_text <- clean_data %>%
    group_by(group_3) %>%
    summarise(
      # pcor.test 결과에서 estimate(r)와 p.value 추출
      r = tryCatch(pcor.test(!!sym(x_var), !!sym(y_var), 
                             list(age, sex_numeric, iq_fsiq))$estimate, error = function(e) NA),
      p = tryCatch(pcor.test(!!sym(x_var), !!sym(y_var), 
                             list(age, sex_numeric, iq_fsiq))$p.value, error = function(e) NA)
    ) %>%
    mutate(
      label = paste0("r=", round(r, 2), "\np=", round(p, 3)),
      # 텍스트 표시 위치 지정 (그래프 상단)
      x_pos = max(clean_data[[x_var]], na.rm = TRUE),
      y_pos = max(clean_data[[y_var]], na.rm = TRUE)
    )
  
  # --- 플롯 생성 ---
  p <- ggplot(clean_data, aes(x = .data[[x_var]], y = .data[[y_var]], color = group_3, fill = group_3)) +
    # 점 찍기
    geom_point(alpha = 0.6, size = 2) +
    
    # 회귀선 (단순 선형 회귀 추세선 - 시각적 가이드용)
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
    
    # 3개 그룹으로 패널 나누기 (Facet Wrap)
    facet_wrap(~ group_3, scales = "fixed") +
    
    # 편상관 통계값 텍스트 표시
    geom_text(data = stats_text, aes(x = -Inf, y = Inf, label = label),
              hjust = -0.1, vjust = 1.2, color = "black", size = 3.5, inherit.aes = FALSE) +
    
    scale_color_manual(values = group_colors_3) +
    scale_fill_manual(values = group_colors_3) +
    labs(x = x_label, y = y_label) +
    theme_classic() +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "gray95"), # 패널 제목 배경
      strip.text = element_text(face = "bold", size = 10)
    )
  
  return(p)
}


# ==============================================================================
# 3. 변수 리스트 정의 (X축: 증상/기능, Y축: ER40)
# ==============================================================================

# X축 변수들 (Clinical & Social Measures)
x_vars_list <- c(
  "nsi_pr_total_score_items",                   # NSI Total
  "chrnsipr_motivation_and_pleasure_dimension", # MAP
  "chrnsipr_diminished_expression_dimension",   # EXP
  "psychs_pos_tot",                             # PSYCHS Total
  "sips_pos_tot",                               # SIPS Total
  "chrsofas_currscore",                         # SOFAS Current
  "chrgfs_gf_social_scale",                     # GFS Social
  "chrcdss_total"                               # Depression
)

x_labels_list <- c(
  "NSI Total Score", "MAP Dimension", "EXP Dimension", 
  "PSYCHS Pos Total", "SIPS Pos Total", 
  "SOFAS Score", "GFS Social Scale", "CDSS Depression"
)

# Y축 변수들 (ER40)
y_vars_list <- c("cnb_er40_cr", "cnb_er40_rtcr")
y_labels_list <- c("ER40 Accuracy (Correct)", "ER40 Reaction Time (ms)")


# ==============================================================================
# 4. 플롯 생성 및 저장
# ==============================================================================

# (1) ER40 Accuracy vs Clinical Variables
print(">>> Generating Partial Correlation Plots for ER40 Accuracy...")
plots_acc <- map2(x_vars_list, x_labels_list, 
                  ~create_partial_corr_plot(plot_df, .x, "cnb_er40_cr", .y, "ER40 Accuracy"))

plots_acc <- plots_acc[!sapply(plots_acc, is.null)]

# 파일 저장 (8개 변수 x 3그룹 패널 = 좀 크니까 나눠서 저장하거나 크게 저장)
# 4행 2열 형태로 배치
combined_acc <- wrap_plots(plots_acc, ncol = 2) + 
  plot_annotation(
    title = "Partial Correlations (controlled for Age, Sex, IQ): Clinical vs. ER40 Accuracy",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

ggsave("PartialCorr_3Group_ER40_Accuracy.png", combined_acc, width = 12, height = 16, dpi = 300)
print("저장 완료: PartialCorr_3Group_ER40_Accuracy.png")


# (2) ER40 RT vs Clinical Variables
print(">>> Generating Partial Correlation Plots for ER40 Reaction Time...")
plots_rt <- map2(x_vars_list, x_labels_list, 
                 ~create_partial_corr_plot(plot_df, .x, "cnb_er40_rtcr", .y, "ER40 Reaction Time"))

plots_rt <- plots_rt[!sapply(plots_rt, is.null)]

combined_rt <- wrap_plots(plots_rt, ncol = 2) + 
  plot_annotation(
    title = "Partial Correlations (controlled for Age, Sex, IQ): Clinical vs. ER40 RT",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

ggsave("PartialCorr_3Group_ER40_RT.png", combined_rt, width = 12, height = 16, dpi = 300)
print("저장 완료: PartialCorr_3Group_ER40_RT.png")

print("모든 편상관분석 및 시각화 완료!")







##### CHR Subgroup Comparison (Box Plot Version) #####
##### Excludes HC from plots #####
##### Updated: Box Plot applied #####

library(tidyverse)
library(emmeans)
library(patchwork)

# ==============================================================================
# 1. 데이터 준비 (이미 로드되어 있다면 생략 가능)
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
# df <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE) 
# (위 줄은 이미 데이터가 메모리에 있다면 주석 처리해도 됩니다)

# 데이터가 없으면 다시 로드 및 전처리 (안전을 위해 포함)
if(!exists("chr_only_df")) {
  df <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE)
  
  base_df <- df %>%
    filter(phenotype %in% c("CHR", "HC")) %>%
    filter(!is.na(cnb_er40_cr)) %>% 
    mutate(
      sex = factor(sex),
      age = as.numeric(age),
      iq_fsiq = suppressWarnings(as.numeric(iq_fsiq)),
      across(starts_with("psychs"), as.numeric),
      across(starts_with("sips"), as.numeric),
      across(starts_with("caarms"), as.numeric),
      across(starts_with("chrnsipr"), as.numeric),
      across(starts_with("chrsofas"), as.numeric),
      across(starts_with("chrgfs"), as.numeric),
      across(starts_with("cnb_er40"), as.numeric),
      across(any_of(c("nsi_pr_total_score_items", "nsi_pr_total_score_domains", "chrcdss_total")), as.numeric)
    )
  
  chr_er_median <- median(base_df$cnb_er40_cr[base_df$phenotype == "CHR"], na.rm = TRUE)
  
  chr_only_df <- base_df %>%
    filter(phenotype == "CHR") %>%
    mutate(
      group_2 = ifelse(cnb_er40_cr <= chr_er_median, "CHR_Low_ER", "CHR_High_ER"),
      group_2 = factor(group_2, levels = c("CHR_Low_ER", "CHR_High_ER"))
    )
}

# ==============================================================================
# 2. [수정됨] 박스 플롯 생성 함수
# ==============================================================================

group_colors_2 <- c("CHR_Low_ER" = "#e31a1c", "CHR_High_ER" = "#fb9a99")
group_labels_2 <- c("CHR Low ER\n(Impaired)", "CHR High ER\n(Intact)")

create_chr_2group_box_plot <- function(data_df, y_var, plot_title) {
  
  clean_data <- data_df %>% 
    filter(!is.na(!!sym(y_var)), !is.na(age), !is.na(sex), !is.na(iq_fsiq))
  
  if(nrow(clean_data) < 10) return(NULL)
  
  # ANCOVA Adjusted Mean 계산
  model <- lm(as.formula(paste(y_var, "~ group_2 + age + sex + iq_fsiq")), data = clean_data)
  emm_df <- as.data.frame(emmeans(model, ~ group_2))
  
  p <- ggplot(clean_data, aes(x = group_2, y = .data[[y_var]], fill = group_2)) +
    
    # [변경] 1. 박스 플롯 (Boxplot)
    # outlier.shape = NA: 지터 점과 중복되지 않게 아웃라이어 숨김
    geom_boxplot(alpha = 0.6, width = 0.5, outlier.shape = NA, color = "gray40") +
    
    # 2. 지터 (개별 점)
    geom_jitter(width = 0.15, alpha = 0.3, size = 1.2, color = "gray50") +
    
    # 3. 평균 및 에러바 (Diamonds) - 평균 차이를 강조
    geom_errorbar(data = emm_df, aes(x = group_2, ymin = lower.CL, ymax = upper.CL, y = emmean),
                  color = "black", width = 0.15, linewidth = 0.8, inherit.aes = FALSE) +
    geom_point(data = emm_df, aes(x = group_2, y = emmean),
               color = "black", size = 4, shape = 18, inherit.aes = FALSE) +
    
    # 4. 스타일링
    scale_fill_manual(values = group_colors_2, labels = group_labels_2) +
    scale_x_discrete(labels = group_labels_2) +
    labs(title = plot_title, y = "Adjusted Score", x = NULL) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      legend.position = "none",
      axis.text.x = element_text(face = "bold", size = 10)
    )
  
  return(p)
}

save_combined_plot <- function(plot_list, filename, n_col = 3, width = 12, height = 5) {
  plot_list <- plot_list[!sapply(plot_list, is.null)]
  if(length(plot_list) > 0) {
    ggsave(filename, wrap_plots(plot_list, ncol = n_col), width = width, height = height, dpi = 300)
    print(paste("저장 완료:", filename))
  }
}


# ==============================================================================
# 3. 플롯 재생성 및 저장
# ==============================================================================

# (1) Positive Symptoms (Global)
vars_pos <- c("psychs_pos_tot", "sips_pos_tot", "caarms_pos_tot")
plots_pos <- map2(vars_pos, c("PSYCHS Total", "SIPS Total", "CAARMS Total"), 
                  ~create_chr_2group_box_plot(chr_only_df, .x, .y))
save_combined_plot(plots_pos, "BoxPlot_CHR_Only_Positive_Global.png", n_col = 3)

# (2) Positive Symptoms (SIPS Items)
vars_sips <- c("psychs_sips_p1", "psychs_sips_p2", "psychs_sips_p3", "psychs_sips_p4", "psychs_sips_p5")
plots_sips <- map2(vars_sips, c("SIPS P1", "SIPS P2", "SIPS P3", "SIPS P4", "SIPS P5"), 
                   ~create_chr_2group_box_plot(chr_only_df, .x, .y))
save_combined_plot(plots_sips, "BoxPlot_CHR_Only_Positive_SIPS.png", n_col = 3, width = 12, height = 8)

# (3) Positive Symptoms (CAARMS Items)
vars_caarms <- c("psychs_caarms_p1", "psychs_caarms_p2", "psychs_caarms_p3", "psychs_caarms_p4")
plots_caarms <- map2(vars_caarms, c("CAARMS P1", "CAARMS P2", "CAARMS P3", "CAARMS P4"), 
                     ~create_chr_2group_box_plot(chr_only_df, .x, .y))
save_combined_plot(plots_caarms, "BoxPlot_CHR_Only_Positive_CAARMS.png", n_col = 2, width = 10, height = 8)

# (4) Negative Symptoms
vars_neg <- c("nsi_pr_total_score_items", "nsi_pr_total_score_domains", 
              "chrnsipr_motivation_and_pleasure_dimension", "chrnsipr_diminished_expression_dimension", 
              "chrnsipr_avolition_domain", "chrnsipr_asociality_domain", 
              "chrnsipr_anhedonia_domain", "chrnsipr_blunted_affect_domain")
titles_neg <- c("NSI Total", "NSI Domains", "MAP", "EXP", "Avolition", "Asociality", "Anhedonia", "Blunted Affect")
plots_neg <- map2(vars_neg, titles_neg, ~create_chr_2group_box_plot(chr_only_df, .x, .y))
save_combined_plot(plots_neg, "BoxPlot_CHR_Only_Negative.png", n_col = 4, width = 16, height = 8)

# (5) Social Functioning
vars_soc <- c("chrsofas_currscore", "chrsofas_currscore12mo", "chrgfs_gf_social_scale", "chrgfs_overallsat")
titles_soc <- c("SOFAS (Current)", "SOFAS (Lowest)", "GFS Social", "GFS Overall")
plots_soc <- map2(vars_soc, titles_soc, ~create_chr_2group_box_plot(chr_only_df, .x, .y))
save_combined_plot(plots_soc, "BoxPlot_CHR_Only_Social.png", n_col = 4, width = 15, height = 5)

# (6) Depression
p_cdss <- create_chr_2group_box_plot(chr_only_df, "chrcdss_total", "Depression (CDSS)")
ggsave("BoxPlot_CHR_Only_Depression.png", p_cdss, width = 5, height = 5, dpi = 300)

print("박스 플롯 생성 완료! (BoxPlot_*.png 파일을 확인하세요)")






################################################################################
##### AMPSCZ Project: Full LPA Pipeline (CHR Group, 5 Emotions) #####
################################################################################

library(tidyverse)
library(tidyLPA)

# ==============================================================================
# 1. 데이터 로드 및 전처리
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df_master <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE)

# 분석 대상 변수 설정
target_vars <- c("cnb_er40_ang", "cnb_er40_fear", "cnb_er40_hap", "cnb_er40_noe", "cnb_er40_sad")

# CHR 그룹 추출 및 결측치 제거
chr_prep <- df_master %>%
  filter(phenotype == "CHR") %>%
  select(subject_id, all_of(target_vars)) %>%
  drop_na(all_of(target_vars))

# 분석용 데이터 스케일링 (Z-score)
lpa_input <- chr_prep %>%
  select(all_of(target_vars)) %>%
  mutate(across(everything(), ~ as.numeric(scale(.))))

# 컬럼명 단순화 (그래프용)
colnames(lpa_input) <- gsub("cnb_er40_", "", colnames(lpa_input))

cat("--- 데이터 준비 완료 ---\n")
cat("최종 분석 대상자 수:", nrow(chr_prep), "명\n\n")

# ==============================================================================
# 2. LPA 모델 실행 (Model 1: Equal variances, Zero covariances)
# ==============================================================================
# K=1부터 4까지 돌려보고 통계치 비교
print("LPA 모델 추정 중 (K=1 to 4)...")
lpa_results <- lpa_input %>%
  estimate_profiles(1:4, variances = "equal", covariances = "zero")

# 모델 적합도 리포트 출력
fit_stats <- get_fit(lpa_results)
print("--- 모델 적합도 통계 (Model Fit Statistics) ---")
print(fit_stats %>% select(Model, Classes, AIC, BIC, Entropy))

# ==============================================================================
# 3. K=2와 K=3의 인원수 배분 비교 (연구자님 확인용)
# ==============================================================================
# K=2 추출
k2_dist <- get_data(lpa_results) %>%
  filter(classes_number == 2) %>%
  distinct(id, .keep_all = TRUE)

# K=3 추출
k3_dist <- get_data(lpa_results) %>%
  filter(classes_number == 3) %>%
  distinct(id, .keep_all = TRUE)

cat("\n--- 군집별 인원수 배분 비교 ---\n")
cat("[K=2 모델 인원수]\n")
print(table(k2_dist$Class))

cat("\n[K=3 모델 인원수]\n")
print(table(k3_dist$Class))

# ==============================================================================
# 4. 최종 모델 선택 및 군집 할당 (K=3 기준)
# ==============================================================================
final_k <- 3 

# 3개 군집 모델의 데이터만 1인 1행으로 추출
final_assignments <- get_data(lpa_results) %>%
  filter(classes_number == final_k) %>%
  distinct(id, .keep_all = TRUE) %>%
  arrange(id)

# [수정 포인트] 군집 번호를 의미 있는 라벨로 변경
# Class 1(137명)이 저득점군, 2(1388명)가 평균군, 3(80명)이 고득점군인 경우:
chr_with_clusters <- chr_prep %>%
  mutate(LPA_Cluster = final_assignments$Class) %>%
  mutate(Cognitive_Group = case_when(
    LPA_Cluster == 1 ~ "Impaired",
    LPA_Cluster == 2 ~ "Average",
    LPA_Cluster == 3 ~ "High_Performer",
    TRUE ~ NA_character_
  ))

cat("\n--- 최종 할당 그룹 확인 ---\n")
print(table(chr_with_clusters$Cognitive_Group))

# ==============================================================================
# 5. 시각화 (선택한 K값 기준)
# ==============================================================================
p_profile <- lpa_results %>%
  plot_profiles() +
  labs(title = paste("LPA Profile (K =", final_k, ")"),
       subtitle = "CHR Group Emotion Recognition (Standardized)") +
  theme_minimal()

print(p_profile)

# ==============================================================================
# 6. 최종 마스터 데이터와 병합 및 저장
# ==============================================================================
# 새로 만든 Cognitive_Group 컬럼까지 포함해서 병합
final_output <- df_master %>%
  left_join(chr_with_clusters %>% select(subject_id, LPA_Cluster, Cognitive_Group), 
            by = "subject_id")

# 결과 저장
write_csv(final_output, "AMPSCZ_Final_with_LPA_Detailed.csv")

cat("\n✅ 모든 과정 완료! 'AMPSCZ_Final_with_LPA_Detailed.csv'로 저장되었습니다.\n")









##### high vs. low #####
##### Subgroup Analysis (8 Scenarios: Median & Tertile) #####
##### Updated: NSI, MAP, EXP, ER40 Splits #####

library(tidyverse)
library(emmeans)  # 사후검정
library(car)      # Anova (Type III)

# ==============================================================================
# 1. 데이터 로드 및 전처리
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE)

# 기본 클리닝
base_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  filter(!is.na(cnb_er40_cr)) %>% # ER40 있는 사람만
  mutate(
    sex = factor(sex),
    age = as.numeric(age),
    iq_fsiq = as.numeric(iq_fsiq),
    
    # 분석할 변수들 숫자 변환
    across(starts_with("psychs"), as.numeric),
    across(starts_with("sips"), as.numeric),
    across(starts_with("caarms"), as.numeric),
    across(starts_with("cnb_er40"), as.numeric),
    across(starts_with("chrnsipr"), as.numeric), # NSI 도메인 포함
    across(starts_with("chrsofas"), as.numeric),
    across(starts_with("chrgfs"), as.numeric),
    nsi_total = as.numeric(nsi_pr_total_score_items)
  )

print(paste("분석 대상 N수:", nrow(base_df)))


# ==============================================================================
# 2. 함수 정의: 데이터 분할 & ANCOVA
# ==============================================================================

# [함수 1] 데이터 나누기 (Median or Tertile)
get_subgroup_data <- function(data, split_var, method = "median") {
  
  chr_data <- data %>% filter(phenotype == "CHR")
  hc_data  <- data %>% filter(phenotype == "HC") %>% mutate(subgroup = "HC")
  
  vals <- chr_data[[split_var]]
  
  if (method == "median") {
    cutoff <- median(vals, na.rm = TRUE)
    chr_data <- chr_data %>%
      mutate(subgroup = ifelse(!!sym(split_var) >= cutoff, "CHR_High", "CHR_Low"))
    
  } else if (method == "tertile") {
    q1 <- quantile(vals, 1/3, na.rm = TRUE)
    q2 <- quantile(vals, 2/3, na.rm = TRUE)
    
    chr_data <- chr_data %>%
      mutate(subgroup = case_when(
        !!sym(split_var) <= q1 ~ "CHR_Low",
        !!sym(split_var) >= q2 ~ "CHR_High",
        TRUE ~ NA_character_
      )) %>%
      filter(!is.na(subgroup)) # 중간 그룹 삭제
  }
  
  final_df <- bind_rows(hc_data, chr_data) %>%
    mutate(subgroup = factor(subgroup, levels = c("HC", "CHR_Low", "CHR_High")))
  
  return(final_df)
}

# [함수 2] 통계 분석 (ANCOVA + Pairwise)
run_subgroup_ancova <- function(data, outcome_vars, title) {
  
  print(paste("■■■■■ [", title, "] ■■■■■"))
  print(table(data$subgroup)) 
  
  results_list <- list()
  
  for (dv in outcome_vars) {
    if(!dv %in% names(data)) next
    
    # Model: y ~ Subgroup + Age + Sex + IQ
    formula <- as.formula(paste(dv, "~ subgroup + age + sex + iq_fsiq"))
    model <- lm(formula, data = data)
    
    # 1. Main Effect
    anova_res <- car::Anova(model, type = "III")
    p_main <- anova_res["subgroup", "Pr(>F)"]
    
    # 2. Pairwise (HC vs Low, HC vs High, Low vs High)
    emm <- emmeans(model, ~ subgroup)
    pairs_res <- pairs(emm, adjust = "tukey") %>% as.data.frame()
    
    est_hc_low  <- pairs_res %>% filter(contrast == "HC - CHR_Low") %>% pull(p.value)
    est_hc_high <- pairs_res %>% filter(contrast == "HC - CHR_High") %>% pull(p.value)
    est_low_high <- pairs_res %>% filter(contrast == "CHR_Low - CHR_High") %>% pull(p.value)
    
    res_row <- tibble(
      Variable = dv,
      P_Main_ANOVA = p_main,
      P_HC_vs_Low = est_hc_low,
      P_HC_vs_High = est_hc_high,
      P_Low_vs_High = est_low_high
    )
    results_list[[dv]] <- res_row
  }
  
  final_res <- bind_rows(results_list) %>%
    mutate(across(where(is.numeric), \(x) round(x, 4)))
  
  print(final_res)
  cat("\n\n")
}


# ==============================================================================
# 3. 결과 변수 리스트 정의
# ==============================================================================

# (A) Negative Symptom 계열로 나눴을 때 볼 변수들 (PS, ER, SF)
# NSI Total, MAP, EXP로 나눴을 때 -> 이 변수들을 확인
vars_outcomes_for_ns_groups <- c(
  "psychs_pos_tot", "sips_pos_tot", "caarms_pos_tot",           # Positive
  "cnb_er40_cr", "cnb_er40_rtcr",                               # ER Global
  "cnb_er40_ang", "cnb_er40_fear", "cnb_er40_hap", "cnb_er40_sad", "cnb_er40_noe", # ER Emotions
  "chrsofas_currscore", "chrgfs_gf_social_scale"                # Social Functioning
)

# (B) ER40로 나눴을 때 볼 변수들 (NS, PS, SF)
# ER40으로 나눴을 때 -> 증상과 기능을 확인
vars_outcomes_for_er_groups <- c(
  "nsi_pr_total_score_items",                                   # NS Total
  "chrnsipr_motivation_and_pleasure_dimension",                 # MAP
  "chrnsipr_diminished_expression_dimension",                   # EXP
  "psychs_pos_tot", "sips_pos_tot",                             # Positive
  "chrsofas_currscore", "chrgfs_gf_social_scale"                # Social Functioning
)


# ==============================================================================
# 4. 분석 실행 (8 Scenarios)
# ==============================================================================

# --- PART 1: Median Split (High vs Low) ---

# 1. Median Split by NSI Total
df_med_nsi <- get_subgroup_data(base_df, "nsi_pr_total_score_items", "median")
run_subgroup_ancova(df_med_nsi, vars_outcomes_for_ns_groups, "1. Median Split: NSI Total")

# 2. Median Split by MAP (Motivation/Pleasure)
df_med_map <- get_subgroup_data(base_df, "chrnsipr_motivation_and_pleasure_dimension", "median")
run_subgroup_ancova(df_med_map, vars_outcomes_for_ns_groups, "2. Median Split: MAP Domain")

# 3. Median Split by EXP (Diminished Expression)
df_med_exp <- get_subgroup_data(base_df, "chrnsipr_diminished_expression_dimension", "median")
run_subgroup_ancova(df_med_exp, vars_outcomes_for_ns_groups, "3. Median Split: EXP Domain")

# 4. Median Split by ER40 Accuracy
df_med_er <- get_subgroup_data(base_df, "cnb_er40_cr", "median")
run_subgroup_ancova(df_med_er, vars_outcomes_for_er_groups, "4. Median Split: ER40 Accuracy")


# --- PART 2: Tertile Split (Extreme Groups) ---

# 5. Tertile Split by NSI Total
df_tert_nsi <- get_subgroup_data(base_df, "nsi_pr_total_score_items", "tertile")
run_subgroup_ancova(df_tert_nsi, vars_outcomes_for_ns_groups, "5. Tertile Split: NSI Total")

# 6. Tertile Split by MAP (Motivation/Pleasure)
df_tert_map <- get_subgroup_data(base_df, "chrnsipr_motivation_and_pleasure_dimension", "tertile")
run_subgroup_ancova(df_tert_map, vars_outcomes_for_ns_groups, "6. Tertile Split: MAP Domain")

# 7. Tertile Split by EXP (Diminished Expression)
df_tert_exp <- get_subgroup_data(base_df, "chrnsipr_diminished_expression_dimension", "tertile")
run_subgroup_ancova(df_tert_exp, vars_outcomes_for_ns_groups, "7. Tertile Split: EXP Domain")

# 8. Tertile Split by ER40 Accuracy
df_tert_er <- get_subgroup_data(base_df, "cnb_er40_cr", "tertile")
run_subgroup_ancova(df_tert_er, vars_outcomes_for_er_groups, "8. Tertile Split: ER40 Accuracy")










##### 4-Group Analysis (Publication Quality Box Plots) #####
##### Groups: HC_Prescient, HC_Pronet, CHR_Prescient, CHR_Pronet #####
##### Updated: Box Plot, Stats, Stars, Smart Zoom #####

library(tidyverse)
library(broom)
library(emmeans)
library(patchwork)
library(car)

# ==============================================================================
# 1. 데이터 로드 및 전처리
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")
df <- read_csv("AMPSCZ_Final_Master_Filtered", show_col_types = FALSE)

analysis_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  filter(!is.na(cnb_er40_cr)) %>% 
  mutate(
    # 4집단 변수 생성
    site_phenotype_raw = paste(phenotype, site, sep = "_"),
    site_phenotype = factor(site_phenotype_raw, 
                            levels = c("HC_Prescient", "HC_Pronet", "CHR_Prescient", "CHR_Pronet")),
    
    sex = factor(sex),
    age = as.numeric(age),
    iq_fsiq = suppressWarnings(as.numeric(iq_fsiq)),
    
    across(starts_with("psychs"), as.numeric),
    across(starts_with("sips"), as.numeric),
    across(starts_with("caarms"), as.numeric),
    across(starts_with("chrnsipr"), as.numeric),
    across(starts_with("chrsofas"), as.numeric),
    across(starts_with("chrgfs"), as.numeric),
    across(starts_with("cnb_er40"), as.numeric),
    across(any_of(c("nsi_pr_total_score_items", "nsi_pr_total_score_domains", "chrcdss_total")), as.numeric)
  )

print(paste("분석 대상 N수:", nrow(analysis_df)))


# ==============================================================================
# 2. ANCOVA 함수 (통계 계산)
# ==============================================================================
run_ancova_stats_4group <- function(data, var_list) {
  valid_vars <- intersect(var_list, names(data))
  results_list <- list()
  
  for (dv in valid_vars) {
    formula <- as.formula(paste(dv, "~ site_phenotype + age + sex + iq_fsiq"))
    model <- lm(formula, data = data)
    
    # ANOVA
    anova_res <- car::Anova(model, type = "III")
    f_stat <- anova_res["site_phenotype", "F value"]
    p_val  <- anova_res["site_phenotype", "Pr(>F)"]
    
    ss_effect <- anova_res["site_phenotype", "Sum Sq"]
    ss_resid  <- anova_res["Residuals", "Sum Sq"]
    eta_sq    <- ss_effect / (ss_effect + ss_resid)
    
    res_row <- tibble(
      Variable = dv,
      F_stat = f_stat,
      P_Value = p_val,
      Eta_Sq = eta_sq
    )
    results_list[[dv]] <- res_row
  }
  
  final_res <- bind_rows(results_list) %>%
    mutate(p_adj_FDR = p.adjust(P_Value, method = "fdr"))
  
  return(final_res)
}


# ==============================================================================
# 3. [핵심 수정] 시각화 함수 (별표 그리기 로직 추가)
# ==============================================================================

group_colors_4 <- c(
  "HC_Prescient" = "#a6cee3", "HC_Pronet" = "#1f78b4",
  "CHR_Prescient"= "#fb9a99", "CHR_Pronet" = "#e31a1c"
)

create_annotated_box_plot_4group <- function(data_df, y_var, plot_title, stats_df) {
  
  clean_data <- data_df %>% filter(!is.na(!!sym(y_var)), !is.na(age), !is.na(sex), !is.na(iq_fsiq))
  if(nrow(clean_data) < 10) return(NULL)
  
  # 1. 모델링 및 EMMs 계산
  model <- lm(as.formula(paste(y_var, "~ site_phenotype + age + sex + iq_fsiq")), data = clean_data)
  emm_df <- as.data.frame(emmeans(model, ~ site_phenotype))
  
  # 2. Tukey Post-hoc 계산 및 유의한 쌍 추출
  emm_pairs <- emmeans(model, ~ site_phenotype)
  pairs_df <- pairs(emm_pairs, adjust = "tukey") %>% 
    as.data.frame() %>%
    filter(p.value < 0.05) # 유의한 것만 남김
  
  # 3. 통계 정보 (Subtitle)
  stat_row <- stats_df %>% filter(Variable == y_var)
  f_val <- sprintf("%.2f", stat_row$F_stat)
  remove_zero <- function(x) sub("^0\\.", ".", sprintf("%.3f", x))
  eta_val <- remove_zero(stat_row$Eta_Sq)
  
  p_val_raw <- stat_row$p_adj_FDR
  if(p_val_raw < 0.001) {
    sub_expr <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] < ".001," ~ eta[p]^2 == .(eta_val))
  } else {
    p_str <- remove_zero(p_val_raw)
    sub_expr <- bquote(italic(F) == .(f_val) * "," ~ italic(p)[FDR] == .(p_str) * "," ~ eta[p]^2 == .(eta_val))
  }
  
  # 4. Y축 범위 및 별표 위치 계산 (Smart Zoom & Stacking)
  y_vals <- clean_data[[y_var]]
  y_max <- max(y_vals, na.rm = TRUE)
  y_min <- min(y_vals, na.rm = TRUE)
  y_range <- y_max - y_min
  if(y_range == 0) y_range <- 1
  
  # 기본 상단 여백 (별표 없으면 이만큼)
  base_top <- y_max + (y_range * 0.1)
  
  # 별표가 들어갈 층(Layer) 높이
  step_h <- y_range * 0.1
  curr_h <- y_max + (y_range * 0.05)
  
  # 별표 개수에 따라 상단 여백 확장
  sig_count <- nrow(pairs_df)
  final_top <- base_top + (sig_count * step_h * 0.8)
  
  # 하단 여백 (데이터 분포에 맞게)
  ylim_bottom <- y_min - (y_range * 0.05)
  
  # 5. 플롯 그리기 (Box + Jitter)
  p <- ggplot(clean_data, aes(x = site_phenotype, y = .data[[y_var]], fill = site_phenotype)) +
    geom_boxplot(alpha = 0.5, width = 0.6, outlier.shape = NA, color = "gray30") +
    geom_jitter(width = 0.2, alpha = 0.4, size = 1.0, color = "gray40") +
    
    # Adjusted Mean
    geom_point(data = emm_df, aes(x = site_phenotype, y = emmean),
               color = "black", size = 3.5, shape = 18, inherit.aes = FALSE) +
    
    scale_fill_manual(values = group_colors_4) +
    coord_cartesian(ylim = c(ylim_bottom, final_top)) + # 계산된 Top 적용
    
    labs(title = plot_title, subtitle = sub_expr, y = "Score", x = NULL) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray20"),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
    )
  
  # 6. 별표 반복문 (Loop for Significance Bars)
  if(nrow(pairs_df) > 0) {
    # Factor 레벨 인덱스를 알기 위한 매핑
    levs <- levels(clean_data$site_phenotype)
    
    for(i in 1:nrow(pairs_df)) {
      # Contrast 문자열 분리 ("A - B")
      pair_names <- unlist(strsplit(as.character(pairs_df$contrast[i]), " - "))
      idx1 <- which(levs == pair_names[1])
      idx2 <- which(levs == pair_names[2])
      
      # 별표 종류
      pval <- pairs_df$p.value[i]
      sig_label <- ifelse(pval < 0.001, "***", ifelse(pval < 0.01, "**", "*"))
      
      # 그리기
      p <- p + annotate("segment", x = idx1, xend = idx2, y = curr_h, yend = curr_h) +
        annotate("text", x = (idx1 + idx2)/2, y = curr_h + (step_h * 0.2), label = sig_label, size = 4)
      
      # 다음 별표를 위해 높이 올리기
      curr_h <- curr_h + step_h
    }
  }
  
  return(p)
}

save_plots <- function(plot_list, filename, n_col = 3, width = 12, height = 5) {
  plot_list <- plot_list[!sapply(plot_list, is.null)]
  if(length(plot_list) > 0) ggsave(filename, wrap_plots(plot_list, ncol = n_col), width = width, height = height, dpi = 300)
}


# ==============================================================================
# 4. 실행 및 저장
# ==============================================================================

# (1) Positive
vars_pos <- c("psychs_pos_tot", "sips_pos_tot", "caarms_pos_tot")
stats_pos <- run_ancova_stats_4group(analysis_df, vars_pos)
plots_pos <- map2(vars_pos, c("PSYCHS Total", "SIPS Total", "CAARMS Total"), 
                  ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_pos))
save_plots(plots_pos, "BoxPlot_4Group_Star_Positive.png", n_col = 3)

# (2) SIPS Items
vars_sips <- c("psychs_sips_p1", "psychs_sips_p2", "psychs_sips_p3", "psychs_sips_p4", "psychs_sips_p5")
stats_sips <- run_ancova_stats_4group(analysis_df, vars_sips)
plots_sips <- map2(vars_sips, c("SIPS P1", "SIPS P2", "SIPS P3", "SIPS P4", "SIPS P5"), 
                   ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_sips))
save_plots(plots_sips, "BoxPlot_4Group_Star_SIPS.png", n_col = 3, width = 12, height = 8)

# (3) CAARMS Items
vars_caarms <- c("psychs_caarms_p1", "psychs_caarms_p2", "psychs_caarms_p3", "psychs_caarms_p4")
stats_caarms <- run_ancova_stats_4group(analysis_df, vars_caarms)
plots_caarms <- map2(vars_caarms, c("CAARMS P1", "CAARMS P2", "CAARMS P3", "CAARMS P4"), 
                     ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_caarms))
save_plots(plots_caarms, "BoxPlot_4Group_Star_CAARMS.png", n_col = 2, width = 10, height = 8)

# (4) Negative
vars_neg <- c("nsi_pr_total_score_items", "nsi_pr_total_score_domains", 
              "chrnsipr_motivation_and_pleasure_dimension", "chrnsipr_diminished_expression_dimension", 
              "chrnsipr_avolition_domain", "chrnsipr_asociality_domain", 
              "chrnsipr_anhedonia_domain", "chrnsipr_blunted_affect_domain")
titles_neg <- c("NSI Total (Items)", "NSI Total (Domains)", "MAP", "EXP", "Avolition", "Asociality", "Anhedonia", "Blunted Affect")
stats_neg <- run_ancova_stats_4group(analysis_df, vars_neg)
plots_neg <- map2(vars_neg, titles_neg, ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_neg))
save_plots(plots_neg, "BoxPlot_4Group_Star_Negative.png", n_col = 4, width = 16, height = 8)

# (5) Social
vars_soc <- c("chrsofas_currscore", "chrsofas_currscore12mo", "chrgfs_gf_social_scale", "chrgfs_overallsat")
titles_soc <- c("SOFAS (Current)", "SOFAS (Lowest)", "GFS Social", "GFS Overall")
stats_soc <- run_ancova_stats_4group(analysis_df, vars_soc)
plots_soc <- map2(vars_soc, titles_soc, ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_soc))
save_plots(plots_soc, "BoxPlot_4Group_Star_Social.png", n_col = 4, width = 15, height = 6)

# (6) ER40
vars_er <- c("cnb_er40_cr", "cnb_er40_rtcr", "cnb_er40_ang", "cnb_er40_fear", "cnb_er40_sad", "cnb_er40_hap", "cnb_er40_noe")
titles_er <- c("ER40 Accuracy", "ER40 RT", "Anger", "Fear", "Sadness", "Happiness", "Neutral")
stats_er <- run_ancova_stats_4group(analysis_df, vars_er)
plots_er <- map2(vars_er, titles_er, ~create_annotated_box_plot_4group(analysis_df, .x, .y, stats_er))
save_plots(plots_er, "BoxPlot_4Group_Star_ER40.png", n_col = 4, width = 16, height = 8)

# (7) Depression
stats_cdss <- run_ancova_stats_4group(analysis_df, "chrcdss_total")
p_cdss <- create_annotated_box_plot_4group(analysis_df, "chrcdss_total", "Depression (CDSS)", stats_cdss)
ggsave("BoxPlot_4Group_Star_Depression.png", p_cdss, width = 6, height = 6, dpi = 300)

print("4집단(Site x Phenotype) 별표 포함 시각화 완료!")
