setwd("C:/Users/Hanson Lee/Desktop/NDA3/combined")

library(tidyverse)

# 1. 파일명 정의
file_prescient <- "AMPSCZ-combined-redcap_baseline_PRESCIENT-day1to1"
file_pronet    <- "AMPSCZ-combined-redcap_baseline_ProNET-day1to1"

# 2. 데이터 읽기 (첫 줄이 변수명이므로 skip 옵션 삭제)
# 모든 데이터를 문자로 읽어서 에러를 방지합니다.
df_pres <- read_csv(paste0(file_prescient, ".csv"), col_types = cols(.default = "c"), show_col_types = FALSE)
df_pro  <- read_csv(paste0(file_pronet, ".csv"),    col_types = cols(.default = "c"), show_col_types = FALSE)

# 3. 변수명 정리 (소문자 변환 + 공백 제거)
# 대소문자가 달라서 매칭 안 되는 걸 막아줍니다.
names(df_pres) <- tolower(trimws(names(df_pres)))
names(df_pro)  <- tolower(trimws(names(df_pro)))

# 4. Site 컬럼 추가 (출처 표시)
df_pres$site <- "Prescient"
df_pro$site  <- "Pronet"

# 5. [핵심] ProNET에 있는 컬럼만 Prescient에서 남기기
# ProNET의 변수 목록을 가져옵니다 (여기엔 방금 추가한 'site'도 포함됨)
target_cols <- names(df_pro)

# any_of() 함수가 알아서 겹치는 것만 쏙 골라줍니다.
df_pres_filtered <- df_pres %>% select(any_of(target_cols))

cat("✂️ 컬럼 정리 완료: Prescient가", ncol(df_pres), "개에서", ncol(df_pres_filtered), "개로 줄었습니다.\n")

# 6. 합치기 (세로 병합)
final_df <- bind_rows(df_pres_filtered, df_pro)

# 7. 결과 확인
cat("🎉 병합 완료! 총 행 수:", nrow(final_df), "\n")

# ID(subject_id)와 site가 잘 들어갔는지 5개만 확인
print(final_df %>% select(subject_id, site, everything()) %>% head(5))

# 저장
write_csv(final_df, "NDA3.csv")









##### 진단변수 뽑아내서 표로 정리하기 #####
library(tidyverse)
library(openxlsx)

# 1. 데이터 불러오기
df <- read_csv("NDA3.csv", col_types = cols(.default = "c"), show_col_types = FALSE)

# Recruited == 1 필터링
df_clean <- df %>%
  filter(recruited == "1") %>%
  mutate(cohort = str_trim(cohort))

# ---------------------------------------------------------
# [중요] 원하시는 순서대로 변수 목록 정의
# ---------------------------------------------------------
target_vars <- c(
  "chrscid_a25",  # Current major depressive episode
  "chrscid_a51",  # Past major depressive episode
  "chrscid_a70",  # Current manic episode
  "chrscid_a91",  # Current hypomanic episode
  "chrscid_a108", # Past manic episode
  "chrscid_a129", # Past hypomanic episode
  "chrscid_a138", # Cyclothymic disorder
  "chrscid_a153", # Current persistent depressive disorder
  "chrscid_a170", # Past persistent depressive disorder
  "chrscid_a192"  # Premenstrual Dysphoric Disorder
)

# 2. 엑셀 워크북 생성
wb <- createWorkbook()
sheet_name <- "Analysis_Result"
addWorksheet(wb, sheet_name)

# 스타일 설정
title_style <- createStyle(fontSize = 14, textDecoration = "bold", fontColour = "blue")
header_style <- createStyle(textDecoration = "bold", border = "Bottom")
current_row <- 1


# 3. 분석 및 쓰기 함수 (순서 고정 로직 추가됨)
write_analysis_block <- function(data, title_text, wb, sheet, start_row) {
  
  # (1) 제목 작성
  writeData(wb, sheet, title_text, startRow = start_row, startCol = 1)
  addStyle(wb, sheet, title_style, rows = start_row, cols = 1)
  
  current_row <- start_row + 2
  
  if(nrow(data) == 0) {
    writeData(wb, sheet, "데이터 없음", startRow = current_row)
    return(current_row + 2)
  }
  
  # (2) Cohort 인원 수 작성
  cohort_counts <- data %>% count(cohort, name = "Count")
  writeData(wb, sheet, "1. Cohort Counts", startRow = current_row)
  addStyle(wb, sheet, createStyle(textDecoration = "bold"), rows = current_row, cols = 1)
  writeData(wb, sheet, cohort_counts, startRow = current_row + 1, headerStyle = header_style)
  
  current_row <- current_row + nrow(cohort_counts) + 4 
  
  # (3) 변수별 빈도 분석 [순서 고정 수정됨]
  summary_table <- data %>%
    select(cohort, any_of(target_vars)) %>%
    pivot_longer(cols = -cohort, names_to = "Variable", values_to = "Response") %>%
    
    # [핵심 수정] Variable을 Factor로 변환하여 순서 강제 고정
    mutate(Variable = factor(Variable, levels = target_vars)) %>%
    
    count(cohort, Variable, Response) %>%
    pivot_wider(names_from = cohort, values_from = n, values_fill = 0) %>%
    
    # Factor 순서대로 정렬 (Variable이 1순위, Response 값이 2순위)
    arrange(Variable, Response)
  
  writeData(wb, sheet, "2. Variable Frequencies (Ordered)", startRow = current_row)
  addStyle(wb, sheet, createStyle(textDecoration = "bold"), rows = current_row, cols = 1)
  writeData(wb, sheet, summary_table, startRow = current_row + 1, headerStyle = header_style)
  
  return(current_row + nrow(summary_table) + 5) 
}


# 4. 실행
# (1) 전체
current_row <- write_analysis_block(df_clean, "=== [1] Total Combined Data ===", wb, sheet_name, current_row)

# (2) Prescient
df_prescient <- df_clean %>% filter(str_detect(tolower(site), "prescient"))
current_row <- write_analysis_block(df_prescient, "=== [2] Site: Prescient ===", wb, sheet_name, current_row)

# (3) Pronet
df_pronet <- df_clean %>% filter(str_detect(tolower(site), "pronet"))
current_row <- write_analysis_block(df_pronet, "=== [3] Site: ProNET ===", wb, sheet_name, current_row)


# 5. 저장
saveWorkbook(wb, "Analysis_Result_Ordered.xlsx", overwrite = TRUE)
cat("✅ 저장 완료: Analysis_Result_Ordered.xlsx (변수 순서 적용됨)\n")








##### SCID로직 확인해서 각 진단별 숫자 확인하기 ######
library(tidyverse)
library(openxlsx)

# 1. 데이터 불러오기
df <- read_csv("NDA3.csv", col_types = cols(.default = "c"), show_col_types = FALSE)

# 공백 제거 및 정리
df_clean <- df %>%
  filter(recruited == "1") %>%
  mutate(cohort = str_trim(cohort)) %>%
  mutate(across(starts_with("chrscid"), ~ str_trim(.)))

# ---------------------------------------------------------
# 2. 진단 로직 (TRUE/FALSE 판별)
# ---------------------------------------------------------
df_step1 <- df_clean %>%
  mutate(
    # Raw Check (%in% "3")
    is_a25_3  = chrscid_a25 %in% "3",
    is_a51_3  = chrscid_a51 %in% "3",
    
    raw_bp1_curr  = chrscid_a70 %in% "3",
    raw_bp2_curr  = chrscid_a91 %in% "3",
    raw_bp1_past  = chrscid_a108 %in% "3",
    raw_bp2_past  = chrscid_a129 %in% "3",
    raw_cyclo     = chrscid_a138 %in% "3",
    raw_pdd_curr  = chrscid_a153 %in% "3",
    raw_pdd_past  = chrscid_a170 %in% "3",
    raw_pmdd      = chrscid_a192 %in% "3"
  ) %>%
  mutate(
    # 위계 적용 전 임시 변수
    L2_Bipolar_I_Temp  = raw_bp1_curr | raw_bp1_past,
    L2_Bipolar_II_Temp = raw_bp2_curr | raw_bp2_past
  )

# ---------------------------------------------------------
# 3. 위계(Hierarchy) 적용
#    Bipolar I/II가 있으면 MDD는 FALSE 처리
# ---------------------------------------------------------
df_hierarchical <- df_step1 %>%
  mutate(
    Has_Bipolar_Any = L2_Bipolar_I_Temp | L2_Bipolar_II_Temp,
    
    # MDD 덮어쓰기 (Override)
    is_a25_3 = if_else(Has_Bipolar_Any, FALSE, is_a25_3),
    is_a51_3 = if_else(Has_Bipolar_Any, FALSE, is_a51_3)
  ) %>%
  mutate(
    # Level 1 (MDD 재계산됨)
    L1_MDD_Current_and_Past = is_a25_3 & is_a51_3,
    L1_MDD_Current_Only     = is_a25_3 & !is_a51_3,
    L1_MDD_Past_Only        = !is_a25_3 & is_a51_3,
    
    L1_Bipolar_I       = raw_bp1_curr,
    L1_Bipolar_II      = raw_bp2_curr,
    L1_Past_Bipolar_I  = raw_bp1_past,
    L1_Past_Bipolar_II = raw_bp2_past,
    L1_Cyclothymic     = raw_cyclo,
    L1_Current_PDD     = raw_pdd_curr,
    L1_Past_PDD        = raw_pdd_past,
    L1_PMDD            = raw_pmdd,
    
    # Level 2 (MDD 재계산됨)
    L2_MDD        = is_a25_3 | is_a51_3,
    L2_Bipolar_I  = raw_bp1_curr | raw_bp1_past,
    L2_Bipolar_II = raw_bp2_curr | raw_bp2_past,
    L2_Cyclothymic= raw_cyclo,
    L2_PDD        = raw_pdd_curr | raw_pdd_past,
    L2_PMDD       = raw_pmdd
  )


# ---------------------------------------------------------
# 4. 상호 배타적 분류 함수 (ID 수정됨: subject_id)
# ---------------------------------------------------------
classify_exclusive <- function(data, var_list) {
  
  # 1. 개수 세기
  data_classified <- data %>%
    mutate(
      Disorder_Count = rowSums(select(., all_of(var_list))),
      
      Exclusive_Category = case_when(
        Disorder_Count == 0 ~ "Without Affective Disorder",
        Disorder_Count > 1  ~ "Comorbidity (Multiple Disorders)",
        Disorder_Count == 1 ~ "Pure"
      )
    )
  
  # 2. Pure인 경우 병명 찾기 (여기서 ID 이름 수정함!)
  temp_long <- data_classified %>%
    filter(Exclusive_Category == "Pure") %>%
    select(subject_id, all_of(var_list)) %>%   # <--- [수정] subject_id로 변경
    pivot_longer(cols = all_of(var_list), names_to = "Diagnosis", values_to = "Has_It") %>%
    filter(Has_It == TRUE) %>%
    select(subject_id, Diagnosis)              # <--- [수정] subject_id로 변경
  
  # 병합
  data_final <- data_classified %>%
    left_join(temp_long, by = "subject_id") %>% # <--- [수정] subject_id로 변경
    mutate(
      Final_Label = case_when(
        Exclusive_Category == "Comorbidity (Multiple Disorders)" ~ "Comorbidity",
        Exclusive_Category == "Without Affective Disorder" ~ "Without Affective Disorder",
        TRUE ~ Diagnosis
      )
    )
  
  return(data_final)
}

# ---------------------------------------------------------
# 5. 엑셀 저장 함수
# ---------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "Level 1 (Hierarchy)")
addWorksheet(wb, "Level 2 (Hierarchy)")

style_title <- createStyle(fontSize = 14, textDecoration = "bold", fontColour = "blue")
style_header <- createStyle(textDecoration = "bold", border = "Bottom")
style_total <- createStyle(textDecoration = "bold", bgFill = "#FFFF00")
style_check <- createStyle(textDecoration = "bold", fontColour = "red")

# 변수 리스트
vars_L1 <- c("L1_MDD_Current_and_Past", "L1_MDD_Current_Only", "L1_MDD_Past_Only",
             "L1_Bipolar_I", "L1_Past_Bipolar_I", "L1_Bipolar_II", "L1_Past_Bipolar_II",
             "L1_Cyclothymic", "L1_Current_PDD", "L1_Past_PDD", "L1_PMDD")

vars_L2 <- c("L2_MDD", "L2_Bipolar_I", "L2_Bipolar_II", 
             "L2_Cyclothymic", "L2_PDD", "L2_PMDD")


write_exclusive_section <- function(wb, sheet, data, title, var_list, start_row) {
  
  classified_data <- classify_exclusive(data, var_list)
  
  # 제목
  writeData(wb, sheet, title, startRow = start_row, startCol = 1)
  addStyle(wb, sheet, style_title, rows = start_row, cols = 1)
  current_row <- start_row + 2
  
  # Total N
  total_n <- classified_data %>% count(cohort) %>%
    pivot_wider(names_from = cohort, values_from = n, values_fill = 0) %>%
    mutate(Category = "Total N") %>% select(Category, everything())
  writeData(wb, sheet, total_n, startRow = current_row, headerStyle = style_header)
  addStyle(wb, sheet, style_total, rows = current_row + 1, cols = 1:ncol(total_n))
  current_row <- current_row + 3
  
  # Counts
  counts_table <- classified_data %>%
    count(cohort, Final_Label) %>%
    pivot_wider(names_from = cohort, values_from = n, values_fill = 0)
  
  if(!"CHR" %in% names(counts_table)) counts_table$CHR <- 0
  if(!"HC" %in% names(counts_table)) counts_table$HC <- 0
  
  # 정렬
  order_levels <- c(var_list, "Comorbidity", "Without Affective Disorder")
  counts_table <- counts_table %>%
    mutate(Final_Label = factor(Final_Label, levels = order_levels)) %>%
    arrange(Final_Label) %>%
    rename(Category = Final_Label) %>%
    mutate(Category = str_remove(Category, "^L1_|^L2_"))
  
  writeData(wb, sheet, counts_table, startRow = current_row, headerStyle = style_header)
  
  # Sum Check
  current_row <- current_row + nrow(counts_table) + 1
  sum_check <- counts_table %>%
    summarise(Category = "Sum (Check)", across(where(is.numeric), sum))
  writeData(wb, sheet, sum_check, startRow = current_row, headerStyle = style_header)
  addStyle(wb, sheet, style_check, rows = current_row + 1, cols = 1:ncol(sum_check))
  
  return(current_row + 5)
}


# --- 실행 ---
# Level 1
r <- 1
r <- write_exclusive_section(wb, "Level 1 (Hierarchy)", df_hierarchical, "=== [Total] ===", vars_L1, r)
df_pre <- df_hierarchical %>% filter(str_detect(tolower(site), "prescient"))
r <- write_exclusive_section(wb, "Level 1 (Hierarchy)", df_pre, "=== [Prescient] ===", vars_L1, r)
df_pro <- df_hierarchical %>% filter(str_detect(tolower(site), "pronet"))
r <- write_exclusive_section(wb, "Level 1 (Hierarchy)", df_pro, "=== [Pronet] ===", vars_L1, r)

# Level 2
r <- 1
r <- write_exclusive_section(wb, "Level 2 (Hierarchy)", df_hierarchical, "=== [Total] ===", vars_L2, r)
r <- write_exclusive_section(wb, "Level 2 (Hierarchy)", df_pre, "=== [Prescient] ===", vars_L2, r)
r <- write_exclusive_section(wb, "Level 2 (Hierarchy)", df_pro, "=== [Pronet] ===", vars_L2, r)

# 저장
saveWorkbook(wb, "Analysis_Diagnosis_Hierarchy_Fixed.xlsx", overwrite = TRUE)
cat("✅ 에러 수정 완료 (subject_id 적용). 파일 저장됨.\n")








##### 각 장애 변수로 등록하기 #####
library(tidyverse)
library(openxlsx)

# ---------------------------------------------------------
# 1. 데이터 불러오기 및 전처리
# ---------------------------------------------------------
df <- read_csv("NDA3.csv", col_types = cols(.default = "c"), show_col_types = FALSE)

df_clean <- df %>%
  filter(recruited == "1") %>%
  mutate(cohort = str_trim(cohort)) %>%
  mutate(across(starts_with("chrscid"), ~ str_trim(.)))

# ---------------------------------------------------------
# 2~3. 진단 로직 및 위계 적용 (이전과 동일)
# ---------------------------------------------------------
df_hierarchical <- df_clean %>%
  mutate(
    is_a25_3  = chrscid_a25 %in% "3",
    is_a51_3  = chrscid_a51 %in% "3",
    raw_bp1_curr  = chrscid_a70 %in% "3",
    raw_bp2_curr  = chrscid_a91 %in% "3",
    raw_bp1_past  = chrscid_a108 %in% "3",
    raw_bp2_past  = chrscid_a129 %in% "3",
    raw_cyclo     = chrscid_a138 %in% "3",
    raw_pdd_curr  = chrscid_a153 %in% "3",
    raw_pdd_past  = chrscid_a170 %in% "3",
    raw_pmdd      = chrscid_a192 %in% "3"
  ) %>%
  mutate(
    L2_Bipolar_I_Temp  = raw_bp1_curr | raw_bp1_past,
    L2_Bipolar_II_Temp = raw_bp2_curr | raw_bp2_past
  ) %>%
  mutate(
    Has_Bipolar_Any = L2_Bipolar_I_Temp | L2_Bipolar_II_Temp,
    is_a25_3 = if_else(Has_Bipolar_Any, FALSE, is_a25_3),
    is_a51_3 = if_else(Has_Bipolar_Any, FALSE, is_a51_3)
  ) %>%
  mutate(
    # Level 1 (Detailed)
    L1_MDD_Current_and_Past = is_a25_3 & is_a51_3,
    L1_MDD_Current_Only     = is_a25_3 & !is_a51_3,
    L1_MDD_Past_Only        = !is_a25_3 & is_a51_3,
    L1_Bipolar_I_Current    = raw_bp1_curr,
    L1_Bipolar_I_Past       = raw_bp1_past,
    L1_Bipolar_II_Current   = raw_bp2_curr,
    L1_Bipolar_II_Past      = raw_bp2_past,
    L1_Cyclothymic          = raw_cyclo,
    L1_PDD_Current          = raw_pdd_curr,
    L1_PDD_Past             = raw_pdd_past,
    L1_PMDD                 = raw_pmdd,
    
    # Level 2 (Broad)
    L2_MDD          = is_a25_3 | is_a51_3,
    L2_Bipolar_I    = raw_bp1_curr | raw_bp1_past,
    L2_Bipolar_II   = raw_bp2_curr | raw_bp2_past,
    L2_Cyclothymic  = raw_cyclo,
    L2_PDD          = raw_pdd_curr | raw_pdd_past,
    L2_PMDD         = raw_pmdd
  )

# ---------------------------------------------------------
# 4. 분류 함수
# ---------------------------------------------------------
classify_exclusive_labels <- function(data, var_list) {
  data_classified <- data %>%
    mutate(
      Disorder_Count = rowSums(select(., all_of(var_list))),
      Exclusive_Category = case_when(
        Disorder_Count == 0 ~ "Without Affective Disorder",
        Disorder_Count > 1  ~ "Comorbidity",
        Disorder_Count == 1 ~ "Pure"
      )
    )
  
  temp_long <- data_classified %>%
    filter(Exclusive_Category == "Pure") %>%
    select(subject_id, all_of(var_list)) %>%
    pivot_longer(cols = all_of(var_list), names_to = "Diagnosis", values_to = "Has_It") %>%
    filter(Has_It == TRUE) %>%
    select(subject_id, Diagnosis)
  
  data_final <- data_classified %>%
    left_join(temp_long, by = "subject_id") %>%
    mutate(
      Determined_Label = case_when(
        Exclusive_Category == "Comorbidity" ~ "Comorbidity",
        Exclusive_Category == "Without Affective Disorder" ~ "Without Affective Disorder",
        TRUE ~ Diagnosis
      )
    ) %>%
    select(subject_id, Determined_Label)
  
  return(data_final)
}

# ---------------------------------------------------------
# 5. Labeling (Diagnosis 생성 준비)
# ---------------------------------------------------------
vars_L2 <- c("L2_MDD", "L2_Bipolar_I", "L2_Bipolar_II", 
             "L2_Cyclothymic", "L2_PDD", "L2_PMDD")
df_label1 <- classify_exclusive_labels(df_hierarchical, vars_L2) %>%
  rename(Label_Diag1 = Determined_Label)

vars_L1 <- c("L1_MDD_Current_and_Past", "L1_MDD_Current_Only", "L1_MDD_Past_Only",
             "L1_Bipolar_I_Current", "L1_Bipolar_I_Past", 
             "L1_Bipolar_II_Current", "L1_Bipolar_II_Past",
             "L1_Cyclothymic", "L1_PDD_Current", "L1_PDD_Past", "L1_PMDD")
df_label2 <- classify_exclusive_labels(df_hierarchical, vars_L1) %>%
  rename(Label_Diag2 = Determined_Label)

# ---------------------------------------------------------
# 6. 최종 변수 생성 (Diagnosis 1 ~ 5)
# ---------------------------------------------------------
df_final <- df_clean %>%
  left_join(df_label1, by = "subject_id") %>%
  left_join(df_label2, by = "subject_id") %>%
  mutate(
    # =========================================================
    # Diagnosis 1: HC는 무조건 2 (Clean/Dirty 구분 안 함)
    # =========================================================
    Diagnosis1 = case_when(
      cohort == "HC" ~ 2, 
      Label_Diag1 == "Without Affective Disorder" ~ 1, 
      !is.na(Label_Diag1) ~ 0, # Affective Disorder
      TRUE ~ NA_real_
    ),
    
    # =========================================================
    # Diagnosis 2: 세부 진단 (Past/Current), HC는 무조건 2
    # =========================================================
    Diagnosis2 = case_when(
      cohort == "HC" ~ 2,
      Label_Diag2 == "Without Affective Disorder" ~ 1,
      Label_Diag2 == "L1_MDD_Current_and_Past" ~ 10,
      Label_Diag2 == "L1_MDD_Current_Only"     ~ 11,
      Label_Diag2 == "L1_MDD_Past_Only"        ~ 12,
      Label_Diag2 == "L1_Bipolar_I_Current"    ~ 20,
      Label_Diag2 == "L1_Bipolar_I_Past"       ~ 21,
      Label_Diag2 == "L1_Bipolar_II_Current"   ~ 30,
      Label_Diag2 == "L1_Bipolar_II_Past"      ~ 31,
      Label_Diag2 == "L1_Cyclothymic"          ~ 40,
      Label_Diag2 == "L1_PDD_Current"          ~ 50,
      Label_Diag2 == "L1_PDD_Past"             ~ 51,
      Label_Diag2 == "L1_PMDD"                 ~ 60,
      Label_Diag2 == "Comorbidity"             ~ 88,
      TRUE ~ NA_real_
    ),
    
    # =========================================================
    # Diagnosis 3: Diag 1과 같으나, 환자 중 'MDD Past Only' 제외
    # =========================================================
    Diagnosis3 = case_when(
      cohort == "HC" ~ 2,
      Label_Diag2 == "L1_MDD_Past_Only" ~ NA_real_, # Exclude
      Label_Diag2 == "Without Affective Disorder" ~ 1,
      !is.na(Label_Diag2) ~ 0,
      TRUE ~ NA_real_
    ),
    
    # =========================================================
    # Diagnosis 4: Diag 1과 같으나, '질환 있는 HC'는 NA 처리
    # (Clean HC만 2, Dirty HC는 NA)
    # =========================================================
    Diagnosis4 = case_when(
      # HC 조건: 정동장애가 없어야만 2, 있으면 NA
      cohort == "HC" & Label_Diag1 == "Without Affective Disorder" ~ 2,
      cohort == "HC" ~ NA_real_, 
      
      # 환자 조건 (Diag 1과 동일)
      Label_Diag1 == "Without Affective Disorder" ~ 1,
      !is.na(Label_Diag1) ~ 0,
      TRUE ~ NA_real_
    ),
    
    # =========================================================
    # Diagnosis 5: Diag 3와 같으나, '질환 있는 HC'는 NA 처리
    # (Clean HC만 2, Dirty HC는 NA) + (환자 중 MDD Past Only는 NA)
    # =========================================================
    Diagnosis5 = case_when(
      # HC 조건: 정동장애가 없어야만 2, 있으면 NA
      cohort == "HC" & Label_Diag1 == "Without Affective Disorder" ~ 2,
      cohort == "HC" ~ NA_real_,
      
      # 환자 조건 (Diag 3와 동일)
      Label_Diag2 == "L1_MDD_Past_Only" ~ NA_real_, # Exclude
      Label_Diag2 == "Without Affective Disorder" ~ 1,
      !is.na(Label_Diag2) ~ 0,
      TRUE ~ NA_real_
    )
  )

# ---------------------------------------------------------
# 7. 파일 저장
# ---------------------------------------------------------
write_csv(df_final, "NDA3_with_Diagnosis_Final.csv")

cat("\n✅ 파일 저장 완료: NDA3_with_Diagnosis_Final.csv\n")
cat("Diagnosis 4, 5 생성됨: 질환이 확인된 HC는 빈칸(NA) 처리되었습니다.\n")




##### 빈도 확인 #####
library(tidyverse)

# 1. 최종 파일 불러오기
df_final <- read_csv("NDA3_with_Diagnosis_Final.csv", show_col_types = FALSE)

# ---------------------------------------------------------
# 2. 단순 빈도 분석 (Frequency Analysis)
# ---------------------------------------------------------
diag_vars <- c("Diagnosis1", "Diagnosis2", "Diagnosis3", "Diagnosis4", "Diagnosis5")

cat("\n🔹 [Part 1] Simple Frequency Counts (Check NAs)\n")
for (var in diag_vars) {
  cat("\n>> Variable:", var, "\n")
  print(table(df_final[[var]], useNA = "always")) # NA(제외된 수)가 얼마나 되는지 확인
}

# ---------------------------------------------------------
# 3. 분류 로직 검증 (Cross-tabulation Checks)
# ---------------------------------------------------------
cat("\n🔹 [Part 2] Classification Logic Verification\n")

# [Check A] Diagnosis 3 검증: "MDD Past Only (12)"가 NA로 잘 빠졌는지?
# Diagnosis 2(세부) vs Diagnosis 3(필터링)
cat("\n=== [Check A] MDD Past Only Exclusion (Diag 2 vs 3) ===\n")
print(table(Diag2_Detail = df_final$Diagnosis2, Diag3_Excluded = df_final$Diagnosis3, useNA = "ifany"))
# 기대 결과: Diag2의 '12' 행은 Diag3 열에서 모두 <NA>에 카운트되어야 함.

# [Check B] Diagnosis 4 검증: "유병 HC"가 NA로 잘 빠졌는지?
# Diagnosis 1(기본) vs Diagnosis 4(Strict HC)
cat("\n=== [Check B] Dirty HC Exclusion (Diag 1 vs 4) ===\n")
print(table(Diag1_Broad = df_final$Diagnosis1, Diag4_Strict = df_final$Diagnosis4, useNA = "ifany"))
# 기대 결과: Diag1의 '2(HC)' 중 일부가 Diag4에서 <NA>로 이동했는지 확인. (이동했다면 그들이 Dirty HC)

# [Check C] Diagnosis 5 검증: A와 B가 모두 적용되었는지?
cat("\n=== [Check C] Combined Exclusion (Diag 5 Check) ===\n")
# HC 중 제외된 수 + 환자 중 MDD Past로 제외된 수 확인
print(table(Diag2_Detail = df_final$Diagnosis2, Diag5_Strict = df_final$Diagnosis5, useNA = "ifany"))






##### 관심 변수 데이터 전처리 (SIPS랑 CAARMS계산이 안됨)######
library(tidyverse)

df <- read_csv("NDA3_with_Diagnosis_Final.csv", show_col_types = FALSE)

df_calculated <- df %>%
  mutate(
    # 1. 숫자 변환 및 결측치 0 처리 (계산을 위해 NA를 0으로 둠)
    # 필요시 NA를 0으로 바꾸지 않고 na.rm=TRUE만 쓸 수도 있습니다.
    across(starts_with("chrpsychs_scr_"), ~ as.numeric(.)),
    across(starts_with("hcpsychs_fu_"), ~ as.numeric(.)),
    across(starts_with("chrpsychs_fu_"), ~ as.numeric(.))
  ) %>%
  mutate(
    # 2. 통합 변수 생성 (Cohort 구분)
    # 빈도(d1)
    v_1d1 = if_else(cohort == "HC", hcpsychs_fu_1d1, chrpsychs_fu_1d1),
    v_2d1 = if_else(cohort == "HC", hcpsychs_fu_2d1, chrpsychs_fu_2d1),
    v_3d1 = if_else(cohort == "HC", hcpsychs_fu_3d1, chrpsychs_fu_3d1),
    v_4d1 = if_else(cohort == "HC", hcpsychs_fu_4d1, chrpsychs_fu_4d1),
    v_5d1 = if_else(cohort == "HC", hcpsychs_fu_5d1, chrpsychs_fu_5d1),
    v_6d1 = if_else(cohort == "HC", hcpsychs_fu_6d1, chrpsychs_fu_6d1),
    v_7d1 = if_else(cohort == "HC", hcpsychs_fu_7d1, chrpsychs_fu_7d1),
    v_8d1 = if_else(cohort == "HC", hcpsychs_fu_8d1, chrpsychs_fu_8d1),
    v_9d1 = if_else(cohort == "HC", hcpsychs_fu_9d1, chrpsychs_fu_9d1),
    v_10d1 = if_else(cohort == "HC", hcpsychs_fu_10d1, chrpsychs_fu_10d1),
    v_11d1 = if_else(cohort == "HC", hcpsychs_fu_11d1, chrpsychs_fu_11d1),
    v_12d1 = if_else(cohort == "HC", hcpsychs_fu_12d1, chrpsychs_fu_12d1),
    v_13d1 = if_else(cohort == "HC", hcpsychs_fu_13d1, chrpsychs_fu_13d1),
    v_14d1 = if_else(cohort == "HC", hcpsychs_fu_14d1, chrpsychs_fu_14d1),
    v_15d1 = if_else(cohort == "HC", hcpsychs_fu_15d1, chrpsychs_fu_15d1),
    
    # 심각도(d2)
    v_1d2 = if_else(cohort == "HC", hcpsychs_fu_1d2, chrpsychs_fu_1d2),
    v_2d2 = if_else(cohort == "HC", hcpsychs_fu_2d2, chrpsychs_fu_2d2),
    v_3d2 = if_else(cohort == "HC", hcpsychs_fu_3d2, chrpsychs_fu_3d2),
    v_4d2 = if_else(cohort == "HC", hcpsychs_fu_4d2, chrpsychs_fu_4d2),
    v_5d2 = if_else(cohort == "HC", hcpsychs_fu_5d2, chrpsychs_fu_5d2),
    v_6d2 = if_else(cohort == "HC", hcpsychs_fu_6d2, chrpsychs_fu_6d2),
    v_7d2 = if_else(cohort == "HC", hcpsychs_fu_7d2, chrpsychs_fu_7d2),
    v_8d2 = if_else(cohort == "HC", hcpsychs_fu_8d2, chrpsychs_fu_8d2),
    v_9d2 = if_else(cohort == "HC", hcpsychs_fu_9d2, chrpsychs_fu_9d2),
    v_10d2 = if_else(cohort == "HC", hcpsychs_fu_10d2, chrpsychs_fu_10d2),
    v_11d2 = if_else(cohort == "HC", hcpsychs_fu_11d2, chrpsychs_fu_11d2),
    v_12d2 = if_else(cohort == "HC", hcpsychs_fu_12d2, chrpsychs_fu_12d2),
    v_13d2 = if_else(cohort == "HC", hcpsychs_fu_13d2, chrpsychs_fu_13d2),
    v_14d2 = if_else(cohort == "HC", hcpsychs_fu_14d2, chrpsychs_fu_14d2),
    v_15d2 = if_else(cohort == "HC", hcpsychs_fu_15d2, chrpsychs_fu_15d2)
  ) %>%
  mutate(
    # 3. 중간 계산 (Sub-scores)
    # SIPS Groups
    sips_p1 = pmax(v_1d1, v_3d1, v_4d1, v_5d1, v_6d1, na.rm = TRUE),
    sips_p2 = v_2d1,
    sips_p3 = pmax(v_7d1, v_8d1, na.rm = TRUE),
    sips_p4 = pmax(v_9d1, v_10d1, v_11d1, v_12d1, v_13d1, v_14d1, na.rm = TRUE),
    sips_p5 = v_15d1,
    
    # CAARMS Products
    cp_1 = v_1d1*v_1d2, cp_2 = v_2d1*v_2d2, cp_3 = v_3d1*v_3d2,
    cp_4 = v_4d1*v_4d2, cp_5 = v_5d1*v_5d2, cp_6 = v_6d1*v_6d2,
    cp_7 = v_7d1*v_7d2, cp_8 = v_8d1*v_8d2, cp_9 = v_9d1*v_9d2,
    cp_10= v_10d1*v_10d2, cp_11= v_11d1*v_11d2, cp_12= v_12d1*v_12d2,
    cp_13= v_13d1*v_13d2, cp_14= v_14d1*v_14d2, cp_15= v_15d1*v_15d2
  ) %>%
  mutate(
    # 4. 최종 총점 계산 (단순 덧셈 사용 - 에러 방지)
    
    # PSYCHS Total
    psychs_pos_total = rowSums(cbind(v_1d1, v_2d1, v_3d1, v_4d1, v_5d1, v_6d1, v_7d1, 
                                     v_8d1, v_9d1, v_10d1, v_11d1, v_12d1, v_13d1, v_14d1, v_15d1), 
                               na.rm = TRUE),
    
    # SIPS Total (select 안 쓰고 cbind 사용)
    sips_pos_total = rowSums(cbind(sips_p1, sips_p2, sips_p3, sips_p4, sips_p5), na.rm = TRUE),
    
    # CAARMS Total
    # 먼저 그룹핑(Max)
    caarms_p1 = cp_1,
    caarms_p2 = pmax(cp_2, cp_3, cp_4, cp_5, cp_6, cp_7, cp_8, na.rm = TRUE),
    caarms_p3 = pmax(cp_9, cp_10, cp_11, cp_12, cp_13, cp_14, na.rm = TRUE),
    caarms_p4 = cp_15,
    # 총합
    caarms_pos_total = rowSums(cbind(caarms_p1, caarms_p2, caarms_p3, caarms_p4), na.rm = TRUE)
  ) %>%
  select(subject_id, cohort, psychs_pos_total, sips_pos_total, caarms_pos_total, everything(), 
         -starts_with("v_"), -starts_with("cp_"), -starts_with("sips_p"), -starts_with("caarms_p"))

# 결과 확인
print(head(df_calculated %>% select(subject_id, psychs_pos_total, sips_pos_total, caarms_pos_total)))
write_csv(df_calculated, "NDA3_with_Diagnosis_Final.csv")





##### 변수 병합 #####
library(tidyverse)

# 1. 기존 작업하던 파일 불러오기
df_main <- read_csv("NDA3_with_Diagnosis_Final.csv", show_col_types = FALSE)

# 2. 계산된 점수 파일 불러오기 (psychs_scores.csv)
# 파일명이 정확한지 확인해주세요.
df_scores <- read_csv("psychs_scores.csv", show_col_types = FALSE)

# 3. 점수 파일에서 필요한 변수만 선택 (ID와 점수 변수들)
# 변수명이 맞는지 확인해보세요 (보통 total score 변수명이 psychs_pos_tot 등으로 되어있습니다)
df_scores_clean <- df_scores %>%
  select(subject_id, 
         psychs_pos_total, 
         sips_pos_total, 
         caarms_pos_total) %>% 
  # 중복 ID 제거 (혹시 방문 시점별로 여러 줄이 있다면 baseline만 남겨야 함)
  distinct(subject_id, .keep_all = TRUE)

# 4. 병합 (Left Join)
# df_main에 df_scores를 붙입니다.
df_final <- df_main %>%
  left_join(df_scores_clean, by = "subject_id")

# 5. 확인
print(df_final %>% select(subject_id, cohort, psychs_pos_total, sips_pos_total) %>% head())

# 6. 저장
write_csv(df_final, "NDA3_with_Diagnosis_Final.csv")
cat("✅ 이미 계산된 점수 파일을 성공적으로 병합했습니다.\n")










##### 관심변수 그룹간 차이 보기 #####
# --- 1. 패키지 불러오기 ---
library(tidyverse)
library(car)        # Anova
library(emmeans)    # 사후분석
library(effectsize) # Effect size

# --- 2. 데이터 로드 ---
df <- read_csv("NDA3_with_Diagnosis_Final.csv", show_col_types = FALSE)

# -------------------------------------------------------------------------
# 3. [중요] 데이터 전처리 (변수 확인 및 변환)
# -------------------------------------------------------------------------

# (1) Gender 변수 확인 및 변환 (가장 안전한 방법)
# 먼저 데이터에 어떤 값이 있는지 확인합니다.
cat("\n[Check] Raw Gender Values:\n")
print(table(df$gender, useNA = "always"))

analysis_df <- df %>%
  mutate(
    
    # 1=Male, 2=Female로 팩터화 (매칭 안되면 NA 처리됨)
    df$gender <- as.factor(df$gender),
    gender_factor = df$gender,
    
    # 나이, 교육연수 숫자 변환
    age_at_consent = as.numeric(age_at_consent),
    chrdemo_education = as.numeric(chrdemo_education),
    
    # 임상 변수 숫자 변환
    psychs_pos_total = as.numeric(psychs_pos_total),
    sips_pos_total   = as.numeric(sips_pos_total),
    caarms_pos_total = as.numeric(caarms_pos_total),
    
    NSI_PR_total = as.numeric(NSI_PR_total),
    NSI_PR_MAP   = as.numeric(NSI_PR_MAP),
    NSI_PR_EXP   = as.numeric(NSI_PR_EXP),
    
    GF_social_current = as.numeric(GF_social_current),
    GF_role_current   = as.numeric(GF_role_current),
    SOFAS_current     = as.numeric(SOFAS_current)
  )

# 변환 후 Gender 확인 (NA가 너무 많으면 원본 데이터 확인 필요)
cat("\n[Check] Converted Gender Factor:\n")
print(table(analysis_df$gender_factor, useNA = "always"))


# --- 4. 분석 함수 (에러 방지 로직 추가) ---
run_analysis_loop <- function(data, dep_vars, group_var, cov_age, cov_sex) {
  
  res_df <- data.frame()
  
  for (dv in dep_vars) {
    
    # [Step 1] 결측치 제거한 임시 데이터셋 생성
    # 해당 변수(dv), 그룹, 공변량에 NA가 없는 데이터만 남김
    temp_df <- data %>%
      filter(!is.na(.data[[dv]]), !is.na(.data[[group_var]]), !is.na(.data[[cov_age]]))
    
    # [Step 2] 그룹 레벨 체크 (그룹이 1개만 남으면 분석 불가)
    n_groups <- n_distinct(temp_df[[group_var]])
    
    if (n_groups < 2) {
      cat("   [Skip]", dv, ": Only 1 group remaining (N =", nrow(temp_df), ")\n")
      next
    }
    
    # [Step 3] 성별(Covariate) 레벨 체크 (성별이 1개만 있으면 공변량에서 제외)
    # 예: 데이터에 남성만 남았는데 성별을 통제하려고 하면 에러 발생
    n_sex <- n_distinct(temp_df[[cov_sex]])
    
    # 수식 동적 생성
    if (n_sex >= 2) {
      # 성별이 2개 이상(남/여 모두 존재)이면 공변량에 포함
      f <- as.formula(paste(dv, "~", group_var, "+", cov_age, "+", cov_sex))
      used_covs <- "Age + Gender"
    } else {
      # 성별이 1개뿐이면 성별 제외 (Age만 통제)
      f <- as.formula(paste(dv, "~", group_var, "+", cov_age))
      used_covs <- "Age Only (Gender constant)"
    }
    
    tryCatch({
      # 모델링
      model <- aov(f, data = temp_df)
      
      # Type III Anova
      anova_res <- car::Anova(model, type = "III")
      p_val <- anova_res[group_var, "Pr(>F)"]
      
      # Effect Size
      eff_res <- effectsize::eta_squared(model, partial = TRUE, verbose = FALSE)
      eta_sq <- eff_res[eff_res$Parameter == group_var, "Eta2_partial"]
      
      # 결과 저장
      res_df <- rbind(res_df, data.frame(
        Variable = dv,
        Covariates = used_covs, # 어떤 공변량을 썼는지 기록
        P_Value = p_val,
        Partial_Eta_Sq = eta_sq
      ))
      
      # 사후분석 (P < 0.1 일 때)
      if (!is.na(p_val) && p_val < 0.1) {
        cat("\n   >> Post-hoc for", dv, "(p =", round(p_val, 4), ")\n")
        emm <- emmeans(model, as.formula(paste("~", group_var)))
        print(pairs(emm))
      }
      
    }, error = function(e) {
      cat("   [Error] Failed to analyze", dv, ":", e$message, "\n")
    })
  }
  return(res_df)
}

# --- 5. 전체 분석 루프 실행 ---
#diag_list <- c("Diagnosis1", "Diagnosis2", "Diagnosis3", "Diagnosis4", "Diagnosis5")
diag_list <- c("Diagnosis1")


vars_psychosis <- c("psychs_pos_total", "sips_pos_total", "caarms_pos_total")
vars_negative  <- c("NSI_PR_total", "NSI_PR_MAP", "NSI_PR_EXP")
vars_func      <- c("GF_social_current", "GF_role_current", "SOFAS_current")

for (diag_col in diag_list) {
  
  cat("\n\n################################################################\n")
  cat("###              Analyzing:", diag_col, "                 ###")
  cat("\n################################################################\n")
  
  # 해당 진단 변수가 있는 데이터만 필터링
  sub_df <- analysis_df %>%
    filter(!is.na(.data[[diag_col]])) %>%
    mutate(Group = as.factor(.data[[diag_col]]))
  
  cat("Total N:", nrow(sub_df), "\n")
  print(table(sub_df$Group))
  
  # -------------------------------------------------------
  # [Part A] Demographics
  # -------------------------------------------------------
  cat("\n--- [Demographics] ---\n")
  
  # 1. Gender (Chi-square)
  cat("\n1. Gender (Chi-square Test)\n")
  tbl_sex <- table(sub_df$Group, sub_df$gender_factor)
  print(tbl_sex)
  # 빈도수가 너무 적으면 시뮬레이션 p-value 사용하도록 옵션 추가
  tryCatch({
    print(chisq.test(tbl_sex))
  }, error = function(e) print("Chi-sq Error (Check cell counts)"))
  
  # 2. Age (ANOVA)
  # 나이는 run_analysis_loop를 쓰지 않고 직접 aov (공변량 X)
  cat("\n2. Age (One-way ANOVA)\n")
  tryCatch({
    model_age <- aov(age_at_consent ~ Group, data = sub_df)
    print(summary(model_age))
  }, error = function(e) cat("Age analysis error\n"))
  
  TukeyHSD(model_age)
  
  # 3. Education (ANCOVA)
  # 교육수준은 run_analysis_loop 활용 (Cov: Age + Sex)
  cat("\n3. Education (ANCOVA)\n")
  res_edu <- run_analysis_loop(sub_df, "chrdemo_education", "Group", "age_at_consent", "gender_factor")
  print(res_edu)
  
  # -------------------------------------------------------
  # [Part B] Clinical Symptoms (ANCOVA)
  # -------------------------------------------------------
  cat("\n--- [Clinical Symptoms] (ANCOVA) ---\n")
  
  # 1. Psychosis
  cat("\n>> Psychosis Scores...\n")
  res_psych <- run_analysis_loop(sub_df, vars_psychosis, "Group", "age_at_consent", "gender_factor")
  
  # 2. Negative
  cat("\n>> Negative Symptoms...\n")
  res_neg <- run_analysis_loop(sub_df, vars_negative, "Group", "age_at_consent", "gender_factor")
  
  # 3. Functioning
  cat("\n>> Functioning...\n")
  res_func <- run_analysis_loop(sub_df, vars_func, "Group", "age_at_consent", "gender_factor")
  
  # -------------------------------------------------------
  # [Part C] FDR Correction & Summary
  # -------------------------------------------------------
  print_fdr <- function(df, name) {
    if (nrow(df) > 0) {
      df$P_FDR <- p.adjust(df$P_Value, method = "fdr")
      df <- df %>% arrange(P_FDR)
      cat("\n[", name, "]\n")
      print(df)
    } else {
      cat("\n[", name, "] - No valid results.\n")
    }
  }
  
  cat("\n\n=== [FDR Results for", diag_col, "] ===\n")
  print_fdr(res_psych, "Psychosis Scores")
  print_fdr(res_neg, "Negative Symptoms")
  print_fdr(res_func, "Functioning")
}


