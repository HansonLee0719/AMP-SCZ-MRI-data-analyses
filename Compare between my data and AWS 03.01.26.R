# 필요한 라이브러리 로드
library(dplyr)

# 1. 파일 경로 설정 (역슬래시를 슬래시로 변경하거나 이중 역슬래시 사용)
path1 <- "C:/Users/Hanson Lee/Desktop/Postdoc/Z score analyses/nda3_baseline/data/interview/processed/clinical_with_timepoints.csv"
path2 <- "C:/Users/Hanson Lee/Desktop/NDA3/combined/AMPSCZ_Final_Master_Filtered.csv"

# 2. 데이터 불러오기
# (파일 확장자가 csv라고 가정합니다. 만약 다를 경우 read.table 등으로 수정 필요)
df1 <- read.csv(path1, stringsAsFactors = FALSE)
df2 <- read.csv(path2, stringsAsFactors = FALSE)

# 3. 데이터 1에서 필요한 컬럼만 선택하고 이름 변경 (비교를 용이하게 함)
df1_sub <- df1 %>%
  select(
    subject_id = src_subject_id,
    nsi_motivation = psychosis_chrnsipr_motivation_and_pleasure_dimension,
    nsi_expression = psychosis_chrnsipr_diminished_expression_dimension,
    psychs_pos_tot = psychosis_psychs_pos_tot,
    sips_pos_tot = psychosis_sips_pos_tot,
    caarms_pos_tot = psychosis_caarms_pos_tot,
    sofas_curr = functioning_chrsofas_currscore,
    gfs_soc = functioning_chrgfs_gf_social_scale
  )

# 4. 데이터 2에서 필요한 컬럼만 선택
df2_sub <- df2 %>%
  select(
    subject_id,
    nsi_motivation,
    nsi_expression,
    psychs_pos_tot,
    sips_pos_tot,
    caarms_pos_tot,
    sofas_curr,
    gfs_soc
  )

# 5. ID(subject_id)를 기준으로 두 데이터 병합 (Inner Join)
# 공통된 ID에 대해서만 비교를 수행합니다.
combined_df <- inner_join(df1_sub, df2_sub, by = "subject_id", suffix = c("_df1", "_df2"))

# 6. 각 컬럼별 일치 여부 확인 함수 정의
# NA 값의 경우에도 일치하는지(둘 다 NA인지) 확인하기 위해 near() 또는 identical() 논리 사용
check_diff <- function(col_name, data) {
  col1 <- paste0(col_name, "_df1")
  col2 <- paste0(col_name, "_df2")
  
  # 두 값이 다르거나, 하나만 NA인 경우를 찾아냄
  mismatches <- data %>%
    filter((get(col1) != get(col2)) | (is.na(get(col1)) != is.na(get(col2)))) %>%
    select(subject_id, !!sym(col1), !!sym(col2))
  
  return(mismatches)
}

# 비교할 컬럼 리스트
cols_to_compare <- c("nsi_motivation", "nsi_expression", "psychs_pos_tot", 
                     "sips_pos_tot", "caarms_pos_tot", "sofas_curr", "gfs_soc")

# 7. 루프를 돌며 불일치 사례 출력
cat("--- 데이터 일치 여부 확인 결과 ---\n")
all_match <- TRUE

for (col in cols_to_compare) {
  diffs <- check_diff(col, combined_df)
  
  if (nrow(diffs) > 0) {
    cat(paste0("\n[불일치 발견] 컬럼: ", col, "\n"))
    print(head(diffs)) # 상위 6개 불일치 사례 출력
    all_match <- FALSE
  } else {
    cat(paste0("\n[일치] 컬럼: ", col, " (모든 데이터가 동일합니다.)\n"))
  }
}

if (all_match) {
  cat("\n결론: 모든 비교 대상 컬럼의 데이터가 완벽히 일치합니다.\n")
} else {
  cat("\n결론: 일부 컬럼에서 데이터 불일치가 발견되었습니다. 위 상세 내역을 확인하세요.\n")
}

# 추가로 ID가 양쪽 파일에 모두 존재하는지도 확인하면 좋습니다.
cat("\n--- ID 존재 여부 확인 ---\n")
cat("파일 1 고유 ID 수:", n_distinct(df1_sub$subject_id), "\n")
cat("파일 2 고유 ID 수:", n_distinct(df2_sub$subject_id), "\n")
cat("공통 매칭 ID 수:", nrow(combined_df), "\n")


# 8. 변수별 불일치 개수 요약표 생성
mismatch_summary <- data.frame(
  Variable = character(),
  Total_Checked = numeric(),
  Mismatch_Count = numeric(),
  Match_Rate_Percent = numeric(),
  stringsAsFactors = FALSE
)

for (col in cols_to_compare) {
  diffs <- check_diff(col, combined_df)
  mismatch_count <- nrow(diffs)
  total_count <- nrow(combined_df)
  match_rate <- ((total_count - mismatch_count) / total_count) * 100
  
  mismatch_summary <- rbind(mismatch_summary, data.frame(
    Variable = col,
    Total_Checked = total_count,
    Mismatch_Count = mismatch_count,
    Match_Rate_Percent = round(match_rate, 2)
  ))
}

# 요약 결과 출력
cat("\n==============================================\n")
cat("       변수별 데이터 불일치 요약 보고서       \n")
cat("==============================================\n")
print(mismatch_summary, row.names = FALSE)

# 전체적인 상태 요약 출력
total_errors <- sum(mismatch_summary$Mismatch_Count)
if (total_errors == 0) {
  cat("\n[결과] 모든 변수의 데이터가 100% 일치합니다.\n")
} else {
  cat(paste0("\n[주의] 총 ", total_errors, "개의 데이터 포인트에서 불일치가 발견되었습니다.\n"))
  cat("상세 내용은 위에서 출력된 각 변수별 불일치 리스트를 확인하세요.\n")
}









###### psychs 및 sofas 데이터 가져오고 AWS에 안올라간 얘들 제외하는 칼럼 만들기 #####
library(dplyr)

# 1. df1에서 필요한 추가 변수들을 포함하여 재선택
# df1의 긴 이름들을 df2의 짧은 이름(_new 붙임)으로 미리 변경
df1_to_update <- df1 %>%
  select(
    subject_id = src_subject_id,
    psychs_pos_tot_new = psychosis_psychs_pos_tot,
    sips_p1_new = psychosis_psychs_sips_p1,
    sips_p2_new = psychosis_psychs_sips_p2,
    sips_p3_new = psychosis_psychs_sips_p3,
    sips_p4_new = psychosis_psychs_sips_p4,
    sips_p5_new = psychosis_psychs_sips_p5,
    sips_pos_tot_new = psychosis_sips_pos_tot,
    caarms_p1_new = psychosis_psychs_caarms_p1,
    caarms_p2_new = psychosis_psychs_caarms_p2,
    caarms_p3_new = psychosis_psychs_caarms_p3,
    caarms_p4_new = psychosis_psychs_caarms_p4,
    caarms_pos_tot_new = psychosis_caarms_pos_tot,
    sofas_curr_new = functioning_chrsofas_currscore  # SOFAS 컬럼 추가
  )

# 2. df2와 df1_to_update를 subject_id 기준으로 왼쪽 결합 (df2 기준 유지)
df2_updated <- df2 %>%
  left_join(df1_to_update, by = "subject_id")

# 3. [분석] df2의 phenotype 기준, df1에도 존재하는 ID들의 CHR/HC 인원수 확인
cat("--- df1과 df2 공통 ID의 Phenotype 분포 ---\n")
pheno_summary <- df2_updated %>%
  filter(!is.na(psychs_pos_tot_new)) %>% 
  group_by(phenotype) %>%
  summarise(Count = n())

print(pheno_summary)

# 4. 데이터 채우기 및 excluded 컬럼 생성
df2_final <- df2_updated %>%
  mutate(
    # df2에만 있고 df1에 없는 ID는 'Yes', 양쪽 다 있으면 'No'
    excluded = if_else(is.na(psychs_pos_tot_new), "Yes", "No"),
    
    # df1 데이터가 있으면 우선적으로 업데이트
    psychs_pos_tot = coalesce(psychs_pos_tot_new, psychs_pos_tot),
    sips_p1 = coalesce(sips_p1_new, sips_p1),
    sips_p2 = coalesce(sips_p2_new, sips_p2),
    sips_p3 = coalesce(sips_p3_new, sips_p3),
    sips_p4 = coalesce(sips_p4_new, sips_p4),
    sips_p5 = coalesce(sips_p5_new, sips_p5),
    sips_pos_tot = coalesce(sips_pos_tot_new, sips_pos_tot),
    caarms_p1 = coalesce(caarms_p1_new, caarms_p1),
    caarms_p2 = coalesce(caarms_p2_new, caarms_p2),
    caarms_p3 = coalesce(caarms_p3_new, caarms_p3),
    caarms_p4 = coalesce(caarms_p4_new, caarms_p4),
    caarms_pos_tot = coalesce(caarms_pos_tot_new, caarms_pos_tot),
    sofas_curr = coalesce(sofas_curr_new, sofas_curr) # SOFAS 업데이트 추가
  ) %>%
  # 임시로 생성했던 _new 컬럼들 삭제
  select(-ends_with("_new"))

# 5. 결과 확인
cat("\n--- 업데이트 완료 후 excluded 통계 ---\n")
print(table(df2_final$excluded))

# 6. 최종 데이터를 CSV 파일로 저장
output_path <- "C:/Users/Hanson Lee/Desktop/NDA3/combined/AWS_Corrected_AMPSCZ.csv"
write.csv(df2_final, file = output_path, row.names = FALSE, na = "")

cat("\n==============================================\n")
cat("파일 저장이 완료되었습니다.\n")
cat("경로:", output_path, "\n")
cat("==============================================\n")







###### brain data 비교하기 ######
# 1. 실제 df_fs에 어떤 컬럼들이 있는지 키워드로 확인해봅시다.
# (이 코드를 실행하면 콘솔에 관련 컬럼들이 출력됩니다)
cat("--- 실제 데이터의 컬럼명 확인 ---\n")
print(names(df_fs)[grep("lateralorbitofrontal", names(df_fs))])

# 2. 유연한 매칭을 위한 매핑 재설정
# R이 읽어올 때 GrayVol_... 을 GrayVol.... 로 바꿨을 가능성이 높습니다.
# 모든 특수문자를 무시하고 매칭하도록 수정합니다.

find_col <- function(pattern, target_names) {
  # 대소문자 무시하고 패턴이 들어간 컬럼명 하나를 반환
  res <- target_names[grep(pattern, target_names, ignore.case = TRUE)]
  if(length(res) > 0) return(res[1]) else return(NULL)
}

# 3. 새로운 매핑 생성 (패턴 기반)
# 제공해주신 리스트를 바탕으로 실제 df_fs의 컬럼명을 찾아 매칭합니다.
fs_names <- names(df_fs)
mapping_v2 <- c(
  "lh_volume_lateralorbitofrontal" = find_col("GrayVol.*lateralorbitofrontal.*lh", fs_names),
  "rh_volume_lateralorbitofrontal" = find_col("GrayVol.*lateralorbitofrontal.*rh", fs_names),
  "lh_volume_medialorbitofrontal"  = find_col("GrayVol.*medialorbitofrontal.*lh", fs_names),
  "rh_volume_medialorbitofrontal"  = find_col("GrayVol.*medialorbitofrontal.*rh", fs_names),
  "lh_volume_insula"               = find_col("GrayVol.*insula.*lh", fs_names),
  "rh_volume_insula"               = find_col("GrayVol.*insula.*rh", fs_names),
  "lh_volume_rostralanteriorcingulate" = find_col("GrayVol.*rostralanteriorcingulate.*lh", fs_names),
  "rh_volume_rostralanteriorcingulate" = find_col("GrayVol.*rostralanteriorcingulate.*rh", fs_names),
  "lh_volume_temporalpole"         = find_col("GrayVol.*temporalpole.*lh", fs_names),
  "rh_volume_temporalpole"         = find_col("GrayVol.*temporalpole.*rh", fs_names),
  "lh_thick_lateralorbitofrontal"  = find_col("ThickAvg.*lateralorbitofrontal.*lh", fs_names),
  "rh_thick_lateralorbitofrontal"  = find_col("ThickAvg.*lateralorbitofrontal.*rh", fs_names),
  "lh_thick_medialorbitofrontal"   = find_col("ThickAvg.*medialorbitofrontal.*lh", fs_names),
  "rh_thick_medialorbitofrontal"   = find_col("ThickAvg.*medialorbitofrontal.*rh", fs_names),
  "lh_thick_insula"                = find_col("ThickAvg.*insula.*lh", fs_names),
  "rh_thick_insula"                = find_col("ThickAvg.*insula.*rh", fs_names),
  "lh_thick_rostralanteriorcingulate" = find_col("ThickAvg.*rostralanteriorcingulate.*lh", fs_names),
  "rh_thick_rostralanteriorcingulate" = find_col("ThickAvg.*rostralanteriorcingulate.*rh", fs_names),
  "lh_thick_temporalpole"          = find_col("ThickAvg.*temporalpole.*lh", fs_names),
  "rh_thick_temporalpole"          = find_col("ThickAvg.*temporalpole.*rh", fs_names)
)

# NULL(찾지 못한 컬럼) 제거
mapping_v2 <- mapping_v2[!sapply(mapping_v2, is.null)]

# 4. 안전하게 추출 및 이름 변경
df_fs_sub <- df_fs %>%
  select(subject_id = src_subject_id, all_of(unname(mapping_v2)))

# 이름 변경 (원래 mapping_v2의 이름을 사용하여 _fs 접미사 붙이기)
colnames(df_fs_sub)[-1] <- paste0(names(mapping_v2), "_fs")

cat("\n--- 매칭 성공한 컬럼 수: ", length(mapping_v2), "개 ---\n")

# 5. ID 기준 병합 (이미 df_main과 df_fs_sub가 준비된 상태여야 합니다)
combined_brain <- inner_join(df_main, df_fs_sub, by = "subject_id")

# 6. 소수점 셋째 자리까지 비교 수행 함수 (재정의)
check_precision_match <- function(main_col, fs_col_name, data) {
  # 두 값을 소수점 셋째 자리까지 반올림하여 비교 (NA 제외)
  mismatches <- data %>%
    filter(!is.na(get(main_col)) & !is.na(get(fs_col_name))) %>%
    filter(round(as.numeric(get(main_col)), 3) != round(as.numeric(get(fs_col_name)), 3)) %>%
    select(subject_id, !!sym(main_col), !!sym(fs_col_name))
  
  return(mismatches)
}

# 7. 결과 출력 및 요약
brain_summary <- data.frame(
  Variable_Group = character(),
  Mismatch_Count = numeric(),
  stringsAsFactors = FALSE
)

cat("\n--- Brain Data 일치 확인 시작 (소수점 3자리 기준) ---\n")

# mapping_v2의 이름을 기준으로 루프를 돕니다.
for (main_var in names(mapping_v2)) {
  fs_var_in_sub <- paste0(main_var, "_fs")
  
  diffs <- check_precision_match(main_var, fs_var_in_sub, combined_brain)
  mismatch_count <- nrow(diffs)
  
  brain_summary <- rbind(brain_summary, data.frame(
    Variable_Group = main_var,
    Mismatch_Count = mismatch_count
  ))
  
  if(mismatch_count > 0) {
    cat(paste0("[!] ", main_var, " 불일치: ", mismatch_count, "건 발견\n"))
  }
}

cat("\n==============================================\n")
cat("          뇌 영상 데이터 일치 요약            \n")
cat("==============================================\n")
print(brain_summary, row.names = FALSE)

total_mismatches <- sum(brain_summary$Mismatch_Count)
cat("\n검사된 총 변수:", length(mapping_v2), "개")
cat("\n총 데이터 포인트 불일치 합계:", total_mismatches, "\n")
if(total_mismatches == 0) cat("결과: 모든 뇌 영역 데이터가 완벽히 일치합니다! (소수점 3자리 기준)\n")

# 8. 불일치가 발견된 모든 ID와 구체적인 수치 리스트업
cat("\n--- [상세 분석] 불일치 데이터 포인트 리스트 ---\n")

all_diff_list <- data.frame(
  Subject_ID = character(),
  Variable = character(),
  Main_Value = numeric(),
  FS_Value = numeric(),
  Difference = numeric(),
  stringsAsFactors = FALSE
)

for (main_var in names(mapping_v2)) {
  fs_var_in_sub <- paste0(main_var, "_fs")
  
  # 소수점 3자리 반올림 후 다른 행 추출
  diff_rows <- combined_brain %>%
    filter(!is.na(get(main_var)) & !is.na(get(fs_var_in_sub))) %>%
    filter(round(as.numeric(get(main_var)), 3) != round(as.numeric(get(fs_var_in_sub)), 3)) %>%
    select(subject_id, !!sym(main_var), !!sym(fs_var_in_sub))
  
  if (nrow(diff_rows) > 0) {
    for (i in 1:nrow(diff_rows)) {
      val_main <- diff_rows[i, 2]
      val_fs <- diff_rows[i, 3]
      
      all_diff_list <- rbind(all_diff_list, data.frame(
        Subject_ID = diff_rows$subject_id[i],
        Variable = main_var,
        Main_Value = val_main,
        FS_Value = val_fs,
        Difference = val_main - val_fs
      ))
    }
  }
}

# 결과 출력 (데이터프레임 형태)
if (nrow(all_diff_list) > 0) {
  print(all_diff_list, row.names = FALSE)
  
  # 동일한 ID가 반복되는지 확인
  bad_ids <- unique(all_diff_list$Subject_ID)
  cat("\n--- 요약 ---\n")
  cat("불일치가 발견된 고유 ID들:", paste(bad_ids, collapse = ", "), "\n")
  cat("총 불일치 건수:", nrow(all_diff_list), "건\n")
} else {
  cat("불일치 데이터를 찾을 수 없습니다. (반올림 조건 확인 필요)\n")
}

# 9. 불일치 데이터 업데이트 및 최종 저장
library(dplyr)

# 작업용 복사본 생성
df_final_fixed <- df_main

cat("--- 데이터 업데이트 시작 ---\n")

# 이전에 만든 mapping_v2를 바탕으로 루프 실행
# mapping_v2의 이름(main_var)과 값(fs_original_var)을 사용
for (main_var in names(mapping_v2)) {
  fs_original_var <- mapping_v2[main_var]
  
  # 1) 해당 변수에서 불일치가 발생하는 subject_id 찾기
  # (이미 combined_brain에 두 데이터가 합쳐져 있으므로 여기서 추출)
  diff_ids <- combined_brain %>%
    filter(!is.na(get(main_var)) & !is.na(get(paste0(main_var, "_fs")))) %>%
    filter(round(as.numeric(get(main_var)), 3) != round(as.numeric(get(paste0(main_var, "_fs"))), 3)) %>%
    pull(subject_id)
  
  if (length(diff_ids) > 0) {
    cat(paste0("수정 중: [", main_var, "] - 대상 ID: ", paste(diff_ids, collapse = ", "), "\n"))
    
    # 2) df_final_fixed에서 해당 ID들의 값을 df_fs(원본)의 값으로 교체
    # match 함수를 사용하여 df_fs에서 해당 subject_id의 행 번호를 찾아 값을 가져옵니다.
    for (target_id in diff_ids) {
      # df_fs에서 해당 ID의 원본 값 추출
      new_val <- df_fs[df_fs$src_subject_id == target_id, fs_original_var]
      
      # df_final_fixed의 해당 행, 해당 컬럼 업데이트
      df_final_fixed[df_final_fixed$subject_id == target_id, main_var] <- new_val
    }
  }
}

# 10. 최종 결과 저장
output_path_final <- "C:/Users/Hanson Lee/Desktop/NDA3/combined/AWS_Corrected_AMPSCZ.csv"

write.csv(df_final_fixed, file = output_path_final, row.names = FALSE, na = "")

cat("\n==============================================\n")
cat("완료: 불일치 데이터가 원본(FreeSurfer) 값으로 교체되었습니다.\n")
cat("최종 파일이 다시 저장되었습니다: ", output_path_final, "\n")
cat("==============================================\n")