##### Multi dimensional clustering #####
##### Cluster Visualization: NS vs SF #####
##### Updated: 11/29/25 #####

library(tidyverse)
library(ggpubr) # stat_cor 사용 등을 위해

# ==============================================================================
# 1. 데이터 준비 & 군집화 (이미 되어 있다면 이 부분은 건너뛰어도 됩니다)
# ==============================================================================
setwd("C:/Users/Hanson Lee/Desktop/NDA3")
df <- read_csv("merged_ampscz_data_simple_v1.csv", show_col_types = FALSE)

cluster_df <- df %>%
  filter(phenotype %in% c("CHR", "HC")) %>%
  filter(!is.na(cnb_er40_cr), !is.na(nsi_pr_total_score_items), !is.na(chrsofas_currscore)) %>%
  mutate(
    # Z-score
    ER_z = as.numeric(scale(cnb_er40_cr)),
    NS_z = as.numeric(scale(nsi_pr_total_score_items)),
    SF_z = as.numeric(scale(chrsofas_currscore)),
    phenotype = factor(phenotype, levels = c("HC", "CHR"))
  )

# K-means (k=2)
set.seed(123)
km_res <- kmeans(cluster_df %>% select(ER_z, NS_z, SF_z), centers = 2, nstart = 25)
cluster_df$Cluster <- as.factor(km_res$cluster)

# 이름 붙이기 (ER 높은 쪽이 Intact)
mean_er <- cluster_df %>% group_by(Cluster) %>% summarise(m = mean(ER_z))
good_cluster <- mean_er %>% filter(m == max(m)) %>% pull(Cluster)

plot_cluster_df <- cluster_df %>%
  mutate(
    Cluster_Label = ifelse(Cluster == good_cluster, "Intact (High ER)", "Impaired (Low ER)"),
    Cluster_Label = factor(Cluster_Label, levels = c("Intact (High ER)", "Impaired (Low ER)"))
  )


# ==============================================================================
# 2. 상세 산점도 (X=NS, Y=SF)
# ==============================================================================

# 색상 정의: Intact(청록), Impaired(빨강)
custom_colors <- c("Intact (High ER)" = "#00BFC4", "Impaired (Low ER)" = "#F8766D")

p_ns_sf <- ggplot(plot_cluster_df, aes(x = NS_z, y = SF_z, color = Cluster_Label, shape = phenotype)) +
  
  # 1. 점 찍기 (모양: HC=빈원, CHR=꽉찬원 / 색상: 클러스터)
  geom_point(size = 3, alpha = 0.7) +
  
  # 2. 중심점 및 범위 표시 (타원) - 클러스터가 어떻게 나뉘는지 보여줌
  stat_ellipse(aes(group = Cluster_Label, fill = Cluster_Label), 
               geom = "polygon", alpha = 0.1, type = "norm", level = 0.8, show.legend = FALSE) +
  
  # 3. 회귀선 (선택사항: 전체적인 음의 상관관계 추세선)
  geom_smooth(method = "lm", se = FALSE, color = "gray40", linetype = "dashed", alpha = 0.5, size = 0.5) +
  
  # 4. 스타일링
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) + # 타원 채우기용
  scale_shape_manual(values = c("HC" = 1, "CHR" = 16)) +
  
  labs(
    title = "Cluster Profiles: Negative Symptom vs. Social Functioning",
    subtitle = "Color = Cluster (Outcome), Shape = Diagnosis",
    x = "Negative Symptom (NS) [Z-score]\n(Higher = Worse)",
    y = "Social Functioning (SF) [Z-score]\n(Higher = Better)"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(face = "bold")
  )

# 저장
ggsave("Cluster_Scatter_NS_vs_SF.png", p_ns_sf, width = 9, height = 7, dpi = 300)
print("저장 완료: Cluster_Scatter_NS_vs_SF.png")








##### 군집화 통계 분석 #####
##### Cluster Profiling & Statistical Comparison #####
##### Comparing: Intact Cluster vs. Impaired Cluster #####
##### Updated: 11/29/25 #####

library(tidyverse)
library(rstatix)
library(ggpubr)

# ==============================================================================
# 1. 데이터 준비 (앞선 코드의 plot_cluster_df가 필요합니다)
# ==============================================================================
# 만약 메모리에 plot_cluster_df가 없다면 이전 단계(Cluster Visualization)를 먼저 실행해주세요.
# 여기서는 편의상 plot_cluster_df를 사용합니다.

# 분석할 데이터 준비 (Z-score 말고 해석하기 쉬운 'Raw Score'를 가져옵니다)
# 원본 df에서 필요한 점수들을 다시 가져와서 합칩니다.
profile_df <- df %>%
  select(src_subject_id, 
         # 원본 점수들
         nsi_raw = nsi_pr_total_score_items,
         er_raw = cnb_er40_cr,
         sf_raw = chrsofas_currscore,
         pos_raw = psychs_pos_tot, # 양성증상 (군집화에 안 씀)
         iq_raw = chriq_fsiq,      # IQ (군집화에 안 씀)
         age_raw = age             # 나이
  ) %>%
  # 아까 만든 클러스터 정보와 병합
  inner_join(plot_cluster_df %>% select(src_subject_id, Cluster_Label, phenotype, sex), 
             by = "src_subject_id")

print(paste("프로파일링 대상 N수:", nrow(profile_df)))


# ==============================================================================
# 2. 연속형 변수 비교 (Independent T-test)
# ==============================================================================
# 비교할 변수 목록
vars_to_test <- c("er_raw", "nsi_raw", "sf_raw", "pos_raw", "iq_raw", "age_raw")
var_names    <- c("ER40 Accuracy", "NSI Total", "SOFAS Score", "Positive Sx", "IQ", "Age")

print(">>> [T-test] Intact Cluster vs. Impaired Cluster <<<")

stats_res <- list()

for(i in seq_along(vars_to_test)) {
  var <- vars_to_test[i]
  name <- var_names[i]
  
  # T-test
  formula <- as.formula(paste(var, "~ Cluster_Label"))
  res <- t_test(profile_df, formula) %>%
    add_significance() %>%
    mutate(Variable = name) %>%
    select(Variable, group1, group2, statistic, p, p.signif)
  
  # Effect Size (Cohen's d)
  eff <- cohens_d(profile_df, formula) %>% 
    select(effsize, magnitude)
  
  # 기술통계 (Mean ± SD)
  desc <- profile_df %>%
    group_by(Cluster_Label) %>%
    summarise(
      Mean_SD = paste0(round(mean(!!sym(var), na.rm=TRUE), 2), " (", 
                       round(sd(!!sym(var), na.rm=TRUE), 2), ")")
    ) %>%
    pivot_wider(names_from = Cluster_Label, values_from = Mean_SD)
  
  # 합치기
  combined_row <- bind_cols(res, eff, desc)
  stats_res[[var]] <- combined_row
}

final_table <- bind_rows(stats_res)
print(final_table)
# 이 테이블을 엑셀로 저장하거나 논문 Table에 쓰시면 됩니다.


# ==============================================================================
# 3. 범주형 변수 비교 (Chi-square Test)
# ==============================================================================
print(">>> [Chi-square] Diagnosis & Sex Distribution <<<")

# (1) Diagnosis (HC vs CHR)
table_diag <- table(profile_df$Cluster_Label, profile_df$phenotype)
print("--- Diagnosis Distribution ---")
print(table_diag)
print(chisq.test(table_diag))

# (2) Sex (Male vs Female)
table_sex <- table(profile_df$Cluster_Label, profile_df$sex)
print("--- Sex Distribution ---")
print(table_sex)
print(chisq.test(table_sex))


# ==============================================================================
# 4. 클러스터 특징 시각화 (Boxplot) - 수정됨
# ==============================================================================

# 데이터를 Long Format으로 변환
long_df <- profile_df %>%
  select(src_subject_id, Cluster_Label, er_raw, nsi_raw, sf_raw) %>%
  pivot_longer(cols = c(er_raw, nsi_raw, sf_raw), names_to = "Variable", values_to = "Score") %>%
  
  # [수정] recode -> dplyr::recode 로 명시
  mutate(Variable = dplyr::recode(Variable, 
                                  "er_raw" = "Emotion Recog (ER)",
                                  "nsi_raw" = "Negative Sx (NS)",
                                  "sf_raw" = "Social Func (SF)"))

# 박스플롯 그리기
custom_colors <- c("Intact (High ER)" = "#00BFC4", "Impaired (Low ER)" = "#F8766D")

p_box <- ggplot(long_df, aes(x = Variable, y = Score, fill = Cluster_Label)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2), alpha = 0.1, size = 0.5) +
  
  # 통계적 유의성 표시 (t-test)
  stat_compare_means(aes(group = Cluster_Label), label = "p.signif", 
                     method = "t.test", vjust = -0.5, size = 5) +
  
  scale_fill_manual(values = custom_colors) +
  facet_wrap(~ Variable, scales = "free", ncol = 3) + 
  labs(title = "Clinical Profile of Identified Clusters", x = NULL, y = "Raw Scores") +
  theme_classic() +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15)
  )

ggsave("Cluster_Profiling_Boxplot.png", p_box, width = 10, height = 6, dpi = 300)
print("저장 완료: Cluster_Profiling_Boxplot.png")