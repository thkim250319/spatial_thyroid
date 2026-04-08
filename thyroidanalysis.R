setwd("C:/Users/G2022000000000026475/Dropbox/26article")

# ============================================================
# 갑상선암 통합 분석 (최종 전체 코드)
# 분석1: Spatio-Temporal (period1~3, BYM2, Type IV)
# 분석2: Period3 단면, lag5/10/15
# 노출: orig / ICAR / IDW / area_corrected
# ============================================================

library(INLA)
library(sf)
library(spdep)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(writexl)

# ============================================================
# 0. 데이터 로드
# ============================================================
shp <- readRDS("shp_final_eng_v2.rds")
shp_df <- shp %>% st_drop_geometry()
# summary(shp_df)
# write_xlsx(shp_df, "data.xlsx")
# write.csv(shp_df, "data.csv")
n_area <- nrow(shp)   # 229
n_time <- 3

# 인접행렬
g <- inla.read.graph("map.adj")

# 면적 계산
shp <- shp %>%
  mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)
shp_df <- shp %>% st_drop_geometry()

cat("=== 기본 확인 ===\n")
cat("시군구 수:", n_area, "\n")
cat("면적 범위:", round(min(shp$area_km2),1), "~",
    round(max(shp$area_km2),1), "km²\n")

# ============================================================
# 1. 원본 PRTR lag별 평균 계산
# ============================================================
raw_all <- shp_df %>%
  mutate(
    # 분석1용: period별 5년 lag 평균
    raw_p1 = rowMeans(select(., prtr_2001, prtr_2002, prtr_2003),
                      na.rm = TRUE),
    raw_p2 = rowMeans(select(., prtr_2004, prtr_2005, prtr_2006,
                             prtr_2007, prtr_2008), na.rm = TRUE),
    raw_p3 = rowMeans(select(., prtr_2009, prtr_2010, prtr_2011,
                             prtr_2012, prtr_2013), na.rm = TRUE),
    # 분석2용: period3 기준 lag5/10/15
    raw_lag5  = raw_p3,   # 2009~2013 (동일)
    raw_lag10 = raw_p2,   # 2004~2008 (동일)
    raw_lag15 = raw_p1    # 2001~2003 (동일)
  ) %>%
  select(SIG_CD, area_km2,
         raw_p1, raw_p2, raw_p3,
         raw_lag5, raw_lag10, raw_lag15)

# ============================================================
# 2. 노출 변수 4종 생성
# ============================================================

# ── 2-1. Original (log 변환만) ────────────────────────────────
exposure_orig <- raw_all %>%
  mutate(
    orig_p1    = log(raw_p1    + 1),
    orig_p2    = log(raw_p2    + 1),
    orig_p3    = log(raw_p3    + 1),
    orig_lag5  = log(raw_lag5  + 1),
    orig_lag10 = log(raw_lag10 + 1),
    orig_lag15 = log(raw_lag15 + 1)
  ) %>%
  select(SIG_CD, starts_with("orig_"))

# ── 2-2. ICAR Smoothing ───────────────────────────────────────
run_icar_smooth <- function(prtr_vec, graph) {
  dat_s <- data.frame(y = prtr_vec, area_id = seq_along(prtr_vec))
  res <- inla(
    y ~ 1 + f(area_id, model = "besag", graph = graph,
              hyper   = list(prec = list(prior = "pc.prec",
                                         param = c(1, 0.01))),
              scale.model = TRUE),
    family            = "gaussian",
    data              = dat_s,
    control.compute   = list(dic = FALSE, waic = FALSE),
    control.predictor = list(compute = TRUE),
    verbose           = FALSE
  )
  return(res$summary.fitted.values$mean)
}

# ── 2-3. IDW Smoothing ────────────────────────────────────────
run_idw_smooth <- function(prtr_vec, shp_sf, power = 2) {
  coords <- st_centroid(shp_sf) %>% st_coordinates()
  n <- nrow(coords)
  smoothed <- numeric(n)
  for (i in 1:n) {
    dist_i        <- sqrt((coords[,1] - coords[i,1])^2 +
                            (coords[,2] - coords[i,2])^2)
    dist_i[i]     <- NA
    dist_i[dist_i < 1] <- 1
    w             <- 1 / (dist_i ^ power)
    w[is.na(w)]   <- 0
    w_self        <- max(w, na.rm = TRUE) * 2
    smoothed[i]   <- sum(c(w, w_self) * c(prtr_vec, prtr_vec[i]),
                         na.rm = TRUE) /
      sum(c(w, w_self), na.rm = TRUE)
  }
  return(smoothed)
}

# ICAR + IDW 실행
cat("\n=== Smoothing 실행 중 ===\n")
raw_vars   <- c("raw_p1","raw_p2","raw_p3","raw_lag5","raw_lag10","raw_lag15")
exp_suffixes <- c("p1","p2","p3","lag5","lag10","lag15")

exposure_icar <- raw_all %>% select(SIG_CD)
exposure_idw  <- raw_all %>% select(SIG_CD)

for (i in seq_along(raw_vars)) {
  v  <- raw_vars[i]
  sf <- exp_suffixes[i]
  cat(sprintf("  %s smoothing...\n", v))
  
  sm_icar <- run_icar_smooth(raw_all[[v]], g)
  sm_idw  <- run_idw_smooth(raw_all[[v]], shp)
  
  exposure_icar[[paste0("icar_", sf)]] <- sm_icar
  exposure_idw[[paste0("idw_",  sf)]]  <- log(sm_idw + 1)
}

# ── 2-4. Area Corrected (배출량 밀도 = PRTR / km²) ───────────
exposure_area <- raw_all %>%
  mutate(
    area_p1    = log(raw_p1    / area_km2 + 1),
    area_p2    = log(raw_p2    / area_km2 + 1),
    area_p3    = log(raw_p3    / area_km2 + 1),
    area_lag5  = log(raw_lag5  / area_km2 + 1),
    area_lag10 = log(raw_lag10 / area_km2 + 1),
    area_lag15 = log(raw_lag15 / area_km2 + 1)
  ) %>%
  select(SIG_CD, starts_with("area_"))

cat("✓ 노출 변수 4종 생성 완료\n")

# 노출 변수 요약 확인
cat("\n=== 노출 변수 분포 비교 (lag5 기준) ===\n")
cat(sprintf("%-12s %6s %6s %6s %6s\n",
            "방법", "min", "mean", "max", "n_zero"))
for (nm in c("orig","icar","idw","area")) {
  df  <- get(paste0("exposure_", nm))
  col <- paste0(nm, "_lag5")
  v   <- df[[col]]
  cat(sprintf("%-12s %6.3f %6.3f %6.3f %6d\n",
              nm, min(v,na.rm=T), mean(v,na.rm=T),
              max(v,na.rm=T), sum(v==0,na.rm=T)))
}

# ============================================================
# 3. 노출 변수 목록 통합
# ============================================================
exposure_list <- list(
  orig = list(df = exposure_orig, prefix = "orig_"),
  icar = list(df = exposure_icar, prefix = "icar_"),
  idw  = list(df = exposure_idw,  prefix = "idw_"),
  area = list(df = exposure_area, prefix = "area_")
)

sexes        <- c("M", "F", "T")
lag_suffixes <- c("lag5", "lag10", "lag15")

# ============================================================
# 4. 데이터 생성 함수
# ============================================================

# ── 분석1: Spatio-Temporal long format ───────────────────────
make_st_data <- function(sex, exposure_df, exp_prefix) {
  df <- shp_df
  obs_cols <- paste0("p", 1:3, "_thyroid_", sex, "_obs")
  exp_cols <- paste0("p", 1:3, "_thyroid_", sex, "_exp")
  
  if (!all(obs_cols %in% names(df))) {
    warning(paste("컬럼 없음: thyroid", sex)); return(NULL)
  }
  
  obs_long <- df %>% select(SIG_CD, all_of(obs_cols)) %>%
    pivot_longer(-SIG_CD, names_to = "period", values_to = "obs") %>%
    mutate(period = as.integer(str_extract(period, "(?<=^p)\\d")))
  
  exp_long <- df %>% select(SIG_CD, all_of(exp_cols)) %>%
    pivot_longer(-SIG_CD, names_to = "period", values_to = "exp") %>%
    mutate(period = as.integer(str_extract(period, "(?<=^p)\\d")))
  
  prtr_cols <- paste0(exp_prefix, c("p1","p2","p3"))
  prtr_long <- exposure_df %>%
    select(SIG_CD, all_of(prtr_cols)) %>%
    setNames(c("SIG_CD","1","2","3")) %>%
    pivot_longer(-SIG_CD, names_to = "period", values_to = "log_prtr") %>%
    mutate(period = as.integer(period))
  
  dat <- obs_long %>%
    left_join(exp_long,  by = c("SIG_CD","period")) %>%
    left_join(prtr_long, by = c("SIG_CD","period")) %>%
    arrange(period, SIG_CD) %>%
    mutate(
      area_id  = as.integer(factor(SIG_CD)),
      time_id  = period,
      inter_id = (time_id - 1) * n_area + area_id
    )
  return(dat)
}

# ── 분석2: Period3 단면 ───────────────────────────────────────
make_p3_data <- function(sex, lag_suffix, exposure_df, exp_prefix) {
  df      <- shp_df
  obs_col <- paste0("p3_thyroid_", sex, "_obs")
  exp_col <- paste0("p3_thyroid_", sex, "_exp")
  prtr_col <- paste0(exp_prefix, lag_suffix)
  
  if (!obs_col %in% names(df)) {
    warning(paste("컬럼 없음:", obs_col)); return(NULL)
  }
  
  df %>%
    select(SIG_CD, obs = all_of(obs_col), exp = all_of(exp_col)) %>%
    left_join(
      exposure_df %>% select(SIG_CD, log_prtr = all_of(prtr_col)),
      by = "SIG_CD"
    ) %>%
    mutate(area_id = as.integer(factor(SIG_CD)))
}

# ============================================================
# 5. INLA 모델 함수
# ============================================================

# 분석1: Spatio-Temporal BYM2 + Type IV interaction
run_st_bym2 <- function(dat) {
  inla(
    obs ~ 1 + log_prtr +
      f(time_id, model = "iid",
        hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))) +
      f(area_id, model = "bym2", graph = g,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi  = list(prior = "pc",      param = c(0.5, 0.5)))) +
      f(inter_id, model = "iid",
        hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01)))),
    family            = "poisson",
    data              = dat,
    E                 = exp,
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "adaptive"),
    verbose           = FALSE
  )
}

# 분석2: 단면 BYM2
run_cs_bym2 <- function(dat) {
  inla(
    obs ~ 1 + log_prtr +
      f(area_id, model = "bym2", graph = g,
        hyper = list(
          prec = list(prior = "pc.prec", param = c(1, 0.01)),
          phi  = list(prior = "pc",      param = c(0.5, 0.5)))),
    family            = "poisson",
    data              = dat,
    E                 = exp,
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE),
    control.predictor = list(compute = TRUE, link = 1),
    control.inla      = list(strategy = "adaptive"),
    verbose           = FALSE
  )
}

# ============================================================
# 6. 분석1: Spatio-Temporal 실행
# 3성별 × 4노출 = 12개 모델
# ============================================================
results_st <- list()
total_st   <- length(sexes) * length(exposure_list)
count_st   <- 0

cat("\n============================================================\n")
cat("분석1: Spatio-Temporal (총", total_st, "개 모델)\n")
cat("============================================================\n")

for (sex in sexes) {
  for (exp_name in names(exposure_list)) {
    
    count_st <- count_st + 1
    key <- paste0("thyroid_", sex, "_", exp_name)
    cat(sprintf("\n[%d/%d] %s\n", count_st, total_st, key))
    
    dat <- make_st_data(sex,
                        exposure_list[[exp_name]]$df,
                        exposure_list[[exp_name]]$prefix)
    if (is.null(dat)) next
    
    tryCatch({
      results_st[[key]] <- run_st_bym2(dat)
      cat(sprintf("  ✓ DIC: %.2f  WAIC: %.2f\n",
                  results_st[[key]]$dic$dic,
                  results_st[[key]]$waic$waic))
    }, error = function(e) cat("  ✗ 오류:", e$message, "\n"))
  }
}

# ============================================================
# 7. 분석2: Period3 lag 비교 실행
# 3성별 × 4노출 × 3lag = 36개 모델
# ============================================================
results_p3 <- list()
total_p3   <- length(sexes) * length(exposure_list) * length(lag_suffixes)
count_p3   <- 0

cat("\n============================================================\n")
cat("분석2: Period3 Lag 비교 (총", total_p3, "개 모델)\n")
cat("============================================================\n")

for (sex in sexes) {
  for (exp_name in names(exposure_list)) {
    for (lag in lag_suffixes) {
      
      count_p3 <- count_p3 + 1
      key <- paste0("thyroid_", sex, "_", exp_name, "_", lag)
      cat(sprintf("\n[%d/%d] %s\n", count_p3, total_p3, key))
      
      dat <- make_p3_data(sex, lag,
                          exposure_list[[exp_name]]$df,
                          exposure_list[[exp_name]]$prefix)
      if (is.null(dat)) next
      if (sum(dat$obs, na.rm = TRUE) == 0) {
        cat("  → obs 모두 0, 건너뜀\n"); next
      }
      
      tryCatch({
        results_p3[[key]] <- run_cs_bym2(dat)
        cat(sprintf("  ✓ DIC: %.2f  WAIC: %.2f\n",
                    results_p3[[key]]$dic$dic,
                    results_p3[[key]]$waic$waic))
      }, error = function(e) cat("  ✗ 오류:", e$message, "\n"))
    }
  }
}

# ============================================================
# 8. 결과 추출
# ============================================================
extract_res <- function(res_list, analysis_type) {
  map_dfr(names(res_list), function(key) {
    res   <- res_list[[key]]
    parts <- str_split(key, "_")[[1]]
    
    if (analysis_type == "ST") {
      # key: thyroid_sex_expname
      sex     <- parts[2]
      exp_nm  <- parts[3]
      lag     <- NA_character_
    } else {
      # key: thyroid_sex_expname_lagN
      sex     <- parts[2]
      exp_nm  <- parts[3]
      lag     <- parts[4]
    }
    
    res$summary.fixed %>%
      tibble::rownames_to_column("term") %>%
      mutate(
        cancer   = "thyroid",
        sex      = sex,
        exposure = exp_nm,
        lag      = lag,
        analysis = analysis_type,
        DIC      = res$dic$dic,
        WAIC     = res$waic$waic
      ) %>%
      select(analysis, cancer, sex, exposure, lag, term,
             mean, sd, `0.025quant`, `0.5quant`, `0.975quant`,
             DIC, WAIC)
  })
}

summary_st <- extract_res(results_st, "ST")
summary_p3 <- extract_res(results_p3, "P3")

# log_prtr 계수 + 유의성 표시
summary_st_prtr <- summary_st %>%
  filter(term == "log_prtr") %>%
  mutate(sig = ifelse(`0.025quant` > 0 | `0.975quant` < 0, "***", "")) %>%
  arrange(sex, exposure)

summary_p3_prtr <- summary_p3 %>%
  filter(term == "log_prtr") %>%
  mutate(sig = ifelse(`0.025quant` > 0 | `0.975quant` < 0, "***", "")) %>%
  arrange(sex, exposure, lag)

# ── 콘솔 출력 ────────────────────────────────────────────────
cat("\n=== 분석1 결과 (Spatio-Temporal) ===\n")
cat(sprintf("%-4s %-6s %9s %9s %9s %9s %5s\n",
            "sex","exp","mean","2.5%","97.5%","DIC","sig"))
cat(strrep("-",55),"\n")
for (i in 1:nrow(summary_st_prtr)) {
  r <- summary_st_prtr[i,]
  cat(sprintf("%-4s %-6s %9.4f %9.4f %9.4f %9.1f %5s\n",
              r$sex, r$exposure, r$mean,
              r$`0.025quant`, r$`0.975quant`, r$DIC, r$sig))
}

cat("\n=== 분석2 결과 (Period3 Lag 비교) ===\n")
cat(sprintf("%-4s %-6s %-6s %9s %9s %9s %9s %5s\n",
            "sex","exp","lag","mean","2.5%","97.5%","DIC","sig"))
cat(strrep("-",65),"\n")
for (i in 1:nrow(summary_p3_prtr)) {
  r <- summary_p3_prtr[i,]
  cat(sprintf("%-4s %-6s %-6s %9.4f %9.4f %9.4f %9.1f %5s\n",
              r$sex, r$exposure, r$lag, r$mean,
              r$`0.025quant`, r$`0.975quant`, r$DIC, r$sig))
}

# ============================================================
# 9. 저장
# ============================================================
write_xlsx(
  list(
    분석1_ST     = summary_st_prtr,
    분석2_P3_lag = summary_p3_prtr,
    분석1_전체   = summary_st,
    분석2_전체   = summary_p3
  ),
  "thyroid_final_results.xlsx"
)

saveRDS(results_st, "thyroid_st_results.rds")
saveRDS(results_p3, "thyroid_p3_results.rds")

cat("\n✓ 전체 분석 완료\n")
cat("  총 모델 수: 분석1", total_st, "개 + 분석2", total_p3, "개 =",
    total_st + total_p3, "개\n")
cat("  - thyroid_final_results.xlsx (시트 4개)\n")
cat("  - thyroid_st_results.rds\n")
cat("  - thyroid_p3_results.rds\n")


# ============================================================
# 노출 변수 수정: Outcome별 다른 연도 범위 적용
# Outcome1 (p12): 2001~2009년 평균
# Outcome2 (p23): 2004~2013년 평균
# ============================================================
# ── 먼저 이 함수 정의 실행 ────────────────────────────────────
make_combined_outcome <- function(sex, data_sf) {
  df <- data_sf %>% st_drop_geometry()
  
  obs_cols <- paste0("p", 1:3, "_thyroid_", sex, "_obs")
  exp_cols <- paste0("p", 1:3, "_thyroid_", sex, "_exp")
  
  if (!all(obs_cols %in% names(df))) {
    warning(paste("컬럼 없음: thyroid", sex)); return(NULL)
  }
  
  df %>%
    select(SIG_CD,
           all_of(obs_cols),
           all_of(exp_cols)) %>%
    mutate(
      obs_p12 = .data[[obs_cols[1]]] + .data[[obs_cols[2]]],
      exp_p12 = .data[[exp_cols[1]]] + .data[[exp_cols[2]]],
      obs_p23 = .data[[obs_cols[2]]] + .data[[obs_cols[3]]],
      exp_p23 = .data[[exp_cols[2]]] + .data[[exp_cols[3]]]
    ) %>%
    select(SIG_CD, obs_p12, exp_p12, obs_p23, exp_p23)
}

# 정의 확인
cat("✓ make_combined_outcome 정의 완료\n")
test <- make_combined_outcome("F", shp)
cat("테스트 행 수:", nrow(test), "(229이어야 함)\n")
print(head(test, 3))

# ── 1. 원본 연도별 평균 계산 ──────────────────────────────────
raw_by_outcome <- shp_df %>%
  mutate(
    # Outcome1용: 2001~2009 평균 (9개년)
    raw_p12 = rowMeans(select(., prtr_2001, prtr_2002, prtr_2003,
                              prtr_2004, prtr_2005, prtr_2006,
                              prtr_2007, prtr_2008, prtr_2009),
                       na.rm = TRUE),
    # Outcome2용: 2004~2013 평균 (10개년)
    raw_p23 = rowMeans(select(., prtr_2004, prtr_2005, prtr_2006,
                              prtr_2007, prtr_2008, prtr_2009,
                              prtr_2010, prtr_2011, prtr_2012,
                              prtr_2013), na.rm = TRUE)
  ) %>%
  select(SIG_CD, area_km2, raw_p12, raw_p23)

cat("=== 원본 연도 평균 확인 ===\n")
cat(sprintf("%-8s %8s %8s %8s\n", "변수", "min", "mean", "max"))
cat(strrep("-", 36), "\n")
for (v in c("raw_p12","raw_p23")) {
  x <- raw_by_outcome[[v]]
  cat(sprintf("%-8s %8.2f %8.2f %8.2f\n",
              v, min(x,na.rm=T), mean(x,na.rm=T), max(x,na.rm=T)))
}

# ── 2. 4종 노출 변수 생성 (outcome별 분리) ────────────────────

# --- 2-1. Original ---
exposure_p12_orig <- raw_by_outcome %>%
  mutate(log_prtr = log(raw_p12 + 1)) %>%
  select(SIG_CD, log_prtr)

exposure_p23_orig <- raw_by_outcome %>%
  mutate(log_prtr = log(raw_p23 + 1)) %>%
  select(SIG_CD, log_prtr)

# ── 수정: 원본 배출량 smoothing 후 log 변환 ───────────────────

# --- 2-2. ICAR Smoothing (수정) ---
cat("ICAR smoothing 중...\n")
sm_icar_p12 <- run_icar_smooth(raw_by_outcome$raw_p12, g)
sm_icar_p23 <- run_icar_smooth(raw_by_outcome$raw_p23, g)

# smoothed값 음수 방지 후 log 변환
exposure_p12_icar <- raw_by_outcome %>%
  mutate(log_prtr = log(pmax(sm_icar_p12, 0) + 1)) %>%
  select(SIG_CD, log_prtr)

exposure_p23_icar <- raw_by_outcome %>%
  mutate(log_prtr = log(pmax(sm_icar_p23, 0) + 1)) %>%
  select(SIG_CD, log_prtr)

# --- 2-3. IDW Smoothing (수정) ---
cat("IDW smoothing 중...\n")
# raw 배출량으로 IDW → 결과에 log 변환
sm_idw_p12 <- run_idw_smooth(raw_by_outcome$raw_p12, shp)
sm_idw_p23 <- run_idw_smooth(raw_by_outcome$raw_p23, shp)

exposure_p12_idw <- raw_by_outcome %>%
  mutate(log_prtr = log(sm_idw_p12 + 1)) %>%
  select(SIG_CD, log_prtr)

exposure_p23_idw <- raw_by_outcome %>%
  mutate(log_prtr = log(sm_idw_p23 + 1)) %>%
  select(SIG_CD, log_prtr)

cat("✓ 수정 완료\n")

# --- 2-4. Area Corrected ---
exposure_p12_area <- raw_by_outcome %>%
  mutate(log_prtr = log(raw_p12 / area_km2 + 1)) %>%
  select(SIG_CD, log_prtr)

exposure_p23_area <- raw_by_outcome %>%
  mutate(log_prtr = log(raw_p23 / area_km2 + 1)) %>%
  select(SIG_CD, log_prtr)

cat("✓ 노출 변수 생성 완료\n")

# ── 수정 후 분포 재확인 ───────────────────────────────────────
exp_check <- list(
  p12_orig = exposure_p12_orig$log_prtr,
  p12_icar = exposure_p12_icar$log_prtr,
  p12_idw  = exposure_p12_idw$log_prtr,
  p12_area = exposure_p12_area$log_prtr,
  p23_orig = exposure_p23_orig$log_prtr,
  p23_icar = exposure_p23_icar$log_prtr,
  p23_idw  = exposure_p23_idw$log_prtr,
  p23_area = exposure_p23_area$log_prtr
)

cat("\n=== 수정 후 노출 변수 분포 비교 ===\n")
cat(sprintf("%-14s %7s %7s %7s %6s\n",
            "변수", "min", "mean", "max", "n_zero"))
cat(strrep("-", 44), "\n")
for (nm in names(exp_check)) {
  v <- exp_check[[nm]]
  cat(sprintf("%-14s %7.3f %7.3f %7.3f %6d\n",
              nm, min(v,na.rm=T), mean(v,na.rm=T),
              max(v,na.rm=T), sum(v==0,na.rm=T)))
}


# ── 3. outcome별 노출 목록 재구성 ────────────────────────────
exposure_by_outcome <- list(
  p12 = list(
    orig = exposure_p12_orig,
    icar = exposure_p12_icar,
    idw  = exposure_p12_idw,
    area = exposure_p12_area
  ),
  p23 = list(
    orig = exposure_p23_orig,
    icar = exposure_p23_icar,
    idw  = exposure_p23_idw,
    area = exposure_p23_area
  )
)

# ── 4. 데이터 생성 함수 수정 (outcome별 노출 자동 선택) ─────────
make_combined_data_v2 <- function(sex, period_combo, exp_name, data_sf) {
  
  outcome <- make_combined_outcome(sex, data_sf)
  if (is.null(outcome)) return(NULL)
  
  obs_col <- paste0("obs_", period_combo)
  exp_col <- paste0("exp_", period_combo)
  
  # outcome에 맞는 노출 자동 선택
  exp_df <- exposure_by_outcome[[period_combo]][[exp_name]]
  
  outcome %>%
    select(SIG_CD,
           obs = all_of(obs_col),
           exp = all_of(exp_col)) %>%
    left_join(exp_df, by = "SIG_CD") %>%
    mutate(area_id = as.integer(factor(SIG_CD)))
}

# 테스트
cat("\n=== 데이터 생성 테스트 ===\n")
test1 <- make_combined_data_v2("F", "p12", "orig", shp)
test2 <- make_combined_data_v2("F", "p23", "area", shp)
cat("p12 orig - 행 수:", nrow(test1),
    " | NA:", sum(is.na(test1$log_prtr)), "\n")
cat("p23 area - 행 수:", nrow(test2),
    " | NA:", sum(is.na(test2$log_prtr)), "\n")

# ── 5. 전체 루프 실행 ─────────────────────────────────────────
# 2 outcome × 3 성별 × 4 노출 = 24개 모델
period_combos <- c("p12", "p23")
period_labels <- list(p12 = "2001~2009 (p1+p2)",
                      p23 = "2004~2013 (p2+p3)")
exp_names     <- c("orig","icar","idw","area")
sexes         <- c("M","F","T")

results_combined <- list()
total <- length(period_combos) * length(sexes) * length(exp_names)
count <- 0

cat("\n============================================================\n")
cat("갑상선암 합산 분석 v2 (총", total, "개 모델)\n")
cat("============================================================\n")

for (pc in period_combos) {
  for (sex in sexes) {
    for (exp_name in exp_names) {
      
      count <- count + 1
      key   <- paste0("thyroid_", pc, "_", sex, "_", exp_name)
      cat(sprintf("\n[%d/%d] %s  [노출: %s]\n",
                  count, total, key, period_labels[[pc]]))
      
      dat <- make_combined_data_v2(sex, pc, exp_name, shp)
      if (is.null(dat)) next
      if (sum(dat$obs, na.rm = TRUE) == 0) {
        cat("  → obs 모두 0, 건너뜀\n"); next
      }
      
      tryCatch({
        results_combined[[key]] <- run_cs_bym2(dat)
        cat(sprintf("  ✓ DIC: %.2f  WAIC: %.2f\n",
                    results_combined[[key]]$dic$dic,
                    results_combined[[key]]$waic$waic))
      }, error = function(e) cat("  ✗ 오류:", e$message, "\n"))
    }
  }
}

# ── 6. 결과 추출 ─────────────────────────────────────────────
summary_combined <- map_dfr(names(results_combined), function(key) {
  res   <- results_combined[[key]]
  parts <- str_split(key, "_")[[1]]
  pc    <- parts[2]   # p12 or p23
  sex   <- parts[3]
  exp_nm <- parts[4]
  
  res$summary.fixed %>%
    tibble::rownames_to_column("term") %>%
    mutate(
      cancer       = "thyroid",
      outcome      = pc,
      prtr_years   = ifelse(pc == "p12", "2001-2009", "2004-2013"),
      sex          = sex,
      exposure     = exp_nm,
      DIC          = res$dic$dic,
      WAIC         = res$waic$waic
    ) %>%
    select(cancer, outcome, prtr_years, sex, exposure, term,
           mean, sd, `0.025quant`, `0.5quant`, `0.975quant`,
           DIC, WAIC)
})

summary_prtr <- summary_combined %>%
  filter(term == "log_prtr") %>%
  mutate(sig = ifelse(`0.025quant` > 0 | `0.975quant` < 0, "***", "")) %>%
  arrange(outcome, sex, exposure)

# 콘솔 출력
cat("\n=== 최종 결과 요약 ===\n")
cat(sprintf("%-4s %-10s %-4s %-6s %9s %9s %9s %9s %5s\n",
            "out","prtr_years","sex","exp",
            "mean","2.5%","97.5%","DIC","sig"))
cat(strrep("-", 68), "\n")
for (i in 1:nrow(summary_prtr)) {
  r <- summary_prtr[i,]
  cat(sprintf("%-4s %-10s %-4s %-6s %9.4f %9.4f %9.4f %9.1f %5s\n",
              r$outcome, r$prtr_years, r$sex, r$exposure,
              r$mean, r$`0.025quant`, r$`0.975quant`,
              r$DIC, r$sig))
}

# ── 7. 저장 ──────────────────────────────────────────────────
write_xlsx(
  list(
    결과요약     = summary_prtr,
    전체결과     = summary_combined
  ),
  "thyroid_combined_period_v2_results.xlsx"
)
saveRDS(results_combined, "thyroid_combined_period_v2_results.rds")

cat("\n✓ 완료\n")
cat("  - thyroid_combined_period_v2_results.xlsx\n")
cat("  - thyroid_combined_period_v2_results.rds\n")