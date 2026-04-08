# ============================================================
# 분석2: Period3 단면 Adjusted Model
# Outcome: 갑상선암(thyroid), 다발골수종(myeloma)
# 노출: orig / ICAR / IDW / area_corrected (log_prtr)
# Lag: lag5 / lag10 / lag15
# 공변량: sex_ratio, lowinc, pop_65over (표준화 적용)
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
# 0. 데이터 로드 (기존과 동일)
# ============================================================
shp    <- readRDS("shp_final_eng_v2.rds")
shp_df <- shp %>% st_drop_geometry()
shp    <- shp %>% mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)
shp_df <- shp %>% st_drop_geometry()

g       <- inla.read.graph("map.adj")
n_area  <- nrow(shp)   # 229

# ============================================================
# 1. 공변량 표준화
#    - sex_ratio, lowinc, pop_65over
#    - 모델 내 scale 일치 및 수렴 안정성을 위해 z-score 표준화
# ============================================================
covariates_raw <- shp_df %>%
  select(SIG_CD, sex_ratio, lowinc, pop_65over)

covariates <- covariates_raw %>%
  mutate(
    z_sex_ratio  = as.numeric(scale(sex_ratio)),
    z_lowinc     = as.numeric(scale(lowinc)),
    z_pop_65over = as.numeric(scale(pop_65over))
  ) %>%
  select(SIG_CD, z_sex_ratio, z_lowinc, z_pop_65over)

cat("=== 공변량 표준화 확인 ===\n")
summary(covariates[, -1])

# ============================================================
# 2. PRTR 노출 변수 4종 생성 (기존과 동일)
# ============================================================
raw_all <- shp_df %>%
  mutate(
    raw_p1    = rowMeans(select(., prtr_2001, prtr_2002, prtr_2003), na.rm = TRUE),
    raw_p2    = rowMeans(select(., prtr_2004, prtr_2005, prtr_2006,
                                prtr_2007, prtr_2008), na.rm = TRUE),
    raw_p3    = rowMeans(select(., prtr_2009, prtr_2010, prtr_2011,
                                prtr_2012, prtr_2013), na.rm = TRUE),
    raw_lag5  = raw_p3,
    raw_lag10 = raw_p2,
    raw_lag15 = raw_p1
  ) %>%
  mutate(area_km2 = shp_df$area_km2) %>%
  select(SIG_CD, area_km2, raw_p1, raw_p2, raw_p3,
         raw_lag5, raw_lag10, raw_lag15)

# ── ICAR smoothing 함수 ──────────────────────────────────────
run_icar_smooth <- function(prtr_vec, graph) {
  dat_s <- data.frame(y = prtr_vec, area_id = seq_along(prtr_vec))
  res <- inla(
    y ~ 1 + f(area_id, model = "besag", graph = graph,
              hyper = list(prec = list(prior = "pc.prec", param = c(1, 0.01))),
              scale.model = TRUE),
    family            = "gaussian",
    data              = dat_s,
    control.compute   = list(dic = FALSE, waic = FALSE),
    control.predictor = list(compute = TRUE),
    verbose           = FALSE
  )
  return(res$summary.fitted.values$mean)
}

# ── IDW smoothing 함수 ───────────────────────────────────────
run_idw_smooth <- function(prtr_vec, shp_sf, power = 2) {
  coords <- st_centroid(shp_sf) %>% st_coordinates()
  n      <- nrow(coords)
  smoothed <- numeric(n)
  for (i in 1:n) {
    dist_i        <- sqrt((coords[,1] - coords[i,1])^2 +
                            (coords[,2] - coords[i,2])^2)
    dist_i[i]     <- NA
    dist_i[dist_i < 1] <- 1
    w             <- 1 / (dist_i ^ power)
    w[is.na(w)]   <- 0
    w_self        <- max(w, na.rm = TRUE) * 2
    smoothed[i]   <- sum(c(w, w_self) * c(prtr_vec, prtr_vec[i]), na.rm = TRUE) /
      sum(c(w, w_self), na.rm = TRUE)
  }
  return(smoothed)
}

# ── 4종 노출 변수 생성 ───────────────────────────────────────
exposure_orig <- raw_all %>%
  mutate(
    orig_lag5  = log(raw_lag5  + 1),
    orig_lag10 = log(raw_lag10 + 1),
    orig_lag15 = log(raw_lag15 + 1)
  ) %>%
  select(SIG_CD, orig_lag5, orig_lag10, orig_lag15)

exposure_area <- raw_all %>%
  mutate(
    area_lag5  = log(raw_lag5  / area_km2 + 1),
    area_lag10 = log(raw_lag10 / area_km2 + 1),
    area_lag15 = log(raw_lag15 / area_km2 + 1)
  ) %>%
  select(SIG_CD, area_lag5, area_lag10, area_lag15)

cat("\n=== ICAR / IDW Smoothing 실행 중 ===\n")
exposure_icar <- raw_all %>% select(SIG_CD)
exposure_idw  <- raw_all %>% select(SIG_CD)

for (lag in c("lag5", "lag10", "lag15")) {
  raw_col <- paste0("raw_", lag)
  cat(sprintf("  %s smoothing...\n", raw_col))
  sm_icar <- run_icar_smooth(raw_all[[raw_col]], g)
  sm_idw  <- run_idw_smooth(raw_all[[raw_col]], shp)
  exposure_icar[[paste0("icar_", lag)]] <- log(pmax(sm_icar, 0) + 1)
  exposure_idw[[paste0("idw_",  lag)]] <- log(sm_idw + 1)
}
cat("✓ 노출 변수 4종 생성 완료\n")

# 노출 목록
exposure_list <- list(
  orig = list(df = exposure_orig, prefix = "orig_"),
  icar = list(df = exposure_icar, prefix = "icar_"),
  idw  = list(df = exposure_idw,  prefix = "idw_"),
  area = list(df = exposure_area, prefix = "area_")
)

# ============================================================
# 3. 분석 대상 암종 정의
# ============================================================
cancers <- c("thyroid", "myeloma")
sexes   <- c("M", "F", "T")
lags    <- c("lag5", "lag10", "lag15")

# ============================================================
# 4. 데이터 생성 함수 (공변량 포함)
# ============================================================
make_p3_data_adj <- function(cancer, sex, lag_suffix,
                             exposure_df, exp_prefix) {
  obs_col  <- paste0("p3_", cancer, "_", sex, "_obs")
  exp_col  <- paste0("p3_", cancer, "_", sex, "_exp")
  prtr_col <- paste0(exp_prefix, lag_suffix)
  
  # 성별에 따라 존재하지 않는 컬럼 처리
  # (예: testis는 F 없음, ovary/cervix/uterus는 M 없음 등)
  if (!obs_col %in% names(shp_df)) {
    return(NULL)
  }
  
  dat <- shp_df %>%
    select(SIG_CD,
           obs = all_of(obs_col),
           exp = all_of(exp_col)) %>%
    left_join(
      exposure_df %>% select(SIG_CD, log_prtr = all_of(prtr_col)),
      by = "SIG_CD"
    ) %>%
    left_join(covariates, by = "SIG_CD") %>%   # ← 공변량 결합
    mutate(area_id = as.integer(factor(SIG_CD)))
  
  return(dat)
}

# ============================================================
# 5. INLA 모델: 단면 BYM2 + 공변량 (Adjusted)
# ============================================================
run_cs_bym2_adj <- function(dat) {
  inla(
    obs ~ 1 + log_prtr +
      z_sex_ratio + z_lowinc + z_pop_65over +   # ← 공변량 추가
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
# 6. 전체 루프 실행
#    암종(2) × 성별(3) × 노출(4) × lag(3) = 72개 모델
# ============================================================
results_adj <- list()
total <- length(cancers) * length(sexes) * length(exposure_list) * length(lags)
count <- 0

cat("\n============================================================\n")
cat("분석2 Adjusted Model (총", total, "개 모델)\n")
cat("공변량: z_sex_ratio, z_lowinc, z_pop_65over\n")
cat("============================================================\n")

for (cancer in cancers) {
  for (sex in sexes) {
    for (exp_name in names(exposure_list)) {
      for (lag in lags) {
        
        count <- count + 1
        key   <- paste0(cancer, "_", sex, "_", exp_name, "_", lag)
        cat(sprintf("\n[%d/%d] %s\n", count, total, key))
        
        dat <- make_p3_data_adj(
          cancer, sex, lag,
          exposure_list[[exp_name]]$df,
          exposure_list[[exp_name]]$prefix
        )
        
        if (is.null(dat)) {
          cat("  → 컬럼 없음, 건너뜀\n"); next
        }
        if (sum(dat$obs, na.rm = TRUE) == 0) {
          cat("  → obs 모두 0, 건너뜀\n"); next
        }
        if (any(is.na(dat$log_prtr)) || any(is.na(dat$z_sex_ratio))) {
          cat("  → NA 포함, 건너뜀\n"); next
        }
        
        tryCatch({
          results_adj[[key]] <- run_cs_bym2_adj(dat)
          cat(sprintf("  ✓ DIC: %.2f  WAIC: %.2f\n",
                      results_adj[[key]]$dic$dic,
                      results_adj[[key]]$waic$waic))
        }, error = function(e) {
          cat("  ✗ 오류:", e$message, "\n")
        })
      }
    }
  }
}

# ============================================================
# 7. 결과 추출
# ============================================================
extract_adj_res <- function(res_list) {
  map_dfr(names(res_list), function(key) {
    res   <- res_list[[key]]
    parts <- str_split(key, "_")[[1]]
    # key 구조: cancer_sex_expname_lagN
    # thyroid / myeloma 처리 (단어 수 다름 없음 - 모두 단일 단어)
    cancer  <- parts[1]
    sex     <- parts[2]
    exp_nm  <- parts[3]
    lag     <- parts[4]
    
    res$summary.fixed %>%
      tibble::rownames_to_column("term") %>%
      mutate(
        cancer   = cancer,
        sex      = sex,
        exposure = exp_nm,
        lag      = lag,
        model    = "adjusted",
        DIC      = res$dic$dic,
        WAIC     = res$waic$waic
      ) %>%
      select(cancer, sex, exposure, lag, model, term,
             mean, sd,
             `0.025quant`, `0.5quant`, `0.975quant`,
             DIC, WAIC)
  })
}

summary_adj_full <- extract_adj_res(results_adj)

# ── log_prtr 계수만 별도 요약 ────────────────────────────────
summary_adj_prtr <- summary_adj_full %>%
  filter(term == "log_prtr") %>%
  mutate(
    sig = ifelse(`0.025quant` > 0 | `0.975quant` < 0, "***", ""),
    RR_mean  = exp(mean),
    RR_lower = exp(`0.025quant`),
    RR_upper = exp(`0.975quant`)
  ) %>%
  arrange(cancer, sex, exposure, lag)

# ── 공변량 계수 요약 ─────────────────────────────────────────
summary_adj_cov <- summary_adj_full %>%
  filter(term %in% c("z_sex_ratio", "z_lowinc", "z_pop_65over")) %>%
  mutate(
    sig      = ifelse(`0.025quant` > 0 | `0.975quant` < 0, "***", ""),
    RR_mean  = exp(mean),
    RR_lower = exp(`0.025quant`),
    RR_upper = exp(`0.975quant`)
  ) %>%
  arrange(cancer, sex, exposure, lag, term)

# ── 콘솔 출력 ────────────────────────────────────────────────
cat("\n=== Adjusted Model 결과 (log_prtr 계수) ===\n")
cat(sprintf("%-10s %-4s %-6s %-6s %9s %9s %9s %8s %8s %8s %5s\n",
            "cancer","sex","exp","lag",
            "mean","2.5%","97.5%",
            "RR","RR_low","RR_up","sig"))
cat(strrep("-", 90), "\n")
for (i in 1:nrow(summary_adj_prtr)) {
  r <- summary_adj_prtr[i, ]
  cat(sprintf("%-10s %-4s %-6s %-6s %9.4f %9.4f %9.4f %8.3f %8.3f %8.3f %5s\n",
              r$cancer, r$sex, r$exposure, r$lag,
              r$mean, r$`0.025quant`, r$`0.975quant`,
              r$RR_mean, r$RR_lower, r$RR_upper,
              r$sig))
}

# ============================================================
# 8. 저장
# ============================================================
write_xlsx(
  list(
    PRTR계수_요약  = summary_adj_prtr,
    공변량계수_요약 = summary_adj_cov,
    전체고정효과   = summary_adj_full
  ),
  "analysis2_adjusted_results.xlsx"
)

saveRDS(results_adj, "analysis2_adjusted_results.rds")

cat("\n✓ 완료\n")
cat("  총 완료 모델 수:", length(results_adj), "/", total, "\n")
cat("  - analysis2_adjusted_results.xlsx (시트 3개)\n")
cat("    · PRTR계수_요약  : log_prtr 계수 + RR + 유의성\n")
cat("    · 공변량계수_요약: 3개 공변량 계수\n")
cat("    · 전체고정효과   : 전체 fixed effects\n")
cat("  - analysis2_adjusted_results.rds\n")