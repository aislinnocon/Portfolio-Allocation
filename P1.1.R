library(readxl)
library(dplyr)
library(openxlsx)
library(quantmod)
library(PerformanceAnalytics)
library(CVXR)
library(tidyr)

#################################################################################
# Part 1: Clean & Prepare Data 
#################################################################################
nareit <- read_excel(
  "C:/Users/aisli/OneDrive/Documents/CFRM/Winter_2025/CFRM 503/Project 1/NARIET_Index_Constituents.xlsx"
)

weekly_from <- as.Date("2023-12-29")
weekly_to  <- as.Date("2025-12-07")
realized_from <- as.Date("2025-12-08")
realized_to   <- as.Date("2026-01-02")
jump_date <- as.Date("2026-01-03")

min_excess_weekly <- 0.0002

nareit <- nareit %>%
  mutate(`Market Capitalization` = as.numeric(`Market Capitalization`),
         first_letter = substr(Name, 1, 1))

remove_symbols <- c("SMA", "MRP", "MKZR", "SILA", "SUNS") 
nareit_filtered <- nareit %>% filter(!Symbol %in% remove_symbols)

full_set <- c("M","N","O","P", "R", "S")
current_set <- c("M","N","O","P")
future_set  <- c("P","R","S")

nareit_filtered <- nareit_filtered %>%
  mutate(
    first_letter = substr(trimws(Name), 1, 1)
  ) %>%
  filter(first_letter %in% full_set) %>%   # <<< removes all other tickers
  mutate(
    in_current = first_letter %in% current_set,
    in_future  = first_letter %in% future_set
  )


# max_marketcap <- nareit_filtered[order(nareit_filtered$`Market Capitalization`, decreasing = TRUE), ]
# write.csv(max_marketcap, file = 'mmc.csv')
tickers <- nareit_filtered$Symbol
#################################################################################
# Part 2: Create Benchmarks
#################################################################################

bm_current <- nareit_filtered %>%
  filter(in_current) %>%
  mutate(w_current = `Market Capitalization` / sum(`Market Capitalization`, na.rm = TRUE)) %>%
  select(Symbol, w_current)

bm_future <- nareit_filtered %>%
  filter(in_future) %>%
  mutate(w_future = `Market Capitalization` / sum(`Market Capitalization`, na.rm = TRUE)) %>%
  select(Symbol, w_future)

bm <- nareit_filtered %>%
  select(Name, Symbol, `Market Capitalization`, in_current, in_future) %>%
  left_join(bm_current, by="Symbol") %>%
  left_join(bm_future,  by="Symbol") %>%
  mutate(
    w_current = tidyr::replace_na(w_current, 0),
    w_future  = tidyr::replace_na(w_future, 0)
  )

#################################################################################
# Part 3: Collect adjusted weekly returns and align with benchmarks
#################################################################################

prices <- do.call(merge, lapply(tickers, function(sym)
  Ad(getSymbols(sym, src="yahoo", from=weekly_from, to=weekly_to, auto.assign=FALSE))
))

weekly_prices <- prices[endpoints(prices, "weeks"), ]

nreturns_weekly <- na.omit(Return.calculate(weekly_prices, method = "discrete"))
colnames(nreturns_weekly) <- sub("\\.Adjusted$", "", colnames(nreturns_weekly))
tickers_ok <- colnames(nreturns_weekly)
bm_aligned <- bm %>%
  filter(Symbol %in% tickers_ok) %>%
  arrange(match(Symbol, tickers_ok))

future_idx <- which(bm_aligned$in_future)   # indices of P/R/S names in the aligned universe
stopifnot(length(future_idx) > 0)

future_only_idx <- which(bm_aligned$in_future & !bm_aligned$in_current)
stopifnot(length(future_only_idx) > 0)

#################################################################################
# Part 4: Create Optimization Problem
#################################################################################

wC <- bm_aligned$w_current
wF <- bm_aligned$w_future

wC <- wC / sum(wC)
wF <- wF / sum(wF)

R <- na.omit(nreturns_weekly)
mu <- colMeans(R)
Sigma <- cov(R)
p <- length(mu)

alphas <- c(wk4=1.0, wk3=0.8, wk2=0.6, wk1=0.3, wk0=0.0)

solve_one <- function(alpha){
  b <- alpha * wC + (1 - alpha) * wF
  w <- Variable(p)
  
  constraints <- list(
    sum(w) == 1,
    w >= 0,
    t(mu) %*% (w - b) >= min_excess_weekly
  )
  if (alpha == 1.0) constraints <- c(constraints, list(w[future_only_idx] == 0))
  
  prob <- Problem(Minimize(quad_form(w - b, Sigma)), constraints)
  res <- solve(prob)
  
  w_hat <- as.numeric(res$getValue(w))
  
  # clamp tiny numerical negatives (solver tolerance) + renormalize
  w_hat[w_hat < 1e-10] <- 0
  w_hat <- w_hat / sum(w_hat)
  
  te_blend <- sqrt(as.numeric(t(w_hat - b ) %*% Sigma %*% (w_hat - b )))
  te_curr  <- sqrt(as.numeric(t(w_hat - wC) %*% Sigma %*% (w_hat - wC)))
  te_fut   <- sqrt(as.numeric(t(w_hat - wF) %*% Sigma %*% (w_hat - wF)))
  
  ex_blend <- as.numeric(t(mu) %*% (w_hat - b ))
  ex_curr  <- as.numeric(t(mu) %*% (w_hat - wC))
  ex_fut   <- as.numeric(t(mu) %*% (w_hat - wF))
  
  list(
    status = res$status,
    w = w_hat,
    te_blend = te_blend,
    te_current = te_curr,
    te_future = te_fut,
    ex_blend = ex_blend,
    ex_current = ex_curr,
    ex_future = ex_fut
  )
}


sols <- lapply(alphas[names(alphas) != "wk0"], solve_one)
b0 <- wF
w0 <- wF


te0_blend <- sqrt(as.numeric(t(w0 - b0) %*% Sigma %*% (w0 - b0)))   
te0_curr  <- sqrt(as.numeric(t(w0 - wC) %*% Sigma %*% (w0 - wC)))
te0_fut   <- sqrt(as.numeric(t(w0 - wF) %*% Sigma %*% (w0 - wF)))   

ex0_blend <- as.numeric(t(mu) %*% (w0 - b0))                        
ex0_curr  <- as.numeric(t(mu) %*% (w0 - wC))
ex0_fut   <- as.numeric(t(mu) %*% (w0 - wF))                        

sols[["wk0"]] <- list(
  status = "set_to_future_benchmark",
  w = w0,
  te_blend = te0_blend,
  te_current = te0_curr,
  te_future = te0_fut,
  ex_blend = ex0_blend,
  ex_current = ex0_curr,
  ex_future = ex0_fut
)

#################################################################################
# Part 5: Organize and print out data
#################################################################################

weights_table <- data.frame(
  Symbol = bm_aligned$Symbol,
  Name   = bm_aligned$Name
)

for (nm in names(alphas)) {
  weights_table[[nm]] <- sols[[nm]]$w
}

write.csv(weights_table, "optimal_weights_5_timepoints.csv", row.names = FALSE)
openxlsx::write.xlsx(weights_table, "optimal_weights_5_timepoints.xlsx", rowNames = FALSE)

stats_table <- data.frame(
  timepoint = names(alphas),
  alpha_current = as.numeric(alphas),
  status = sapply(sols[names(alphas)], `[[`, "status"),
  te_blended = sapply(sols[names(alphas)], `[[`, "te_blend"),
  te_current = sapply(sols[names(alphas)], `[[`, "te_current"),
  te_future  = sapply(sols[names(alphas)], `[[`, "te_future"),
  ex_blended = sapply(sols[names(alphas)], `[[`, "ex_blend"),
  ex_current = sapply(sols[names(alphas)], `[[`, "ex_current"),
  ex_future  = sapply(sols[names(alphas)], `[[`, "ex_future")
)

write.csv(stats_table, "expected_TE_excess_5_timepoints.csv", row.names = FALSE)
sapply(sols[names(alphas)], function(x) min(x$w))
stats_table
asset_sd_weekly <- apply(R, 2, sd)


# top 10 most allocated REITs 
week_cols <- grep("^wk", names(weights_table), value = TRUE)

top10_table <- weights_table %>%
  select(Symbol, Name, all_of(week_cols)) %>%
  pivot_longer(cols = all_of(week_cols),
               names_to = "week",
               values_to = "weight") %>%
  group_by(week) %>%
  arrange(desc(weight), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  select(week, rank, Symbol, Name, weight)

wb <- createWorkbook()
addWorksheet(wb, "Top10_Long")
writeData(wb, "Top10_Long", top10_table)

saveWorkbook(wb, "top10_holdings_each_week.xlsx", overwrite = TRUE)


# Prints out means & sds for weekly returns
asset_stats <- data.frame(
  Symbol = colnames(nreturns_weekly),
  Mean_Weekly_Return = colMeans(nreturns_weekly, na.rm = TRUE),
  SD_Weekly_Return   = apply(nreturns_weekly, 2, sd, na.rm = TRUE)
)
asset_stats <- asset_stats %>%
  arrange(desc(Mean_Weekly_Return))

write.csv(asset_stats,"asststats.csv")

# Comparing the Benchmark Portfolios
mu_current <- as.numeric(t(mu) %*% wC)
mu_future  <- as.numeric(t(mu) %*% wF)

mu_current
mu_future
ret_current <- Return.portfolio(R, weights = wC)
ret_future  <- Return.portfolio(R, weights = wF)

mean(ret_current)
mean(ret_future)

rets <- cbind(
  "Current Benchmark" = ret_current,
  "Future Benchmark"  = ret_future
)
chart.CumReturns(
  rets,
  wealth.index = TRUE,
  colorset = c("aquamarine", "magenta"),
  legend.loc = "topleft",
  legend.labels = c("Current Benchmark", "Future Benchmark"),
  main = "Current vs Future Benchmark Performance"
)

# daily realized returns & tracking error for blended and actual benchmarks
prices_realized <- do.call(merge, lapply(tickers, function(sym)
  Ad(getSymbols(sym, src="yahoo",
                from = realized_from,
                to   = realized_to,
                auto.assign = FALSE))
))

R_daily <- na.omit(Return.calculate(prices_realized, method = "discrete"))
colnames(R_daily) <- sub("\\.Adjusted$", "", colnames(R_daily))

week_map <- function(date) {
  if (date < as.Date("2025-12-13")) return("wk4")
  if (date < as.Date("2025-12-20")) return("wk3")
  if (date < as.Date("2025-12-27")) return("wk2")
  if (date < as.Date("2026-01-03")) return("wk1")
  return("wk0")
}

weeks_realized <- sapply(index(R_daily), week_map)


alphas <- c(wk4=1.0, wk3=0.8, wk2=0.6, wk1=0.3, wk0=0.0)

blended_weights <- lapply(names(alphas), function(wk) {
  alpha <- alphas[wk]
  alpha * wC + (1 - alpha) * wF
})
names(blended_weights) <- names(alphas)

excess_blended <- c()
excess_actual  <- c()

for (i in 1:nrow(R_daily)) {
  wk <- weeks_realized[i]
  r  <- as.numeric(R_daily[i, ])
  
  w_p <- weights_table[[wk]]
  w_b_blend <- blended_weights[[wk]]
  
  w_b_actual <- if (index(R_daily)[i] < as.Date("2026-01-03")) wC else wF
  
  rp <- sum(w_p * r)
  rb_blend <- sum(w_b_blend * r)
  rb_actual <- sum(w_b_actual * r)
  
  excess_blended <- c(excess_blended, rp - rb_blend)
  excess_actual  <- c(excess_actual,  rp - rb_actual)
}

results <- data.frame(
  Benchmark = c("Blended", "Actual"),
  Avg_Excess_Return = c(mean(excess_blended), mean(excess_actual)),
  Tracking_Error = c(sd(excess_blended), sd(excess_actual))
)
results
write.csv(results, "res.csv")














