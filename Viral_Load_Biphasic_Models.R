############################################################
# Libraries and setup
############################################################

library(ushr)
library(rjags)
library(runjags)
library(ggplot2)
library(coda)
library(dplyr)
library(grid)
library(gridExtra)
library(pbivnorm)
library(loo)
library(parallel)
library(mvtnorm)
library(tidyr)
library(xtable)
library(DHARMa)

NumCores <- detectCores(logical = FALSE)
set.seed(2025)

############################################################
# Data preparation (ACTG315)
############################################################

Actg315 <- actg315raw

Actg315$RNA <- 10^(Actg315$log10.RNA)
Actg315$Threshold <- ifelse(Actg315$RNA <= 100, 0, 1)
Actg315$Log10RNAcens <- ifelse(Actg315$RNA <= 100, 2, Actg315$log10.RNA)
Actg315$Month <- Actg315$Day/30

NumPatients <- length(unique(Actg315$Patid))

############################################################
# Plot observed log10 RNA trajectories
############################################################

ThemeProfile <- theme(
  text = element_text(size = 21),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  axis.line = element_line(color = "black"),
  plot.title = element_blank(),
  legend.position = "none"
)

MyColors <- colorRampPalette(c(
  "#101820",
  "#2a4b7c",
  "#5da9e9",
  "#a3cbe1",
  "#f7b267",
  "#9b4f96"
))(NumPatients)

RNAPlot <- ggplot(
  Actg315,
  aes(Month, Log10RNAcens, group = Patid, colour = factor(Patid))
) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = MyColors) +
  scale_x_continuous(
    breaks = seq(0, 6, by = 1),
    limits = c(0, max(Actg315$Month, na.rm = TRUE))
  ) +
  labs(
    x = "Months since baseline",
    y = expression(log[10] ~ RNA ~ copies/mL)
  ) +
  ThemeProfile

pdf("ACTG315_Viral_Load.pdf", width = 8.4, height = 7.2)
print(RNAPlot)
dev.off()

############################################################
# Descriptive summaries for the motivation section
############################################################

ObsPerSubject <- as.integer(table(Actg315$Patid))

OverallSummary <- data.frame(
  NumSubjects = NumPatients,
  NumObservations = nrow(Actg315),
  ObsPerSubjectMedian = median(ObsPerSubject),
  ObsPerSubjectMin = min(ObsPerSubject),
  ObsPerSubjectMax = max(ObsPerSubject),
  FollowUpDaysMax = max(Actg315$Day, na.rm = TRUE),
  FollowUpMonthsMax = max(Actg315$Month, na.rm = TRUE),
  PercentCensored = 100*mean(Actg315$Threshold == 0)
)

write.csv(OverallSummary, "ACTG315_OverallSummary.csv", row.names = FALSE)

############################################################
# Censoring by nominal visit
############################################################

VisitDays <- c(0, 2, 7, 10, 14, 21, 28, 56, 84, 168, 196)

NearestVisitDay <- function(DayValue, VisitDaysVec) {
  VisitDaysVec[which.min(abs(VisitDaysVec - DayValue))]
}

Actg315$NominalDay <- vapply(
  Actg315$Day,
  NearestVisitDay,
  numeric(1),
  VisitDaysVec = VisitDays
)
Actg315$NominalMonth <- Actg315$NominalDay/30

VisitCensorSummary <- Actg315 %>%
  group_by(NominalDay, NominalMonth) %>%
  summarise(
    NumObs = n(),
    NumCensored = sum(Threshold == 0),
    PercentCensored = 100*mean(Threshold == 0),
    .groups = "drop"
  ) %>%
  arrange(NominalDay)

write.csv(VisitCensorSummary, "ACTG315_CensoringByVisit.csv", row.names = FALSE)

VisitCensorLatex <- xtable(VisitCensorSummary, digits = c(0, 0, 2, 0, 0, 1))
print(VisitCensorLatex, file = "ACTG315_CensoringByVisit.tex", include.rownames = FALSE)

############################################################
# Subject-level broken-stick fits (descriptive motivation)
############################################################

FitSubjectBrokenStick <- function(SubjectData, TauGrid, MinPoints = 5) {
  SubjectData <- SubjectData[order(SubjectData$Month), ]
  
  FitData <- SubjectData[SubjectData$Threshold == 1, ]
  if (nrow(FitData) < MinPoints) {
    FitData <- SubjectData
  }
  if (nrow(FitData) < MinPoints) {
    return(data.frame(
      Patid = SubjectData$Patid[1],
      NumUsed = nrow(FitData),
      TauHat = NA_real_,
      EarlySlopeHat = NA_real_,
      LateSlopeHat = NA_real_,
      SseHat = NA_real_
    ))
  }
  
  YVec <- FitData$Log10RNAcens
  TVec <- FitData$Month
  
  SseVec <- rep(NA_real_, length(TauGrid))
  CoefMat <- matrix(NA_real_, nrow = length(TauGrid), ncol = 3)
  
  for (g in seq_along(TauGrid)) {
    Tau <- TauGrid[g]
    XHinge <- pmax(TVec - Tau, 0)
    
    Fit <- try(lm(YVec ~ TVec + XHinge), silent = TRUE)
    if (!inherits(Fit, "try-error")) {
      Res <- residuals(Fit)
      SseVec[g] <- sum(Res^2)
      CoefMat[g, ] <- coef(Fit)[c(1, 2, 3)]
    }
  }
  
  if (all(is.na(SseVec))) {
    return(data.frame(
      Patid = SubjectData$Patid[1],
      NumUsed = nrow(FitData),
      TauHat = NA_real_,
      EarlySlopeHat = NA_real_,
      LateSlopeHat = NA_real_,
      SseHat = NA_real_
    ))
  }
  
  BestIdx <- which.min(SseVec)
  BestTau <- TauGrid[BestIdx]
  BestCoefs <- CoefMat[BestIdx, ]
  
  EarlySlope <- BestCoefs[2]
  LateSlope <- BestCoefs[2] + BestCoefs[3]
  
  data.frame(
    Patid = SubjectData$Patid[1],
    NumUsed = nrow(FitData),
    TauHat = BestTau,
    EarlySlopeHat = EarlySlope,
    LateSlopeHat = LateSlope,
    SseHat = SseVec[BestIdx]
  )
}

ComputeTransitionWidth <- function(SubjectData, MinSlopes = 4) {
  SubjectData <- SubjectData[order(SubjectData$Month), ]
  YVec <- SubjectData$Log10RNAcens
  TVec <- SubjectData$Month
  
  DT <- diff(TVec)
  DY <- diff(YVec)
  
  LocalSlope <- DY/DT
  MidTime <- 0.5*(TVec[-1] + TVec[-length(TVec)])
  
  EarlyPool <- LocalSlope[MidTime <= 0.75]
  LatePool <- LocalSlope[MidTime >= 3.0]
  
  if (length(EarlyPool) < 2) {
    EarlyPool <- head(LocalSlope, 2)
  }
  if (length(LatePool) < 2) {
    LatePool <- tail(LocalSlope, 2)
  }
  
  EarlySlope <- median(EarlyPool, na.rm = TRUE)
  LateSlope <- median(LatePool, na.rm = TRUE)
  
  S20 <- EarlySlope + 0.2*(LateSlope - EarlySlope)
  S80 <- EarlySlope + 0.8*(LateSlope - EarlySlope)
  LowThr <- min(S20, S80)
  HighThr <- max(S20, S80)
  
  InBand <- which(LocalSlope >= LowThr & LocalSlope <= HighThr)
  
  max(MidTime[InBand]) - min(MidTime[InBand])
}

TauGrid <- seq(0.05, 6.0, by = 0.05)

SubjectList <- split(Actg315, Actg315$Patid)

SubjectFits <- bind_rows(lapply(SubjectList, function(Df) {
  FitRow <- FitSubjectBrokenStick(Df, TauGrid = TauGrid, MinPoints = 5)
  WidthHat <- ComputeTransitionWidth(Df, MinSlopes = 4)
  FitRow$TransitionWidthHat <- WidthHat
  FitRow
}))

write.csv(SubjectFits, "ACTG315_SubjectBrokenStickFits.csv", row.names = FALSE)

############################################################
# Summaries for write-up (tau and slopes)
############################################################

SubjectFitsClean <- SubjectFits %>%
  filter(!is.na(TauHat))

TauSummary <- data.frame(
  TauMedian = median(SubjectFitsClean$TauHat),
  TauIqrLow = quantile(SubjectFitsClean$TauHat, 0.25),
  TauIqrHigh = quantile(SubjectFitsClean$TauHat, 0.75),
  TauMin = min(SubjectFitsClean$TauHat),
  TauMax = max(SubjectFitsClean$TauHat)
)

SlopeSummary <- data.frame(
  EarlySlopeMedian = median(SubjectFitsClean$EarlySlopeHat),
  EarlySlopeIqrLow = quantile(SubjectFitsClean$EarlySlopeHat, 0.25),
  EarlySlopeIqrHigh = quantile(SubjectFitsClean$EarlySlopeHat, 0.75),
  LateSlopeMedian = median(SubjectFitsClean$LateSlopeHat),
  LateSlopeIqrLow = quantile(SubjectFitsClean$LateSlopeHat, 0.25),
  LateSlopeIqrHigh = quantile(SubjectFitsClean$LateSlopeHat, 0.75)
)

WidthSummary <- data.frame(
  TransitionWidthMedian = median(SubjectFitsClean$TransitionWidthHat, na.rm = TRUE),
  TransitionWidthIqrLow = quantile(SubjectFitsClean$TransitionWidthHat, 0.25, na.rm = TRUE),
  TransitionWidthIqrHigh = quantile(SubjectFitsClean$TransitionWidthHat, 0.75, na.rm = TRUE)
)

write.csv(TauSummary, "ACTG315_TauSummary.csv", row.names = FALSE)
write.csv(SlopeSummary, "ACTG315_SlopeSummary.csv", row.names = FALSE)
write.csv(WidthSummary, "ACTG315_TransitionWidthSummary.csv", row.names = FALSE)

############################################################
# Plots for supplement or motivation section
############################################################

TauHist <- ggplot(SubjectFitsClean, aes(TauHat)) +
  geom_histogram(binwidth = 0.25, colour = "black", fill = "grey80") +
  labs(x = "Estimated changepoint (months)", y = "Number of subjects") +
  ThemeProfile +
  theme(legend.position = "none")

pdf("ACTG315_TauHat_Hist.pdf", width = 7, height = 6)
print(TauHist)
dev.off()

SlopeScatter <- ggplot(SubjectFitsClean, aes(EarlySlopeHat, LateSlopeHat)) +
  geom_point(size = 2.0, alpha = 0.8) +
  labs(x = "Estimated early slope", y = "Estimated late slope") +
  ThemeProfile

pdf("ACTG315_EarlyVsLateSlope.pdf", width = 7, height = 6)
print(SlopeScatter)
dev.off()

############################################################
# Simple descriptive model comparison
############################################################

Actg315$PatidF <- factor(Actg315$Patid)

ModelSingle <- lm(Log10RNAcens ~ 0 + PatidF + Month, data = Actg315)
AicSingle <- AIC(ModelSingle)

TauGridGlobal <- seq(0.25, 5.5, by = 0.05)

AicTwoSlope <- rep(NA_real_, length(TauGridGlobal))
for (g in seq_along(TauGridGlobal)) {
  Tau <- TauGridGlobal[g]
  ModelTwo <- lm(Log10RNAcens ~ 0 + PatidF + Month + I(pmax(Month - Tau, 0)), data = Actg315)
  AicTwoSlope[g] <- AIC(ModelTwo)
}

BestIdx <- which.min(AicTwoSlope)
BestTauGlobal <- TauGridGlobal[BestIdx]
AicBestTwoSlope <- AicTwoSlope[BestIdx]
DeltaAic <- AicSingle - AicBestTwoSlope

ModelComp <- data.frame(
  Model = c("SingleSlope", "TwoSlopeBestTau"),
  AIC = c(AicSingle, AicBestTwoSlope),
  BestTauMonths = c(NA_real_, BestTauGlobal),
  DeltaAicSingleMinusTwoSlope = c(NA_real_, DeltaAic)
)

write.csv(ModelComp, "ACTG315_ModelComparison_AIC.csv", row.names = FALSE)

############################################################
# JAGS data list
############################################################

IdMap <- match(Actg315$Patid, sort(unique(Actg315$Patid)))
YObs <- Actg315$Log10RNAcens
Censor <- Actg315$Threshold
UpperCens <- rep(2, nrow(Actg315))
OnesVec <- rep(1, nrow(Actg315))
BigC <- 1e6

DataList <- list(
  N = length(unique(Actg315$Patid)),
  Ntotal = nrow(Actg315),
  Id = IdMap,
  Month = Actg315$Month,
  Y = YObs,
  Censor = Censor,
  Upper = UpperCens,
  Ones = OnesVec,
  C = BigC,
  TauMax = 180/30,
  pi = pi
)

# ============================================================
# Conventional bilinear mixed model
# ============================================================

# Model specification (JAGS code)
BilinearJAGSCode <- "
  model {

    for (r in 1:3) {
      L_chol[r, r] ~ dt(0, 0.5, 3)T(0, )
      for (c in 1:(r - 1)) {
        L_chol[r, c] ~ dnorm(0, 0.001)
      }
      for (c in (r + 1):3) {
        L_chol[r, c] <- 0
      }
    }

    for (r in 1:3) {
      for (c in 1:3) {
        Prec_RE[r, c] <- inprod(L_chol[r, 1:3], L_chol[c, 1:3])
      }
    }

    for (j in 1:3) {
      Beta_RE_bar[j] ~ dnorm(0, 0.001)
    }

    Sigma_resid ~ dt(0, 0.5, 3)T(0, )
    Tau_resid <- pow(Sigma_resid, -2)

    Lambda ~ dunif(-1, 1)
    Eps ~ dexp(1)
    NuMinus2 ~ dgamma(2, Eps)
    Nu <- NuMinus2 + 2

    LogC <- loggam((Nu + 1)/2) - 0.5*log(pi*(Nu - 2)) - loggam(Nu/2)
    Cc <- exp(LogC)
    Aconst <- 4*Lambda*Cc*(Nu - 2)/(Nu - 1)
    B2 <- 1 + 3*pow(Lambda, 2) - pow(Aconst, 2)
    Bconst <- sqrt(B2)
    Kfac <- sqrt(Nu/(Nu - 2))
    Knot <- -Aconst/Bconst

    Mu_tau ~ dnorm(0, 0.001)
    Sigma_tau ~ dt(0, 0.5, 3)T(0, )
    Tau_tau <- pow(Sigma_tau, -2)

    for (i in 1:N) {
      v[i, 1:3] ~ dmnorm(Beta_RE_bar[1:3], Prec_RE[,])
      Alpha0[i] <- v[i, 1]
      Beta1[i] <- v[i, 2]
      Beta2[i] <- v[i, 3]
      Tau[i] ~ dnorm(Mu_tau, Tau_tau)T(0, TauMax)
    }

    for (n in 1:Ntotal) {
      Hinge[n] <- max(0, Month[n] - Tau[Id[n]])
      Mu[n] <- Alpha0[Id[n]] + Beta1[Id[n]]*Month[n] + Beta2[Id[n]]*Hinge[n]

      Z[n] <- (Y[n] - Mu[n])/Sigma_resid
      Zup[n] <- (Upper[n] - Mu[n])/Sigma_resid
      Ztilde[n] <- Bconst*Z[n] + Aconst
      ZtildeUp[n] <- Bconst*Zup[n] + Aconst

      Left[n] <- step(Knot - Z[n])
      Right[n] <- 1 - Left[n]
      BaseL[n] <- 1 + pow(Ztilde[n]/(1 - Lambda), 2)/(Nu - 2)
      BaseR[n] <- 1 + pow(Ztilde[n]/(1 + Lambda), 2)/(Nu - 2)
      PartL[n] <- Left[n]*(Bconst*Cc)*pow(BaseL[n], -(Nu + 1)/2)
      PartR[n] <- Right[n]*(Bconst*Cc)*pow(BaseR[n], -(Nu + 1)/2)
      PDFstd[n] <- PartL[n] + PartR[n]
      PDF[n] <- PDFstd[n]/Sigma_resid

      LeftUp[n] <- step(Knot - Zup[n])
      RightUp[n] <- 1 - LeftUp[n]
      tL_up[n] <- (ZtildeUp[n]/(1 - Lambda))*Kfac
      tR_up[n] <- (-ZtildeUp[n]/(1 + Lambda))*Kfac
      CDF_left_up[n] <- (1 - Lambda)*pt(tL_up[n], 0, 1, Nu)
      CDF_right_up[n] <- 1 - (1 + Lambda)*pt(tR_up[n], 0, 1, Nu)
      CDFstd_up[n] <- LeftUp[n]*CDF_left_up[n] + RightUp[n]*CDF_right_up[n]
      CDF[n] <- CDFstd_up[n]

      Like[n] <- pow(PDF[n], Censor[n])*pow(CDF[n], 1 - Censor[n])
      p[n] <- Like[n]/C
      Ones[n] ~ dbern(p[n])
    }
  }
"

# Initial values construction
BilinearBuildInits <- function(Actg315) {
  Ids <- sort(unique(Actg315$Patid))
  N <- length(Ids)
  Alpha0Init <- numeric(N)
  Beta1Init <- numeric(N)
  Beta2Init <- numeric(N)
  
  FitLm <- function(dat) {
    DatUse <- dat[dat$Threshold == 1, ]
    if (nrow(DatUse) < 2) DatUse <- dat
    if (length(unique(DatUse$Month)) < 2) {
      return(c(
        intercept = ifelse(nrow(DatUse) > 0, DatUse$Log10RNAcens[1], 3),
        slope = 0
      ))
    }
    Cf <- coef(lm(Log10RNAcens ~ Month, data = DatUse))
    c(intercept = unname(Cf[1]), slope = unname(Cf[2]))
  }
  
  for (k in seq_len(N)) {
    i <- Ids[k]
    Di <- Actg315[Actg315$Patid == i, c("Month", "Log10RNAcens", "Threshold")]
    Pre <- Di[Di$Month <= 1, , drop = FALSE]
    Post <- Di[Di$Month > 1, , drop = FALSE]
    PreFit <- FitLm(Pre)
    PostFit <- FitLm(Post)
    S1 <- PreFit["slope"]
    S2 <- PostFit["slope"]
    Alpha0Init[k] <- PreFit["intercept"]
    Beta1Init[k] <- S1
    Beta2Init[k] <- S2 - S1
  }
  
  list(
    Alpha0 = Alpha0Init,
    Beta1 = Beta1Init,
    Beta2 = Beta2Init,
    Tau = rep(1, N),
    BetaREBar = c(
      mean(Alpha0Init, na.rm = TRUE),
      mean(Beta1Init, na.rm = TRUE),
      mean(Beta2Init, na.rm = TRUE)
    )
  )
}

BilinearInitsData <- BilinearBuildInits(Actg315)

BilinearInitFun <- function(chain) {
  L <- diag(3)
  L[upper.tri(L)] <- NA
  
  Jitter <- function(x, s = 0.05) {
    ifelse(is.finite(x), x + rnorm(length(x), 0, s), 0)
  }
  
  list(
    v = cbind(
      Jitter(BilinearInitsData$Alpha0, 0.02),
      Jitter(BilinearInitsData$Beta1, 0.02),
      Jitter(BilinearInitsData$Beta2, 0.02)
    ),
    Tau = rep(1, DataList$N),
    Beta_RE_bar = Jitter(BilinearInitsData$BetaREBar, 0.02),
    L_chol = L,
    Sigma_resid = 0.4,
    Lambda = 0,
    NuMinus2 = 6,
    Eps = 1,
    .RNG.name = "base::Wichmann-Hill",
    .RNG.seed = 1000 + chain
  )
}

BilinearParams <- c(
  "Sigma_resid",
  "Beta_RE_bar", "L_chol",
  "Alpha0", "Beta1", "Beta2",
  "Tau", "Mu_tau", "Sigma_tau",
  "Lambda", "Nu"
)

# Run or load JAGS model
BilinearRunModel <- FALSE
BilinearCacheFile <- "Actg315_Bilinear_AlphaIntercept_Jags.rds"
BilinearShouldRun <- BilinearRunModel || !file.exists(BilinearCacheFile)

if (BilinearShouldRun) {
  message(
    if (BilinearRunModel) {
      "[Run] Running model and overwriting cache..."
    } else {
      "[Run] Cache not found. Running model now and creating cache..."
    }
  )
  
  BilinearMcmc <- run.jags(
    model = BilinearJAGSCode,
    data = DataList,
    inits = BilinearInitFun,
    n.chains = NumCores,
    burnin = 25000,
    sample = 4000,
    adapt = 1000,
    thin = 100,
    monitor = BilinearParams,
    method = "parallel"
  )
  
  SumBilinearMcmc <- summary(BilinearMcmc)
  
  saveRDS(
    list(
      BilinearMcmc = BilinearMcmc,
      SumBilinearMcmc = SumBilinearMcmc
    ),
    file = BilinearCacheFile
  )
  
  message("[Run] Saved to: ", normalizePath(BilinearCacheFile, winslash = "/"))
} else {
  message(
    "[Load] Using cached results from: ",
    normalizePath(BilinearCacheFile, winslash = "/")
  )
  
  Cached <- readRDS(BilinearCacheFile)
  
  if (!is.null(Cached$BilinearMcmc)) {
    BilinearMcmc <- Cached$BilinearMcmc
    SumBilinearMcmc <- Cached$SumBilinearMcmc
  } else if (!is.null(Cached$Mcmc)) {
    BilinearMcmc <- Cached$Mcmc
    SumBilinearMcmc <- Cached$SumMcmc
  }
  
  rm(Cached)
}

# Bilinear post-fit utilities

# E[(t - tau)+ | tau ~ TN(mu, sigma^2; L, R)]
BilinearITrunc <- function(t, mu, sigma, L, R) {
  CoreFun <- function(t, mu, sigma, L, R) {
    u <- (L - mu)/sigma
    v <- (R - mu)/sigma
    k <- pnorm(v) - pnorm(u)
    muT <- mu + sigma*(dnorm(u) - dnorm(v))/k
    
    if (t <= L) return(rep(0, length(mu)))
    if (t >= R) return(t - muT)
    
    z <- (t - mu)/sigma
    (t - mu)*(pnorm(z) - pnorm(u))/k +
      sigma*(dnorm(z) - dnorm(u))/k
  }
  
  if (length(t) == 1) {
    return(CoreFun(t, mu, sigma, L, R))
  }
  
  out <- numeric(length(t))
  idxL <- t <= L
  idxR <- t >= R
  idxM <- !(idxL | idxR)
  
  if (any(idxL)) out[idxL] <- 0
  
  if (any(idxR)) {
    u <- (L - mu[idxR])/sigma[idxR]
    v <- (R - mu[idxR])/sigma[idxR]
    k <- pnorm(v) - pnorm(u)
    muT <- mu[idxR] + sigma[idxR]*(dnorm(u) - dnorm(v))/k
    out[idxR] <- t[idxR] - muT
  }
  
  if (any(idxM)) {
    u <- (L - mu[idxM])/sigma[idxM]
    v <- (R - mu[idxM])/sigma[idxM]
    k <- pnorm(v) - pnorm(u)
    z <- (t[idxM] - mu[idxM])/sigma[idxM]
    out[idxM] <- (t[idxM] - mu[idxM])*(pnorm(z) - pnorm(u))/k +
      sigma[idxM]*(dnorm(z) - dnorm(u))/k
  }
  
  out
}

# G*(t) = d/dt E[(t - tau)+] under truncated normal
BilinearITruncPrime <- function(Time, Mu, Sigma, L, R) {
  if (length(Time) == 1) {
    U <- (L - Mu)/Sigma
    V <- (R - Mu)/Sigma
    K <- pnorm(V) - pnorm(U)
    Z <- (Time - Mu)/Sigma
    
    Out <- numeric(length(Mu))
    if (Time <= L) {
      Out[] <- 0
    } else if (Time >= R) {
      Out[] <- 1
    } else {
      Out <- (pnorm(Z) - pnorm(U))/K
    }
    return(Out)
  }
  
  U <- (L - Mu)/Sigma
  V <- (R - Mu)/Sigma
  K <- pnorm(V) - pnorm(U)
  Z <- (Time - Mu)/Sigma
  
  Out <- numeric(length(Time))
  Out[Time <= L] <- 0
  Out[Time >= R] <- 1
  Mid <- Time > L & Time < R
  Out[Mid] <- (pnorm(Z[Mid]) - pnorm(U))/K
  
  Out
}

# Posterior mean of tau under TN(mu, sigma^2; L, R)
BilinearComputeTNMeanTau <- function(MuTau, SigmaTau, L, R) {
  MuTau + SigmaTau*
    (dnorm((L - MuTau)/SigmaTau) - dnorm((R - MuTau)/SigmaTau))/
    (pnorm((R - MuTau)/SigmaTau) - pnorm((L - MuTau)/SigmaTau))
}

# Posterior summary bands
BilinearSummarizeBand <- function(Mat) {
  cbind(
    Mean = apply(Mat, 2, mean),
    Lower = apply(Mat, 2, quantile, 0.025),
    Upper = apply(Mat, 2, quantile, 0.975)
  )
}

# Legend key: ribbon plus line
BilinearLegendKey <- function(data, params, size) {
  grobTree(
    rectGrob(
      gp = gpar(
        fill = alpha(data$fill, data$alpha),
        col = data$colour,
        lwd = data$linewidth*.pt,
        lty = data$linetype
      )
    ),
    linesGrob(
      y = c(0.5, 0.5),
      gp = gpar(
        col = data$colour,
        lwd = data$linewidth*.pt,
        lty = data$linetype
      )
    )
  )
}

# Shared ggplot theme
BilinearBaseTheme <- function() {
  theme_minimal(base_size = 22) +
    theme(
      axis.line = element_line(color = "black", linewidth = 1),
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 18),
      axis.title = element_text(size = 20),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.title = element_text(size = 16, margin = margin(r = 10)),
      legend.text = element_text(size = 14),
      legend.key.width = unit(1.7, "cm"),
      legend.key.height = unit(1.7, "cm"),
      plot.margin = margin(t = 10, r = 20, b = 0, l = 20),
      legend.box.margin = margin(t = -20)
    )
}

# Extract posterior draws
BilinearExtract <- function(BilinearMcmc, DataList) {
  ChainsList <- as.mcmc.list(BilinearMcmc)
  Chains <- do.call(rbind, lapply(ChainsList, as.data.frame))
  
  list(
    Chains = Chains,
    Alpha0 = Chains[["Beta_RE_bar[1]"]],
    Beta1 = Chains[["Beta_RE_bar[2]"]],
    Beta2 = Chains[["Beta_RE_bar[3]"]],
    MuTau = Chains[["Mu_tau"]],
    SigmaTau = Chains[["Sigma_tau"]],
    Ltau = 0,
    Rtau = DataList$TauMax
  )
}

# Posterior bands:
#   - Marginal mean mu_marg(t)
#   - Plug-in mean mu_cond(t)
#   - Marginal slope d mu_marg/dt
#   - Plug-in slope d mu_cond/dt
BilinearBands <- function(Extract, Tgrid) {
  with(Extract, {
    # Marginal mean at time t:
    # E[Alpha0 + Beta1*t + Beta2*E[(t - tau)+ | tau]]
    ComputeMarginalMean <- function(t) {
      Alpha0 + Beta1*t + Beta2*BilinearITrunc(t, MuTau, SigmaTau, Ltau, Rtau)
    }
    
    # Marginal slope at time t:
    # Beta1 + Beta2*E[1(t > tau) | tau]
    ComputeMarginalSlope <- function(t) {
      Beta1 + Beta2*BilinearITruncPrime(t, MuTau, SigmaTau, Ltau, Rtau)
    }
    
    # E[tau] for each posterior draw
    MeanTau <- BilinearComputeTNMeanTau(MuTau, SigmaTau, Ltau, Rtau)
    
    # Plug-in mean at time t:
    # Alpha0 + Beta1*t + Beta2*(t - E[tau])+
    ComputePlugInMean <- function(t) {
      Alpha0 + Beta1*t + Beta2*pmax(0, t - MeanTau)
    }
    
    # Plug-in slope at time t:
    # Beta1 + Beta2*1(t > E[tau])
    ComputePlugInSlope <- function(t) {
      Beta1 + Beta2*as.numeric(t > MeanTau)
    }
    
    # Posterior matrices across Tgrid
    MarginalMeanMat <- sapply(Tgrid, ComputeMarginalMean)
    PlugInMeanMat <- sapply(Tgrid, ComputePlugInMean)
    MarginalSlopeMat <- sapply(Tgrid, ComputeMarginalSlope)
    PlugInSlopeMat <- sapply(Tgrid, ComputePlugInSlope)
    
    BandMargMean <- BilinearSummarizeBand(MarginalMeanMat)
    BandPlugMean <- BilinearSummarizeBand(PlugInMeanMat)
    BandMargSlope <- BilinearSummarizeBand(MarginalSlopeMat)
    BandPlugSlope <- BilinearSummarizeBand(PlugInSlopeMat)
    
    list(
      Tgrid = Tgrid,
      BandMargMean = BandMargMean,
      BandPlugMean = BandPlugMean,
      BandMargSlope = BandMargSlope,
      BandPlugSlope = BandPlugSlope,
      MeanTau = MeanTau
    )
  })
}

# Generic plotter for mean or slope
# type = "mean": plot mu_marg(t) vs mu_cond(t)
# type = "slope": plot d mu_marg/dt vs d mu_cond/dt
BilinearPlotBands <- function(Bands,
                              type = c("mean", "slope"),
                              file = "Viral_Load_Bilinear.pdf") {
  type <- match.arg(type)
  
  if (type == "mean") {
    PlotData <- data.frame(
      Time = Bands$Tgrid,
      MeanMarg = Bands$BandMargMean[, "Mean"],
      LowerMarg = Bands$BandMargMean[, "Lower"],
      UpperMarg = Bands$BandMargMean[, "Upper"],
      MeanPlug = Bands$BandPlugMean[, "Mean"],
      LowerPlug = Bands$BandPlugMean[, "Lower"],
      UpperPlug = Bands$BandPlugMean[, "Upper"]
    )
    
    ylabTxt <- expression("Mean "*log[10]*" RNA copies/mL")
    
    LegendBreaks <- c("Conditional", "Marginal")
    LegendLabels <- c(
      "Conditional" = expression(mu[cond*","*1](italic(t))),
      "Marginal" = expression(mu[marg*","*1](italic(t)))
    )
    
    ExtraTheme <- theme()
    
  } else {
    PlotData <- data.frame(
      Time = Bands$Tgrid,
      MeanMarg = Bands$BandMargSlope[, "Mean"],
      LowerMarg = Bands$BandMargSlope[, "Lower"],
      UpperMarg = Bands$BandMargSlope[, "Upper"],
      MeanPlug = Bands$BandPlugSlope[, "Mean"],
      LowerPlug = Bands$BandPlugSlope[, "Lower"],
      UpperPlug = Bands$BandPlugSlope[, "Upper"]
    )
    
    ylabTxt <- expression("Mean rate of change (log"[10]*" RNA copies/mL / mo)")
    
    LegendBreaks <- c("Conditional", "Marginal")
    LegendLabels <- c(
      "Conditional" = expression(
        frac(
          d*mu[cond*","*1](italic(t)),
          d*italic(t)
        )
      ),
      "Marginal" = expression(
        frac(
          d*mu[marg*","*1](italic(t)),
          d*italic(t)
        )
      )
    )
    
    ExtraTheme <- theme(
      axis.title.y = element_text(size = 16)
    )
  }
  
  pdf(file, width = 9, height = 7)
  print(
    ggplot(PlotData, aes(x = Time)) +
      # Marginal band
      geom_ribbon(
        aes(
          ymin = LowerMarg,
          ymax = UpperMarg,
          fill = "Marginal",
          color = "Marginal"
        ),
        alpha = 0.35,
        linewidth = 0.7,
        linetype = "dashed",
        key_glyph = BilinearLegendKey
      ) +
      geom_line(
        aes(y = MeanMarg, color = "Marginal"),
        linewidth = 1.1,
        linetype = "dashed"
      ) +
      # Conditional band
      geom_ribbon(
        aes(
          ymin = LowerPlug,
          ymax = UpperPlug,
          fill = "Conditional",
          color = "Conditional"
        ),
        alpha = 0.25,
        linewidth = 0.7,
        linetype = "solid",
        key_glyph = BilinearLegendKey
      ) +
      geom_line(
        aes(y = MeanPlug, color = "Conditional"),
        linewidth = 1.1,
        linetype = "solid"
      ) +
      scale_color_manual(
        breaks = LegendBreaks,
        values = c(
          "Conditional" = "red",
          "Marginal" = "blue"
        ),
        labels = LegendLabels
      ) +
      scale_fill_manual(
        breaks = LegendBreaks,
        values = c(
          "Conditional" = "salmon",
          "Marginal" = "deepskyblue3"
        ),
        labels = LegendLabels
      ) +
      guides(
        fill = guide_legend(
          title = NULL,
          override.aes = list(
            fill = c(
              alpha("salmon", 0.25),
              alpha("deepskyblue3", 0.35)
            ),
            color = c("red", "blue"),
            linetype = c("solid", "dashed"),
            linewidth = c(0.7, 0.7),
            alpha = c(0.25, 0.35)
          ),
          keywidth = 1.7,
          keyheight = 1.7
        ),
        color = "none"
      ) +
      scale_x_continuous(
        breaks = seq(0, max(PlotData$Time), by = 1)
      ) +
      labs(
        x = "Months since baseline",
        y = ylabTxt
      ) +
      BilinearBaseTheme() +
      ExtraTheme
  )
  dev.off()
  invisible(file)
}

# Posterior distribution of E[tau]
BilinearPlotMeanTau <- function(Bands,
                                file = "Viral_Load_Bilinear_Posterior_Mean_Tau.pdf") {
  DataFrame <- data.frame(MeanTau = Bands$MeanTau)
  
  pdf(file, width = 8, height = 5)
  print(
    ggplot(DataFrame, aes(x = MeanTau)) +
      geom_density(
        fill = "steelblue",
        alpha = 0.4,
        color = "steelblue4",
        linewidth = 1
      ) +
      geom_vline(
        aes(xintercept = mean(MeanTau)),
        color = "darkblue",
        linewidth = 1
      ) +
      scale_x_continuous(
        breaks = seq(0, max(DataFrame$MeanTau)*1.05, by = 0.05)
      ) +
      labs(
        x = expression(italic("E")*"("*tau[i*","*1]*")"),
        y = "Density"
      ) +
      BilinearBaseTheme() +
      theme(legend.position = "none")
  )
  dev.off()
  invisible(file)
}

Bilinear <- list()

Bilinear$Extract <- BilinearExtract(
  BilinearMcmc,
  DataList
)

Bilinear$Bands <- BilinearBands(
  Extract = Bilinear$Extract,
  Tgrid = seq(0, 6, by = 0.05)
)

# Mean trajectories (marginal vs conditional)
Bilinear$FigMean <- BilinearPlotBands(
  Bands = Bilinear$Bands,
  type = "mean",
  file = "Viral_Load_Bilinear_Marginal_vs_Conditional_tau.pdf"
)

# Instantaneous slope (marginal vs conditional)
Bilinear$FigSlope <- BilinearPlotBands(
  Bands = Bilinear$Bands,
  type = "slope",
  file = "Viral_Load_Bilinear_Slope_Marginal_vs_Conditional_tau.pdf"
)

# Posterior distribution of E[tau]
Bilinear$FigTau <- BilinearPlotMeanTau(
  Bands = Bilinear$Bands,
  file = "Viral_Load_Bilinear_Posterior_Mean_Tau.pdf"
)

# ============================================================
# Smooth bilinear mixed model
# ============================================================

# Model specification (JAGS code)
SoftHingeJAGSCode <- "
  model {

    for (r in 1:3) {
      L_chol[r, r] ~ dt(0, 0.5, 3)T(0, )
      for (c in 1:(r - 1)) {
        L_chol[r, c] ~ dnorm(0, 0.001)
      }
      for (c in (r + 1):3) {
        L_chol[r, c] <- 0
      }
    }

    for (r in 1:3) {
      for (c in 1:3) {
        Prec_RE[r, c] <- inprod(L_chol[r, 1:3], L_chol[c, 1:3])
      }
    }

    for (j in 1:3) {
      Beta_RE_bar[j] ~ dnorm(0, 0.001)
    }

    Sigma_resid ~ dt(0, 0.5, 3)T(0, )
    Tau_resid <- pow(Sigma_resid, -2)

    Lambda ~ dunif(-1, 1)
    Eps ~ dexp(1)
    NuMinus2 ~ dgamma(2, Eps)
    Nu <- NuMinus2 + 2

    LogC <- loggam((Nu + 1)/2) - 0.5*log(pi*(Nu - 2)) - loggam(Nu/2)
    Cc <- exp(LogC)
    Aconst <- 4*Lambda*Cc*(Nu - 2)/(Nu - 1)
    B2 <- 1 + 3*pow(Lambda, 2) - pow(Aconst, 2)
    Bconst <- sqrt(B2)
    Kfac <- sqrt(Nu/(Nu - 2))
    Knot <- -Aconst/Bconst

    Mu_tau ~ dnorm(0, 0.001)
    Sigma_tau ~ dt(0, 0.5, 3)T(0, )
    Tau_tau <- pow(Sigma_tau, -2)

    Mu_kappa ~ dnorm(0, 0.001)
    Sigma_kappa ~ dt(0, 0.5, 3)T(0, )
    Tau_kappa <- pow(Sigma_kappa, -2)

    Phi0 <- 1/sqrt(2*pi)
    KappaSwitch <- 1.0E-4

    for (i in 1:N) {
      v[i, 1:3] ~ dmnorm(Beta_RE_bar[1:3], Prec_RE[,])
      Alpha0[i] <- v[i, 1]
      Beta1[i] <- v[i, 2]
      Beta2[i] <- v[i, 3]

      Tau[i] ~ dnorm(Mu_tau, Tau_tau)T(0, TauMax)
      Kappa[i] ~ dnorm(Mu_kappa, Tau_kappa)T(0, )
    }

    for (n in 1:Ntotal) {
      DeltaT[n] <- Month[n] - Tau[Id[n]]
      Delta0[n] <- -Tau[Id[n]]

      Zk[n] <- Kappa[Id[n]]*DeltaT[n]
      Zk0[n] <- Kappa[Id[n]]*Delta0[n]

      PhiZ[n] <- pnorm(Zk[n], 0, 1)
      PhiZ0[n] <- pnorm(Zk0[n], 0, 1)
      phiZ[n] <- dnorm(Zk[n], 0, 1)
      phiZ0[n] <- dnorm(Zk0[n], 0, 1)

      HingeExact[n] <- DeltaT[n]*PhiZ[n] + phiZ[n]/Kappa[Id[n]]
      Hinge0Exact[n] <- Delta0[n]*PhiZ0[n] + phiZ0[n]/Kappa[Id[n]]
      CenteredHingeExact[n] <- HingeExact[n] - Hinge0Exact[n]

      CenteredHingeApprox[n] <- 0.5*Month[n] +
        0.5*Phi0*Kappa[Id[n]]*(pow(DeltaT[n], 2) - pow(Delta0[n], 2))

      UseApprox[n] <- step(KappaSwitch - Kappa[Id[n]])
      CenteredHinge[n] <- UseApprox[n]*CenteredHingeApprox[n] +
        (1 - UseApprox[n])*CenteredHingeExact[n]

      Mu[n] <- Alpha0[Id[n]] + Beta1[Id[n]]*Month[n] +
        Beta2[Id[n]]*CenteredHinge[n]

      Z[n] <- (Y[n] - Mu[n])/Sigma_resid
      Zup[n] <- (Upper[n] - Mu[n])/Sigma_resid
      Ztilde[n] <- Bconst*Z[n] + Aconst
      ZtildeUp[n] <- Bconst*Zup[n] + Aconst

      Left[n] <- step(Knot - Z[n])
      Right[n] <- 1 - Left[n]
      BaseL[n] <- 1 + pow(Ztilde[n]/(1 - Lambda), 2)/(Nu - 2)
      BaseR[n] <- 1 + pow(Ztilde[n]/(1 + Lambda), 2)/(Nu - 2)
      PartL[n] <- Left[n]*(Bconst*Cc)*pow(BaseL[n], -(Nu + 1)/2)
      PartR[n] <- Right[n]*(Bconst*Cc)*pow(BaseR[n], -(Nu + 1)/2)
      PDFstd[n] <- PartL[n] + PartR[n]
      PDF[n] <- PDFstd[n]/Sigma_resid

      LeftUp[n] <- step(Knot - Zup[n])
      RightUp[n] <- 1 - LeftUp[n]
      tL_up[n] <- (ZtildeUp[n]/(1 - Lambda))*Kfac
      tR_up[n] <- (-ZtildeUp[n]/(1 + Lambda))*Kfac
      CDF_left_up[n] <- (1 - Lambda)*pt(tL_up[n], 0, 1, Nu)
      CDF_right_up[n] <- 1 - (1 + Lambda)*pt(tR_up[n], 0, 1, Nu)
      CDFstd_up[n] <- LeftUp[n]*CDF_left_up[n] + RightUp[n]*CDF_right_up[n]
      CDF[n] <- CDFstd_up[n]

      Like[n] <- pow(PDF[n], Censor[n])*pow(CDF[n], 1 - Censor[n])
      p[n] <- Like[n]/C
      Ones[n] ~ dbern(p[n])
    }
  }
"

# Initial values construction
SoftHingeBuildInits <- function(Actg315) {
  Ids <- sort(unique(Actg315$Patid))
  N <- length(Ids)
  Alpha0Init <- numeric(N)
  Beta1Init <- numeric(N)
  Beta2Init <- numeric(N)
  
  FitLm <- function(Dat) {
    DatUse <- Dat[Dat$Threshold == 1, ]
    if (nrow(DatUse) < 2) DatUse <- Dat
    if (length(unique(DatUse$Month)) < 2) {
      return(c(
        intercept = ifelse(nrow(DatUse) > 0, DatUse$Log10RNAcens[1], 3),
        slope = 0
      ))
    }
    Cf <- coef(lm(Log10RNAcens ~ Month, data = DatUse))
    c(intercept = unname(Cf[1]), slope = unname(Cf[2]))
  }
  
  for (k in seq_len(N)) {
    Id <- Ids[k]
    Di <- Actg315[Actg315$Patid == Id, c("Month", "Log10RNAcens", "Threshold")]
    Pre <- Di[Di$Month <= 1, , drop = FALSE]
    Post <- Di[Di$Month > 1, , drop = FALSE]
    PreFit <- FitLm(Pre)
    PostFit <- FitLm(Post)
    S1 <- PreFit["slope"]
    S2 <- PostFit["slope"]
    Alpha0Init[k] <- PreFit["intercept"]
    Beta1Init[k] <- S1
    Beta2Init[k] <- S2 - S1
  }
  
  list(
    Alpha0 = Alpha0Init,
    Beta1 = Beta1Init,
    Beta2 = Beta2Init,
    Tau = rep(1, N),
    BetaREBar = c(
      mean(Alpha0Init, na.rm = TRUE),
      mean(Beta1Init, na.rm = TRUE),
      mean(Beta2Init, na.rm = TRUE)
    )
  )
}

SoftHingeInitsData <- SoftHingeBuildInits(Actg315)

SoftHingeInitFun <- function(chain) {
  L <- diag(3)
  L[upper.tri(L)] <- NA
  
  Jitter <- function(x, s = 0.05) {
    ifelse(is.finite(x), x + rnorm(length(x), 0, s), 0)
  }
  
  list(
    v = cbind(
      Jitter(SoftHingeInitsData$Alpha0, 0.02),
      Jitter(SoftHingeInitsData$Beta1, 0.02),
      Jitter(SoftHingeInitsData$Beta2, 0.02)
    ),
    Tau = rep(1, DataList$N),
    
    Kappa = pmax(0.5, abs(rnorm(DataList$N, mean = 1, sd = 1))),
    Mu_kappa = 1,
    Sigma_kappa = 1,
    
    Beta_RE_bar = Jitter(SoftHingeInitsData$BetaREBar, 0.02),
    L_chol = L,
    Sigma_resid = 0.4,
    Lambda = 0,
    NuMinus2 = 6,
    Eps = 1,
    .RNG.name = "base::Wichmann-Hill",
    .RNG.seed = 1000 + chain
  )
}

SoftHingeParams <- c(
  "Sigma_resid",
  "Beta_RE_bar", "L_chol",
  "Alpha0", "Beta1", "Beta2",
  "Tau", "Mu_tau", "Sigma_tau",
  "Lambda", "Nu",
  "Kappa", "Mu_kappa", "Sigma_kappa"
)

# Run or load JAGS model
SoftHingeRunModel <- FALSE
SoftHingeCacheFile <- "Actg315_SoftHinge_AlphaIntercept_Jags.rds"
SoftHingeShouldRun <- SoftHingeRunModel || !file.exists(SoftHingeCacheFile)

if (SoftHingeShouldRun) {
  message(
    if (SoftHingeRunModel) {
      "[Run] Running model and overwriting cache..."
    } else {
      "[Run] Cache not found. Running model now and creating cache..."
    }
  )
  
  SoftHingeMcmc <- run.jags(
    model = SoftHingeJAGSCode,
    data = DataList,
    inits = SoftHingeInitFun,
    n.chains = NumCores,
    burnin = 25000,
    sample = 4000,
    adapt = 1000,
    thin = 100,
    monitor = SoftHingeParams,
    method = "parallel"
  )
  
  SumSoftHingeMcmc <- summary(SoftHingeMcmc)
  
  saveRDS(
    list(
      SoftHingeMcmc = SoftHingeMcmc,
      SumSoftHingeMcmc = SumSoftHingeMcmc
    ),
    file = SoftHingeCacheFile
  )
  
  message("[Run] Saved to: ", normalizePath(SoftHingeCacheFile, winslash = "/"))
} else {
  message(
    "[Load] Using cached results from: ",
    normalizePath(SoftHingeCacheFile, winslash = "/")
  )
  
  Cached <- readRDS(SoftHingeCacheFile)
  
  if (!is.null(Cached$SoftHingeMcmc)) {
    SoftHingeMcmc <- Cached$SoftHingeMcmc
    SumSoftHingeMcmc <- Cached$SumSoftHingeMcmc
  } else if (!is.null(Cached$Mcmc)) {
    SoftHingeMcmc <- Cached$Mcmc
    SumSoftHingeMcmc <- Cached$SumMcmc
  }
  
  rm(Cached)
}

PlotTrace <- function(McmcObj, Params) { # Traceplots for selected parameters
  McmcList <- as.mcmc.list(McmcObj)
  traceplot(McmcList[, Params, drop = FALSE])
}

# Smooth hinge model: key parameters
SoftHingeKey <- c(
  "Sigma_resid",
  "Lambda", "Nu",
  "Mu_tau", "Sigma_tau",
  "Mu_kappa", "Sigma_kappa"
)
PlotTrace(SoftHingeMcmc, SoftHingeKey)

# Few individual-level effects to inspect mixing
SoftHingeRE <- c("Alpha0[1]", "Beta1[1]", "Beta2[1]", "Tau[1]", "Kappa[1]")
PlotTrace(SoftHingeMcmc, SoftHingeRE)

# Core expectation under truncated normal tau, given kappa
# Returns:
#   Eh_vec(t) = E_tau[h_kappa(t - tau) | kappa]
#   EPhi_vec(t) = E_tau[Phi(kappa*(t - tau)) | kappa]
# where tau ~ TN(mu_tau, sigma_tau^2; L_tau, R_tau)
SoftHingeSlopeKernelGivenKappaTN <- function(t, mu_tau, sigma_tau, L_tau, R_tau, kappa) {
  t <- as.numeric(t)
  
  zL <- (L_tau - mu_tau)/sigma_tau
  zU <- (R_tau - mu_tau)/sigma_tau
  Ztr <- pnorm(zU) - pnorm(zL)
  
  m <- t - mu_tau
  a <- kappa*sigma_tau
  b <- kappa*m
  d <- sqrt(1 + a^2)
  
  I1 <- pbivnorm::pbivnorm(zU, b/d, rho = a/d) -
    pbivnorm::pbivnorm(zL, b/d, rho = a/d)
  
  I1/Ztr
}

CumTrapzZero <- function(X, Y) {
  X <- as.numeric(X)
  Y <- as.numeric(Y)
  
  Out <- numeric(length(X))
  if (length(X) <= 1L) {
    return(Out)
  }
  
  Out[-1] <- cumsum(0.5*diff(X)*(Y[-1] + Y[-length(Y)]))
  Out
}

SoftHingeCenteredHinge <- function(Time, Tau, Kappa, KappaTol = 1e-4) {
  DeltaT <- Time - Tau
  Delta0 <- -Tau
  Centered <- 0*Time
  
  UseApprox <- Kappa < KappaTol
  
  if (any(!UseApprox)) {
    DeltaTExact <- DeltaT[!UseApprox]
    Delta0Exact <- Delta0[!UseApprox]
    KappaExact <- Kappa[!UseApprox]
    
    Centered[!UseApprox] <- DeltaTExact*pnorm(KappaExact*DeltaTExact) +
      dnorm(KappaExact*DeltaTExact)/KappaExact -
      (Delta0Exact*pnorm(KappaExact*Delta0Exact) +
         dnorm(KappaExact*Delta0Exact)/KappaExact)
  }
  
  if (any(UseApprox)) {
    Phi0 <- dnorm(0)
    Centered[UseApprox] <- 0.5*Time[UseApprox] +
      0.5*Phi0*Kappa[UseApprox]*
      (DeltaT[UseApprox]^2 - Delta0[UseApprox]^2)
  }
  
  Centered
}

# Posterior extraction

SoftHingeExtract <- function(SoftHingeMcmc, DataList) {
  ChainsList <- as.mcmc.list(SoftHingeMcmc)
  Chains <- do.call(rbind, lapply(ChainsList, as.data.frame))
  
  list(
    Chains = Chains,
    Alpha0 = Chains[["Beta_RE_bar[1]"]],
    Beta1 = Chains[["Beta_RE_bar[2]"]],
    Beta2 = Chains[["Beta_RE_bar[3]"]],
    MuTau = Chains[["Mu_tau"]],
    SigmaTau = Chains[["Sigma_tau"]],
    MuKappa = Chains[["Mu_kappa"]],
    SigmaKappa = Chains[["Sigma_kappa"]],
    Ltau = 0,
    Rtau = DataList$TauMax
  )
}

# Posterior band summarizer
SoftSummarizeBand <- function(Mat) {
  cbind(
    Mean = apply(Mat, 2, mean),
    Lower = apply(Mat, 2, quantile, 0.025),
    Upper = apply(Mat, 2, quantile, 0.975)
  )
}

# Compute bands for mean trajectory and slope
#
# The baseline-anchored soft-hinge mean is reconstructed by integrating the
# changepoint-marginalized slope kernel from 0 to t.

SoftHingeBandsParallel <- function(
    Extract,
    Tgrid,
    K = 32L,
    nworkers = max(1, detectCores(logical = FALSE) - 1)
) {
  KGrid <- K
  NWorkers <- nworkers
  Tgrid <- as.numeric(Tgrid)
  
  if (length(Tgrid) < 1L || any(diff(Tgrid) < 0)) {
    stop("Tgrid must be a non-empty increasing grid.")
  }
  if (abs(Tgrid[1]) > sqrt(.Machine$double.eps)) {
    stop("Tgrid must start at 0 for the baseline-anchored mean reconstruction.")
  }
  
  with(Extract, {
    ETau <- MuTau + SigmaTau*
      (dnorm((Ltau - MuTau)/SigmaTau) - dnorm((Rtau - MuTau)/SigmaTau))/
      (pnorm((Rtau - MuTau)/SigmaTau) - pnorm((Ltau - MuTau)/SigmaTau))
    
    Ak <- (0 - MuKappa)/SigmaKappa
    U0 <- pnorm(Ak)
    Zk <- 1 - U0
    EKappa <- MuKappa + SigmaKappa*dnorm(Ak)/Zk
    
    Draws <- data.frame(
      Alpha0 = Alpha0,
      Beta1 = Beta1,
      Beta2 = Beta2,
      MuTau = MuTau,
      SigmaTau = SigmaTau,
      MuKappa = MuKappa,
      SigmaKappa = SigmaKappa,
      U0 = U0,
      ETau = ETau,
      EKappa = EKappa
    )
    
    Nd <- nrow(Draws)
    Nt <- length(Tgrid)
    MidPoints <- (seq_len(KGrid) - 0.5)/KGrid
    LtauVal <- Ltau
    RtauVal <- Rtau
    
    Splits <- split(
      seq_len(Nd),
      cut(
        seq_len(Nd),
        breaks = min(Nd, NWorkers),
        labels = FALSE
      )
    )
    
    Cluster <- makeCluster(length(Splits))
    on.exit(try(stopCluster(Cluster), silent = TRUE), add = TRUE)
    
    clusterExport(
      Cluster,
      varlist = c(
        "Draws",
        "Tgrid",
        "MidPoints",
        "SoftHingeSlopeKernelGivenKappaTN",
        "CumTrapzZero",
        "SoftHingeCenteredHinge",
        "LtauVal",
        "RtauVal"
      ),
      envir = environment()
    )
    
    clusterEvalQ(Cluster, {
      suppressWarnings(require(pbivnorm, quietly = TRUE))
      NULL
    })
    
    ChunkFun <- function(IndexVec) {
      DrawsChunk <- Draws[IndexVec, , drop = FALSE]
      
      MargMeanChunk <- matrix(NA_real_, nrow = nrow(DrawsChunk), ncol = Nt)
      PlugMeanChunk <- matrix(NA_real_, nrow = nrow(DrawsChunk), ncol = Nt)
      MargSlopeChunk <- matrix(NA_real_, nrow = nrow(DrawsChunk), ncol = Nt)
      PlugSlopeChunk <- matrix(NA_real_, nrow = nrow(DrawsChunk), ncol = Nt)
      
      for (Ii in seq_len(nrow(DrawsChunk))) {
        Ui <- DrawsChunk$U0[Ii] + (1 - DrawsChunk$U0[Ii])*MidPoints
        Zi <- qnorm(Ui)
        KappaGrid <- DrawsChunk$MuKappa[Ii] + DrawsChunk$SigmaKappa[Ii]*Zi
        
        EPhiMat <- sapply(
          KappaGrid,
          function(KappaHere) {
            SoftHingeSlopeKernelGivenKappaTN(
              t = Tgrid,
              mu_tau = DrawsChunk$MuTau[Ii],
              sigma_tau = DrawsChunk$SigmaTau[Ii],
              L_tau = LtauVal,
              R_tau = RtauVal,
              kappa = KappaHere
            )
          }
        )
        
        if (is.null(dim(EPhiMat))) {
          EPhiMat <- matrix(EPhiMat, ncol = 1)
        }
        
        EPhiBar <- rowMeans(EPhiMat)
        CenteredHBar <- CumTrapzZero(Tgrid, EPhiBar)
        
        MargMeanChunk[Ii, ] <- DrawsChunk$Alpha0[Ii] +
          DrawsChunk$Beta1[Ii]*Tgrid +
          DrawsChunk$Beta2[Ii]*CenteredHBar
        
        MargSlopeChunk[Ii, ] <- DrawsChunk$Beta1[Ii] +
          DrawsChunk$Beta2[Ii]*EPhiBar
        
        PlugGate <- pnorm(DrawsChunk$EKappa[Ii]*(Tgrid - DrawsChunk$ETau[Ii]))
        
        PlugCenteredH <- SoftHingeCenteredHinge(
          Time = Tgrid,
          Tau = DrawsChunk$ETau[Ii],
          Kappa = DrawsChunk$EKappa[Ii]
        )
        
        PlugMeanChunk[Ii, ] <- DrawsChunk$Alpha0[Ii] +
          DrawsChunk$Beta1[Ii]*Tgrid +
          DrawsChunk$Beta2[Ii]*PlugCenteredH
        
        PlugSlopeChunk[Ii, ] <- DrawsChunk$Beta1[Ii] +
          DrawsChunk$Beta2[Ii]*PlugGate
      }
      
      list(
        MargMean = MargMeanChunk,
        PlugMean = PlugMeanChunk,
        MargSlope = MargSlopeChunk,
        PlugSlope = PlugSlopeChunk
      )
    }
    
    Parts <- parLapply(Cluster, Splits, ChunkFun)
    
    MargMeanMat <- do.call(rbind, lapply(Parts, `[[`, "MargMean"))
    PlugMeanMat <- do.call(rbind, lapply(Parts, `[[`, "PlugMean"))
    MargSlopeMat <- do.call(rbind, lapply(Parts, `[[`, "MargSlope"))
    PlugSlopeMat <- do.call(rbind, lapply(Parts, `[[`, "PlugSlope"))
    
    BandMargMean <- SoftSummarizeBand(MargMeanMat)
    BandPlugMean <- SoftSummarizeBand(PlugMeanMat)
    BandMargSlope <- SoftSummarizeBand(MargSlopeMat)
    BandPlugSlope <- SoftSummarizeBand(PlugSlopeMat)
    
    list(
      Tgrid = Tgrid,
      BandMargMean = BandMargMean,
      BandPlugMean = BandPlugMean,
      BandMargSlope = BandMargSlope,
      BandPlugSlope = BandPlugSlope,
      K = KGrid,
      nworkers = length(Splits)
    )
  })
}

# Theme and legend

SoftLegendKey <- function(Data, Params, Size) {
  grobTree(
    rectGrob(
      gp = gpar(
        fill = alpha(Data$fill, Data$alpha),
        col = Data$colour,
        lwd = Data$linewidth*.pt,
        lty = Data$linetype
      )
    ),
    linesGrob(
      y = c(0.5, 0.5),
      gp = gpar(
        col = Data$colour,
        lwd = Data$linewidth*.pt,
        lty = Data$linetype
      )
    )
  )
}

SoftBaseTheme <- function() {
  theme_minimal(base_size = 22) +
    theme(
      axis.line = element_line(color = "black", linewidth = 1),
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black"),
      axis.text = element_text(size = 18),
      axis.title = element_text(size = 20),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.title = element_text(size = 16, margin = margin(r = 10)),
      legend.text = element_text(size = 14),
      legend.key.width = unit(1.7, "cm"),
      legend.key.height = unit(1.7, "cm"),
      plot.margin = margin(t = 10, r = 20, b = 0, l = 20),
      legend.box.margin = margin(t = -20)
    )
}

# Plot bands:
#   type = "mean" -> trajectories mu_marg(t) vs mu_cond(t)
#   type = "slope" -> d mu_marg/dt vs d mu_cond/dt

SoftHingePlotBands <- function(
    Bands,
    type = c("mean", "slope"),
    file = "Viral_Load_SoftHinge.pdf"
) {
  type <- match.arg(type)
  
  if (type == "mean") {
    PlotData <- data.frame(
      Time = Bands$Tgrid,
      MeanMarg = Bands$BandMargMean[, "Mean"],
      LowerMarg = Bands$BandMargMean[, "Lower"],
      UpperMarg = Bands$BandMargMean[, "Upper"],
      MeanPlug = Bands$BandPlugMean[, "Mean"],
      LowerPlug = Bands$BandPlugMean[, "Lower"],
      UpperPlug = Bands$BandPlugMean[, "Upper"]
    )
    
    ylabTxt <- expression("Mean "*log[10]*" RNA copies/mL")
    
    LegendBreaks <- c("Conditional", "Marginal")
    LegendLabels <- c(
      "Conditional" = expression(mu[cond*","*1](italic(t))),
      "Marginal" = expression(mu[marg*","*1](italic(t)))
    )
    
    ExtraTheme <- theme()
    
  } else {
    PlotData <- data.frame(
      Time = Bands$Tgrid,
      MeanMarg = Bands$BandMargSlope[, "Mean"],
      LowerMarg = Bands$BandMargSlope[, "Lower"],
      UpperMarg = Bands$BandMargSlope[, "Upper"],
      MeanPlug = Bands$BandPlugSlope[, "Mean"],
      LowerPlug = Bands$BandPlugSlope[, "Lower"],
      UpperPlug = Bands$BandPlugSlope[, "Upper"]
    )
    
    ylabTxt <- expression("Mean rate of change (log"[10]*" RNA copies/mL / mo)")
    
    LegendBreaks <- c("Conditional", "Marginal")
    LegendLabels <- c(
      "Conditional" = expression(
        frac(
          d*mu[cond*","*1](italic(t)),
          d*italic(t)
        )
      ),
      "Marginal" = expression(
        frac(
          d*mu[marg*","*1](italic(t)),
          d*italic(t)
        )
      )
    )
    
    ExtraTheme <- theme(
      axis.title.y = element_text(size = 16)
    )
  }
  
  pdf(file, width = 9, height = 7)
  print(
    ggplot(PlotData, aes(x = Time)) +
      # Marginal band
      geom_ribbon(
        aes(
          ymin = LowerMarg,
          ymax = UpperMarg,
          fill = "Marginal",
          color = "Marginal"
        ),
        alpha = 0.35,
        linewidth = 0.7,
        linetype = "dashed",
        key_glyph = SoftLegendKey
      ) +
      geom_line(
        aes(y = MeanMarg, color = "Marginal"),
        linewidth = 1.1,
        linetype = "dashed"
      ) +
      # Conditional band
      geom_ribbon(
        aes(
          ymin = LowerPlug,
          ymax = UpperPlug,
          fill = "Conditional",
          color = "Conditional"
        ),
        alpha = 0.25,
        linewidth = 0.7,
        linetype = "solid",
        key_glyph = SoftLegendKey
      ) +
      geom_line(
        aes(y = MeanPlug, color = "Conditional"),
        linewidth = 1.1,
        linetype = "solid"
      ) +
      scale_color_manual(
        breaks = LegendBreaks,
        values = c(
          "Conditional" = "red",
          "Marginal" = "blue"
        ),
        labels = LegendLabels
      ) +
      scale_fill_manual(
        breaks = LegendBreaks,
        values = c(
          "Conditional" = "salmon",
          "Marginal" = "deepskyblue3"
        ),
        labels = LegendLabels
      ) +
      guides(
        fill = guide_legend(
          title = NULL,
          override.aes = list(
            fill = c(
              alpha("salmon", 0.25),
              alpha("deepskyblue3", 0.35)
            ),
            color = c("red", "blue"),
            linetype = c("solid", "dashed"),
            linewidth = c(0.7, 0.7),
            alpha = c(0.25, 0.35)
          ),
          keywidth = 1.7,
          keyheight = 1.7
        ),
        color = "none"
      ) +
      scale_x_continuous(
        breaks = seq(0, max(PlotData$Time), by = 1)
      ) +
      labs(
        x = "Months since baseline",
        y = ylabTxt
      ) +
      SoftBaseTheme() +
      ExtraTheme
  )
  dev.off()
  
  invisible(file)
}

Soft <- list()

Soft$Extract <- SoftHingeExtract(
  SoftHingeMcmc,
  DataList
)

Soft$Bands <- SoftHingeBandsParallel(
  Extract = Soft$Extract,
  Tgrid = seq(0, 6, by = 0.05),
  K = 32L,
  nworkers = max(1, detectCores(logical = FALSE) - 1)
)

# Mean trajectories (marginal vs conditional)
Soft$FigMean <- SoftHingePlotBands(
  Bands = Soft$Bands,
  type = "mean",
  file = "Viral_Load_SoftHinge_Marginal_vs_Conditional.pdf"
)

# Instantaneous slope/rate of change (marginal vs conditional)
Soft$FigSlope <- SoftHingePlotBands(
  Bands = Soft$Bands,
  type = "slope",
  file = "Viral_Load_SoftHinge_Slope_Marginal_vs_Conditional.pdf"
)

# ============================================================
# Model comparison
# ============================================================

# Functions: indexing and posterior extraction

BuildIndex <- function(ParamNames, Nsubj, HasKappa = TRUE) {
  IxFun <- function(Name) match(Name, ParamNames)
  IxsFun <- function(Names) match(Names, ParamNames)
  
  Out <- list(
    SigmaResid = IxFun("Sigma_resid"),
    Lambda = IxFun("Lambda"),
    Nu = IxFun("Nu"),
    Alpha0 = IxsFun(paste0("Alpha0[", 1:Nsubj, "]")),
    Beta1 = IxsFun(paste0("Beta1[", 1:Nsubj, "]")),
    Beta2 = IxsFun(paste0("Beta2[", 1:Nsubj, "]")),
    Tau = IxsFun(paste0("Tau[", 1:Nsubj, "]"))
  )
  
  if (HasKappa) {
    Out$Kappa <- IxsFun(paste0("Kappa[", 1:Nsubj, "]"))
  }
  
  Out
}

ExtractPosteriorFull <- function(McmcObj, Needed) {
  McmcList <- as.mcmc.list(McmcObj)
  ChainMats <- lapply(McmcList, function(Mc) as.matrix(Mc))
  CommonCols <- Reduce(intersect, lapply(ChainMats, colnames))
  KeepCols <- intersect(Needed, CommonCols)
  
  ChainMats <- lapply(
    ChainMats,
    function(M) as.matrix(M[, KeepCols, drop = FALSE])
  )
  
  Posterior <- do.call(rbind, ChainMats)
  NPerChain <- vapply(ChainMats, nrow, integer(1))
  ChainId <- rep(seq_along(ChainMats), times = NPerChain)
  
  list(
    Posterior = Posterior,
    ParamNames = colnames(Posterior),
    chain_id = ChainId
  )
}

# Log-likelihood computation (soft hinge)

SoftHingePointwiseLogLik <- function(
    PosteriorSamples,
    DataList,
    Ix,
    DrawChunk = 200L,
    ObsBlock = 500L,
    KappaTol = 1e-4
) {
  Id <- DataList$Id
  Month <- DataList$Month
  Y <- DataList$Y
  Upper <- DataList$Upper
  Censor <- DataList$Censor
  
  S <- nrow(PosteriorSamples)
  N <- length(Y)
  LogLikMat <- matrix(NA_real_, nrow = S, ncol = N)
  
  for (SFrom in seq(1L, S, by = DrawChunk)) {
    STo <- min(S, SFrom + DrawChunk - 1L)
    NSamp <- STo - SFrom + 1L
    Theta <- PosteriorSamples[SFrom:STo, , drop = FALSE]
    
    SigmaResid <- Theta[, Ix$SigmaResid]
    Lambda <- Theta[, Ix$Lambda]
    Nu <- Theta[, Ix$Nu]
    
    Alpha0 <- Theta[, Ix$Alpha0, drop = FALSE]
    B1 <- Theta[, Ix$Beta1, drop = FALSE]
    B2 <- Theta[, Ix$Beta2, drop = FALSE]
    Tau <- Theta[, Ix$Tau, drop = FALSE]
    Kappa <- Theta[, Ix$Kappa, drop = FALSE]
    
    LogC <- lgamma((Nu + 1)/2) -
      0.5*log(pi*(Nu - 2)) -
      lgamma(Nu/2)
    
    Cc <- exp(LogC)
    Aconst <- 4*Lambda*Cc*(Nu - 2)/(Nu - 1)
    B2c <- 1 + 3*Lambda^2 - Aconst^2
    Bconst <- sqrt(B2c)
    Kfac <- sqrt(Nu/(Nu - 2))
    Knot <- -Aconst/Bconst
    
    for (Start in seq(1L, N, by = ObsBlock)) {
      End <- min(N, Start + ObsBlock - 1L)
      Idx <- Start:End
      B <- length(Idx)
      
      IdSubj <- Id[Idx]
      Time <- Month[Idx]
      YObs <- Y[Idx]
      UpperObs <- Upper[Idx]
      CensorObs <- Censor[Idx]
      
      RowIdx <- rep(seq_len(NSamp), times = B)
      ColIdx <- rep(IdSubj, each = NSamp)
      
      Alpha0Block <- matrix(Alpha0[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      B1Block <- matrix(B1[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      B2Block <- matrix(B2[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      TauBlock <- matrix(Tau[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      KappaBlock <- matrix(Kappa[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      
      TimeMat <- matrix(rep(Time, each = NSamp), nrow = NSamp, ncol = B)
      
      Kap <- KappaBlock
      HCentered <- SoftHingeCenteredHinge(
        Time = TimeMat,
        Tau = TauBlock,
        Kappa = Kap,
        KappaTol = KappaTol
      )
      
      Mu <- Alpha0Block + B1Block*TimeMat + B2Block*HCentered
      
      SigmaMat <- matrix(SigmaResid, NSamp, B)
      
      Z <- (matrix(rep(YObs, each = NSamp), NSamp, B) - Mu)/SigmaMat
      Zup <- (matrix(rep(UpperObs, each = NSamp), NSamp, B) - Mu)/SigmaMat
      
      BconstMat <- matrix(Bconst, NSamp, B)
      AconstMat <- matrix(Aconst, NSamp, B)
      
      Zt <- BconstMat*Z + AconstMat
      ZtUp <- BconstMat*Zup + AconstMat
      
      KnotMat <- matrix(Knot, NSamp, B)
      Left <- (KnotMat - Z) >= 0
      LeftUp <- (KnotMat - Zup) >= 0
      
      LambdaMat <- matrix(Lambda, NSamp, B)
      NuMat <- matrix(Nu, NSamp, B)
      
      BaseL <- 1 + (Zt/(1 - LambdaMat))^2/(NuMat - 2)
      BaseR <- 1 + (Zt/(1 + LambdaMat))^2/(NuMat - 2)
      
      BcCcMat <- matrix(Bconst*Cc, NSamp, B)
      
      PartL <- Left*BcCcMat*BaseL^(-(NuMat + 1)/2)
      PartR <- (!Left)*BcCcMat*BaseR^(-(NuMat + 1)/2)
      
      Pdf <- (PartL + PartR)/SigmaMat
      
      KfacMat <- matrix(Kfac, NSamp, B)
      
      tLUp <- (ZtUp/(1 - LambdaMat))*KfacMat
      tRUp <- (-ZtUp/(1 + LambdaMat))*KfacMat
      
      CdfLeft <- (1 - LambdaMat)*pt(tLUp, df = NuMat)
      CdfRight <- 1 - (1 + LambdaMat)*pt(tRUp, df = NuMat)
      
      Cdf <- ifelse(LeftUp, CdfLeft, CdfRight)
      
      CensorMat <- matrix(CensorObs, NSamp, B, byrow = TRUE)
      
      LogLikBlock <- CensorMat*log(Pdf) +
        (1 - CensorMat)*log(Cdf)
      
      LogLikMat[SFrom:STo, Idx] <- LogLikBlock
    }
  }
  
  LogLikMat
}

# Log-likelihood computation (bilinear)

BilinearPointwiseLogLik <- function(PosteriorSamples, DataList, IxB,
                                    DrawChunk = 200L, ObsBlock = 500L) {
  Id <- DataList$Id
  Month <- DataList$Month
  Y <- DataList$Y
  Upper <- DataList$Upper
  Censor <- DataList$Censor
  
  S <- nrow(PosteriorSamples)
  N <- length(Y)
  LogLikMat <- matrix(NA_real_, nrow = S, ncol = N)
  
  for (SFrom in seq(1L, S, by = DrawChunk)) {
    STo <- min(S, SFrom + DrawChunk - 1L)
    NSamp <- STo - SFrom + 1L
    Theta <- PosteriorSamples[SFrom:STo, , drop = FALSE]
    
    SigmaResid <- Theta[, IxB$SigmaResid]
    Lambda <- Theta[, IxB$Lambda]
    Nu <- Theta[, IxB$Nu]
    
    Alpha0 <- Theta[, IxB$Alpha0, drop = FALSE]
    B1 <- Theta[, IxB$Beta1, drop = FALSE]
    B2 <- Theta[, IxB$Beta2, drop = FALSE]
    Tau <- Theta[, IxB$Tau, drop = FALSE]
    
    LogC <- lgamma((Nu + 1)/2) -
      0.5*log(pi*(Nu - 2)) -
      lgamma(Nu/2)
    
    Cc <- exp(LogC)
    Aconst <- 4*Lambda*Cc*(Nu - 2)/(Nu - 1)
    B2c <- 1 + 3*Lambda^2 - Aconst^2
    Bconst <- sqrt(B2c)
    Kfac <- sqrt(Nu/(Nu - 2))
    Knot <- -Aconst/Bconst
    
    for (Start in seq(1L, N, by = ObsBlock)) {
      End <- min(N, Start + ObsBlock - 1L)
      Idx <- Start:End
      B <- length(Idx)
      
      IdSubj <- Id[Idx]
      Time <- Month[Idx]
      YObs <- Y[Idx]
      UpperObs <- Upper[Idx]
      CensorObs <- Censor[Idx]
      
      RowIdx <- rep(seq_len(NSamp), times = B)
      ColIdx <- rep(IdSubj, each = NSamp)
      
      Alpha0Block <- matrix(Alpha0[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      B1Block <- matrix(B1[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      B2Block <- matrix(B2[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      TauBlock <- matrix(Tau[cbind(RowIdx, ColIdx)], nrow = NSamp, ncol = B)
      
      TimeMat <- matrix(rep(Time, each = NSamp), nrow = NSamp, ncol = B)
      
      H <- pmax(0, TimeMat - TauBlock)
      Mu <- Alpha0Block + B1Block*TimeMat + B2Block*H
      
      SigmaMat <- matrix(SigmaResid, NSamp, B)
      
      Z <- (matrix(rep(YObs, each = NSamp), NSamp, B) - Mu)/SigmaMat
      Zup <- (matrix(rep(UpperObs, each = NSamp), NSamp, B) - Mu)/SigmaMat
      
      BconstMat <- matrix(Bconst, NSamp, B)
      AconstMat <- matrix(Aconst, NSamp, B)
      
      Zt <- BconstMat*Z + AconstMat
      ZtUp <- BconstMat*Zup + AconstMat
      
      KnotMat <- matrix(Knot, NSamp, B)
      Left <- (KnotMat - Z) >= 0
      LeftUp <- (KnotMat - Zup) >= 0
      
      LambdaMat <- matrix(Lambda, NSamp, B)
      NuMat <- matrix(Nu, NSamp, B)
      
      BaseL <- 1 + (Zt/(1 - LambdaMat))^2/(NuMat - 2)
      BaseR <- 1 + (Zt/(1 + LambdaMat))^2/(NuMat - 2)
      
      BcCcMat <- matrix(Bconst*Cc, NSamp, B)
      
      PartL <- Left*BcCcMat*BaseL^(-(NuMat + 1)/2)
      PartR <- (!Left)*BcCcMat*BaseR^(-(NuMat + 1)/2)
      
      Pdf <- (PartL + PartR)/SigmaMat
      
      KfacMat <- matrix(Kfac, NSamp, B)
      
      tLUp <- (ZtUp/(1 - LambdaMat))*KfacMat
      tRUp <- (-ZtUp/(1 + LambdaMat))*KfacMat
      
      CdfLeft <- (1 - LambdaMat)*pt(tLUp, df = NuMat)
      CdfRight <- 1 - (1 + LambdaMat)*pt(tRUp, df = NuMat)
      
      Cdf <- ifelse(LeftUp, CdfLeft, CdfRight)
      
      CensorMat <- matrix(CensorObs, NSamp, B, byrow = TRUE)
      
      LogLikBlock <- CensorMat*log(Pdf) +
        (1 - CensorMat)*log(Cdf)
      
      LogLikMat[SFrom:STo, Idx] <- LogLikBlock
    }
  }
  
  LogLikMat
}

# Posterior extraction and LOO comparison

NSubj <- DataList$N

# Smooth bilinear model
NeededSoft <- c(
  "Sigma_resid", "Lambda", "Nu",
  paste0("Alpha0[", 1:NSubj, "]"),
  paste0("Beta1[", 1:NSubj, "]"),
  paste0("Beta2[", 1:NSubj, "]"),
  paste0("Tau[", 1:NSubj, "]"),
  paste0("Kappa[", 1:NSubj, "]")
)

ExtSoft <- ExtractPosteriorFull(SoftHingeMcmc, NeededSoft)
IxSoft <- BuildIndex(ExtSoft$ParamNames, NSubj, HasKappa = TRUE)

LogLikMatSoft <- SoftHingePointwiseLogLik(
  PosteriorSamples = ExtSoft$Posterior,
  DataList = DataList,
  Ix = IxSoft,
  DrawChunk = 200L,
  ObsBlock = 500L
)

REffSoft <- relative_eff(exp(LogLikMatSoft), chain_id = ExtSoft$chain_id)
LooSoftConditional <- loo(LogLikMatSoft, r_eff = REffSoft, moment_match = TRUE)

# Conventional bilinear model
NeededBilin <- c(
  "Sigma_resid", "Lambda", "Nu",
  paste0("Alpha0[", 1:NSubj, "]"),
  paste0("Beta1[", 1:NSubj, "]"),
  paste0("Beta2[", 1:NSubj, "]"),
  paste0("Tau[", 1:NSubj, "]")
)

ExtBilin <- ExtractPosteriorFull(BilinearMcmc, NeededBilin)
IxBilin <- BuildIndex(ExtBilin$ParamNames, NSubj, HasKappa = FALSE)

LogLikMatBilin <- BilinearPointwiseLogLik(
  PosteriorSamples = ExtBilin$Posterior,
  DataList = DataList,
  IxB = IxBilin,
  DrawChunk = 200L,
  ObsBlock = 500L
)

REffBilin <- relative_eff(exp(LogLikMatBilin), chain_id = ExtBilin$chain_id)
LooBilinConditional <- loo(LogLikMatBilin, r_eff = REffBilin, moment_match = TRUE)

# Results summary and comparison

print(pareto_k_table(LooSoftConditional))
print(pareto_k_table(LooBilinConditional))
print(LooSoftConditional)
print(LooBilinConditional)
print(loo_compare(LooSoftConditional, LooBilinConditional))

# Save LOO results

SoftEst <- LooSoftConditional$estimates
BilinEst <- LooBilinConditional$estimates

SoftElpd <- SoftEst["elpd_loo", "Estimate"]
SoftElpdSe <- SoftEst["elpd_loo", "SE"]
SoftLooic <- SoftEst["looic", "Estimate"]
SoftLooicSe <- SoftEst["looic", "SE"]

BilinElpd <- BilinEst["elpd_loo", "Estimate"]
BilinElpdSe <- BilinEst["elpd_loo", "SE"]
BilinLooic <- BilinEst["looic", "Estimate"]
BilinLooicSe <- BilinEst["looic", "SE"]

ElpdDiffPointwise <- LooSoftConditional$pointwise[, "elpd_loo"] -
  LooBilinConditional$pointwise[, "elpd_loo"]

ElpdDiff <- sum(ElpdDiffPointwise)
ElpdDiffSe <- sqrt(length(ElpdDiffPointwise)*var(ElpdDiffPointwise))
ElpdDiffZ <- ElpdDiff/ElpdDiffSe

LooSummary <- data.frame(
  Model = c("Abrupt", "Smooth"),
  ElpdLoo = c(BilinElpd, SoftElpd),
  ElpdLooSe = c(BilinElpdSe, SoftElpdSe),
  Looic = c(BilinLooic, SoftLooic),
  LooicSe = c(BilinLooicSe, SoftLooicSe)
)

LooDifference <- data.frame(
  Contrast = "Smooth minus abrupt",
  ElpdDifference = ElpdDiff,
  ElpdDifferenceSe = ElpdDiffSe,
  ElpdDifferenceOverSe = ElpdDiffZ
)

write.csv(LooSummary, "Viral_Load_loo_model_summary.csv", row.names = FALSE)
write.csv(LooDifference, "Viral_Load_loo_model_difference.csv", row.names = FALSE)

CaptionText <- sprintf(
  paste0(
    "Leave-one-out cross-validation comparison of observation-level predictive fit. ",
    "Columns report the approximate expected log predictive density ",
    "$\\widehat{\\mathrm{elpd}}_{\\mathrm{loo}}$, its standard error, ",
    "the corresponding information criterion ",
    "$\\mathrm{LOOIC} = -2\\widehat{\\mathrm{elpd}}_{\\mathrm{loo}}$, ",
    "and its standard error. The estimated difference ",
    "$\\Delta\\widehat{\\mathrm{elpd}}_{\\mathrm{loo}}$ ",
    "(smooth changepoint minus abrupt changepoint) is %.1f with standard error %.1f."
  ),
  ElpdDiff, ElpdDiffSe
)

TexLines <- c(
  "\\begin{longtable}{lrrrr}",
  paste0("\\caption{", CaptionText, "}\\label{tab:loo-conditional}\\\\"),
  "\\hline",
  paste0(
    "Model & ",
    "$\\widehat{\\mathrm{elpd}}_{\\mathrm{loo}}$ & ",
    "SE & ",
    "$\\mathrm{LOOIC}$ & ",
    "SE \\\\"
  ),
  "\\hline",
  "\\endfirsthead",
  "\\hline",
  paste0(
    "Model & ",
    "$\\widehat{\\mathrm{elpd}}_{\\mathrm{loo}}$ & ",
    "SE & ",
    "$\\mathrm{LOOIC}$ & ",
    "SE \\\\"
  ),
  "\\hline",
  "\\endhead",
  "\\hline",
  "\\endfoot",
  "\\hline",
  "\\endlastfoot",
  sprintf(
    "Abrupt & %.1f & %.1f & %.1f & %.1f \\\\",
    BilinElpd, BilinElpdSe, BilinLooic, BilinLooicSe
  ),
  sprintf(
    "Smooth & %.1f & %.1f & %.1f & %.1f \\\\",
    SoftElpd, SoftElpdSe, SoftLooic, SoftLooicSe
  ),
  "\\end{longtable}"
)

TexFile <- "Viral_Load_loo_results.tex"
writeLines(TexLines, TexFile)

############################################################
# Posterior summaries for global and derived parameters
############################################################

TruncNormMomentsActg <- function(Mu, Sigma, Lower, Upper) {
  A <- (Lower - Mu)/Sigma
  B <- (Upper - Mu)/Sigma
  
  Z <- pnorm(B) - pnorm(A)
  
  DensA <- dnorm(A)
  DensB <- dnorm(B)
  
  TermA <- A*DensA
  TermB <- B*DensB
  
  TermA[!is.finite(TermA)] <- 0
  TermB[!is.finite(TermB)] <- 0
  
  Mean <- Mu + Sigma*(DensA - DensB)/Z
  
  Variance <- Sigma^2*(
    1 +
      (TermA - TermB)/Z -
      ((DensA - DensB)/Z)^2
  )
  
  Variance <- pmax(Variance, 0)
  
  data.frame(
    Mean = Mean,
    Sd = sqrt(Variance)
  )
}

ExtractRandomEffectDerivedActg <- function(Mat) {
  NumDraws <- nrow(Mat)
  
  Out <- matrix(
    NA_real_,
    nrow = NumDraws,
    ncol = 6
  )
  
  colnames(Out) <- c(
    "ReSdAlpha0",
    "ReSdBeta1",
    "ReSdBeta2",
    "ReCorAlpha0Beta1",
    "ReCorAlpha0Beta2",
    "ReCorBeta1Beta2"
  )
  
  ParamNames <- colnames(Mat)
  
  for (DrawIndex in seq_len(NumDraws)) {
    LMat <- matrix(0, nrow = 3, ncol = 3)
    
    for (RowIndex in 1:3) {
      for (ColIndex in 1:3) {
        ParamName <- paste0("L_chol[", RowIndex, ",", ColIndex, "]")
        
        if (ParamName %in% ParamNames) {
          LMat[RowIndex, ColIndex] <- Mat[DrawIndex, ParamName]
        }
      }
    }
    
    PrecMat <- LMat %*% t(LMat)
    
    CovMat <- tryCatch(
      solve(PrecMat),
      error = function(ErrorValue) matrix(NA_real_, nrow = 3, ncol = 3)
    )
    
    if (any(!is.finite(CovMat))) {
      next
    }
    
    SdVec <- sqrt(pmax(diag(CovMat), 0))
    CorMat <- cov2cor(CovMat)
    
    Out[DrawIndex, ] <- c(
      SdVec[1],
      SdVec[2],
      SdVec[3],
      CorMat[1, 2],
      CorMat[1, 3],
      CorMat[2, 3]
    )
  }
  
  as.data.frame(Out)
}

BuildSummaryDrawsActg <- function(Mat, DataList, HasKappa = TRUE) {
  TauMoments <- TruncNormMomentsActg(
    Mu = Mat[, "Mu_tau"],
    Sigma = Mat[, "Sigma_tau"],
    Lower = 0,
    Upper = DataList$TauMax
  )
  
  Out <- data.frame(
    Alpha0Mean = Mat[, "Beta_RE_bar[1]"],
    EarlySlopeMean = Mat[, "Beta_RE_bar[2]"],
    SlopeChangeMean = Mat[, "Beta_RE_bar[3]"],
    LateSlopeMean = Mat[, "Beta_RE_bar[2]"] + Mat[, "Beta_RE_bar[3]"],
    MuTauPre = Mat[, "Mu_tau"],
    SigmaTauPre = Mat[, "Sigma_tau"],
    MeanTauTn = TauMoments$Mean,
    SdTauTn = TauMoments$Sd
  )
  
  if (HasKappa && all(c("Mu_kappa", "Sigma_kappa") %in% colnames(Mat))) {
    KappaMoments <- TruncNormMomentsActg(
      Mu = Mat[, "Mu_kappa"],
      Sigma = Mat[, "Sigma_kappa"],
      Lower = 0,
      Upper = Inf
    )
    
    Out$MuKappaPre <- Mat[, "Mu_kappa"]
    Out$SigmaKappaPre <- Mat[, "Sigma_kappa"]
    Out$MeanKappaTn <- KappaMoments$Mean
    Out$SdKappaTn <- KappaMoments$Sd
  }
  
  Out$SigmaResid <- Mat[, "Sigma_resid"]
  Out$Lambda <- Mat[, "Lambda"]
  Out$Nu <- Mat[, "Nu"]
  
  RandomEffectDerived <- ExtractRandomEffectDerivedActg(Mat)
  
  cbind(Out, RandomEffectDerived)
}

SummarizeDerivedActg <- function(McmcObj, ModelName, DataList, HasKappa = TRUE) {
  McmcList <- as.mcmc.list(McmcObj)
  
  ChainDfList <- lapply(
    McmcList,
    function(ChainValue) {
      BuildSummaryDrawsActg(
        Mat = as.matrix(ChainValue),
        DataList = DataList,
        HasKappa = HasKappa
      )
    }
  )
  
  AllDraws <- do.call(rbind, ChainDfList)
  
  DerivedMcmc <- as.mcmc.list(
    lapply(
      ChainDfList,
      function(Df) as.mcmc(as.matrix(Df))
    )
  )
  
  GelOut <- gelman.diag(
    DerivedMcmc,
    autoburnin = FALSE,
    multivariate = FALSE
  )
  
  data.frame(
    Model = ModelName,
    ParameterName = colnames(AllDraws),
    Median = apply(AllDraws, 2, median, na.rm = TRUE),
    Lower95 = apply(AllDraws, 2, quantile, probs = 0.025, na.rm = TRUE),
    Upper95 = apply(AllDraws, 2, quantile, probs = 0.975, na.rm = TRUE),
    PSRFPointEst = GelOut$psrf[, 1],
    PSRFUpperCI = GelOut$psrf[, 2],
    row.names = NULL
  )
}

ParamToLatexActg <- function(ParamName) {
  Lookup <- c(
    "Alpha0Mean" = "$\\alpha_{0,1}$",
    "EarlySlopeMean" = "$\\beta_{1,1}$",
    "SlopeChangeMean" = "$\\beta_{2,1}$",
    "LateSlopeMean" = "$\\beta_{1,1}+\\beta_{2,1}$",
    "MuTauPre" = "$\\mu_{\\tau,1}$",
    "SigmaTauPre" = "$\\sigma_{\\tau,1}$",
    "MeanTauTn" = "$\\bar{\\tau}_{1}$",
    "SdTauTn" = "$\\mathrm{SD}\\left(\\tilde{\\tau}_{1}\\right)$",
    "MuKappaPre" = "$\\mu_{\\kappa,1}$",
    "SigmaKappaPre" = "$\\sigma_{\\kappa,1}$",
    "MeanKappaTn" = "$\\bar{\\kappa}_{1}$",
    "SdKappaTn" = "$\\mathrm{SD}\\left(\\tilde{\\kappa}_{1}\\right)$",
    "SigmaResid" = "$\\sigma_{1}$",
    "Lambda" = "$\\Lambda_{1}$",
    "Nu" = "$\\nu_{1}$",
    "ReSdAlpha0" = "$\\mathrm{SD}\\left(\\alpha_{0i1}\\right)$",
    "ReSdBeta1" = "$\\mathrm{SD}\\left(\\beta_{1i1}\\right)$",
    "ReSdBeta2" = "$\\mathrm{SD}\\left(\\beta_{2i1}\\right)$",
    "ReCorAlpha0Beta1" = "$\\rho_{\\alpha_0,\\beta_1}$",
    "ReCorAlpha0Beta2" = "$\\rho_{\\alpha_0,\\beta_2}$",
    "ReCorBeta1Beta2" = "$\\rho_{\\beta_1,\\beta_2}$"
  )
  
  if (ParamName %in% names(Lookup)) {
    return(unname(Lookup[ParamName]))
  }
  
  ParamName
}

ParamOrderActg <- c(
  "Alpha0Mean",
  "EarlySlopeMean",
  "SlopeChangeMean",
  "LateSlopeMean",
  "MuTauPre",
  "SigmaTauPre",
  "MeanTauTn",
  "SdTauTn",
  "MuKappaPre",
  "SigmaKappaPre",
  "MeanKappaTn",
  "SdKappaTn",
  "SigmaResid",
  "Lambda",
  "Nu",
  "ReSdAlpha0",
  "ReSdBeta1",
  "ReSdBeta2",
  "ReCorAlpha0Beta1",
  "ReCorAlpha0Beta2",
  "ReCorBeta1Beta2"
)

SummBilin <- SummarizeDerivedActg(
  McmcObj = BilinearMcmc,
  ModelName = "Abrupt",
  DataList = DataList,
  HasKappa = FALSE
)

SummSoft <- SummarizeDerivedActg(
  McmcObj = SoftHingeMcmc,
  ModelName = "Smooth",
  DataList = DataList,
  HasKappa = TRUE
)

AllSummaries <- rbind(
  SummBilin,
  SummSoft
)

AllSummaries$LatexLabel <- sapply(AllSummaries$ParameterName, ParamToLatexActg)
AllSummaries$OrderKey <- match(AllSummaries$ParameterName, ParamOrderActg)

AllSummaries <- AllSummaries[!is.na(AllSummaries$OrderKey), ]
AllSummaries <- AllSummaries[order(AllSummaries$OrderKey), ]

FormatNumberActg <- function(Value) {
  ifelse(
    is.na(Value),
    "",
    formatC(Value, format = "f", digits = 3)
  )
}

AllSummaries$Median3 <- FormatNumberActg(AllSummaries$Median)
AllSummaries$Lower95_3 <- FormatNumberActg(AllSummaries$Lower95)
AllSummaries$Upper95_3 <- FormatNumberActg(AllSummaries$Upper95)

AllSummaries$CI95Left <- ifelse(
  AllSummaries$Lower95_3 == "",
  "",
  paste0("[", AllSummaries$Lower95_3, ";")
)

AllSummaries$CI95Right <- ifelse(
  AllSummaries$Upper95_3 == "",
  "",
  paste0(AllSummaries$Upper95_3, "]")
)

FinalForPaper <- AllSummaries[, c(
  "Model",
  "ParameterName",
  "LatexLabel",
  "Median3",
  "CI95Left",
  "CI95Right",
  "OrderKey"
)]

WideDf <- FinalForPaper %>%
  select(Model, LatexLabel, Median3, CI95Left, CI95Right, OrderKey) %>%
  pivot_wider(
    id_cols = c(LatexLabel, OrderKey),
    names_from = Model,
    values_from = c(Median3, CI95Left, CI95Right),
    values_fn = function(Value) Value[1]
  ) %>%
  mutate(BlankColumn = "") %>%
  arrange(OrderKey) %>%
  select(
    LatexLabel,
    Median3_Abrupt,
    CI95Left_Abrupt,
    CI95Right_Abrupt,
    BlankColumn,
    Median3_Smooth,
    CI95Left_Smooth,
    CI95Right_Smooth
  ) %>%
  rename(
    Median3Abrupt = Median3_Abrupt,
    CI95LeftAbrupt = CI95Left_Abrupt,
    CI95RightAbrupt = CI95Right_Abrupt,
    Median3Smooth = Median3_Smooth,
    CI95LeftSmooth = CI95Left_Smooth,
    CI95RightSmooth = CI95Right_Smooth
  )

WideDf[is.na(WideDf)] <- ""

BuildPosteriorRowActg <- function(Row) {
  paste0(
    "              ",
    Row$LatexLabel,
    " & ",
    Row$Median3Abrupt,
    " & ",
    Row$CI95LeftAbrupt,
    " & ",
    Row$CI95RightAbrupt,
    " &  & ",
    Row$Median3Smooth,
    " & ",
    Row$CI95LeftSmooth,
    " & ",
    Row$CI95RightSmooth,
    " \\\\ "
  )
}

TexRows <- vapply(
  seq_len(nrow(WideDf)),
  function(RowIndex) {
    BuildPosteriorRowActg(WideDf[RowIndex, ])
  },
  character(1)
)

write.csv(
  AllSummaries,
  "Viral_Load_Posterior_Summaries_Derived.csv",
  row.names = FALSE
)

write.csv(
  WideDf,
  "Viral_Load_Posterior_Summaries_Wide.csv",
  row.names = FALSE
)

writeLines(
  TexRows,
  "Viral_Load_Posterior_Summaries_Rows.tex"
)

PosteriorCaption <- paste0(
  "Posterior summaries for global parameters, derived truncated-normal summaries, ",
  "and derived random-effect standard deviations and correlations under the abrupt and smooth ",
  "changepoint models. Columns report the posterior median (Est.) and 95\\% Bayesian credible ",
  "interval (BCI). The quantities $\\mu_{\\tau,1}$, $\\sigma_{\\tau,1}$, ",
  "$\\mu_{\\kappa,1}$, and $\\sigma_{\\kappa,1}$ are pre-truncation parameters. ",
  "The quantities $\\bar{\\tau}_{1}$, $\\bar{\\kappa}_{1}$, ",
  "$\\mathrm{SD}\\left(\\tilde{\\tau}_{1}\\right)$, and ",
  "$\\mathrm{SD}\\left(\\tilde{\\kappa}_{1}\\right)$ are derived from the corresponding ",
  "truncated normal distributions. The quantities $\\rho_{\\alpha_0,\\beta_1}$, ",
  "$\\rho_{\\alpha_0,\\beta_2}$, and $\\rho_{\\beta_1,\\beta_2}$ denote correlations among ",
  "the subject-specific random effects."
)

PosteriorTableLines <- c(
  "\\begin{longtable}{l S[table-format=4.3] S[table-format=4.3] S[table-format=2.3] l S[table-format=4.3] S[table-format=4.3] S[table-format=2.3]}",
  paste0("            \\caption{", PosteriorCaption, "} \\label{tab:posterior-global}\\\\"),
  "            \\toprule",
  "            & \\multicolumn{7}{c}{{\\bf Changepoint Model}} \\\\",
  "            \\cline{2-8}",
  "            & \\multicolumn{3}{c}{{\\bf Abrupt}} & & \\multicolumn{3}{c}{{\\bf Smooth}} \\\\",
  "            \\cline{2-4} \\cline{6-8}",
  "            \\textbf{Parameter} &",
  "            \\textbf{Est.} &",
  "            \\multicolumn{2}{c}{{\\bf 95\\% BCI}} &",
  "            &",
  "            \\textbf{Est.} &",
  "            \\multicolumn{2}{c}{{\\bf 95\\% BCI}} \\\\",
  "            \\midrule",
  "            \\endfirsthead",
  "            ",
  "            \\multicolumn{8}{l}{\\textit{(Continued from previous page)}}\\\\",
  "            \\toprule",
  "            & \\multicolumn{7}{c}{{\\bf Changepoint Model}} \\\\",
  "            \\cline{2-8}",
  "            & \\multicolumn{3}{c}{{\\bf Abrupt}} & & \\multicolumn{3}{c}{{\\bf Smooth}} \\\\",
  "            \\cline{2-4} \\cline{6-8}",
  "            \\textbf{Parameter} &",
  "            \\textbf{Est.} &",
  "            \\multicolumn{2}{c}{{\\bf 95\\% BCI}} &",
  "            &",
  "            \\textbf{Est.} &",
  "            \\multicolumn{2}{c}{{\\bf 95\\% BCI}} \\\\",
  "            \\midrule",
  "            \\endhead",
  "            ",
  "            \\toprule",
  "            \\multicolumn{8}{r}{\\textit{(Continued on next page)}}\\\\",
  "            \\endfoot",
  "            ",
  "            \\bottomrule",
  "            \\endlastfoot",
  "            ",
  TexRows,
  "\\end{longtable}"
)

writeLines(
  PosteriorTableLines,
  "Viral_Load_Posterior_Summaries.tex"
)

############################################################
# Posterior mean slope curves per subject (soft hinge)
############################################################

SoftChainsList <- as.mcmc.list(SoftHingeMcmc)
SoftChains <- do.call(rbind, lapply(SoftChainsList, as.data.frame))

SoftSub <- SoftChains

NumSubjects <- DataList$N
SubjectIds <- sort(unique(Actg315$Patid))

TimeGridMonths <- seq(0, 6, by = 0.05)

SlopeCurveList <- vector("list", length = NumSubjects)

for (Index in seq_len(NumSubjects)) {
  ThisPatid <- SubjectIds[Index]
  
  Beta1Draws <- SoftSub[[paste0("Beta1[", Index, "]")]]
  Beta2Draws <- SoftSub[[paste0("Beta2[", Index, "]")]]
  TauDraws <- SoftSub[[paste0("Tau[",   Index, "]")]]
  KappaDraws <- SoftSub[[paste0("Kappa[", Index, "]")]]
  
  NumTimes <- length(TimeGridMonths)
  SlopeMean <- numeric(NumTimes)
  
  for (k in seq_len(NumTimes)) {
    TimeValue <- TimeGridMonths[k]
    DeltaT <- TimeValue - TauDraws
    Zk <- KappaDraws*DeltaT
    PhiZ <- pnorm(Zk)
    
    SlopeDraws <- Beta1Draws + Beta2Draws*PhiZ
    SlopeMean[k] <- mean(SlopeDraws, na.rm = TRUE)
  }
  
  SlopeCurveList[[Index]] <- data.frame(
    Patid = ThisPatid,
    Month = TimeGridMonths,
    SlopeMean = SlopeMean
  )
}

SlopeCurves <- bind_rows(SlopeCurveList)

SlopeCurves$PatidFactor <- factor(
  SlopeCurves$Patid,
  levels = sort(unique(Actg315$Patid))
)

SlopeSpaghettiPlot <- ggplot(
  SlopeCurves,
  aes(x = Month, y = SlopeMean, group = PatidFactor, colour = PatidFactor)
) +
  geom_line(
    linewidth = 0.7,
    alpha = 0.9
  ) +
  scale_color_manual(values = MyColors) +
  scale_x_continuous(
    limits = c(0, 6),
    breaks = 0:6
  ) +
  labs(
    x = "Months since baseline",
    y = expression("Rate of change (log"[10]*" RNA copies/mL / mo)")
  ) +
  ThemeProfile +
  theme(legend.position = "none")

pdf("ACTG315_SoftHinge_Spaghetti_Slope_PosteriorMean.pdf",
    width = 9, height = 7)
print(SlopeSpaghettiPlot)
dev.off()

############################################################
# Marginal residual checks
# - DHARMa QQ from marginal posterior predictive sims
# - PIT from marginal sims (histogram + normal QQ of qnorm(U))
############################################################

ExtractPosteriorMatrix <- function(McmcObj, NeededParams) {
  McmcList <- coda::as.mcmc.list(McmcObj)
  ChainMats <- lapply(McmcList, function(Mc) as.matrix(Mc))
  
  CommonCols <- Reduce(intersect, lapply(ChainMats, colnames))
  KeepCols <- intersect(NeededParams, CommonCols)
  
  ChainMats <- lapply(ChainMats, function(M) M[, KeepCols, drop = FALSE])
  Posterior <- do.call(rbind, ChainMats)
  
  list(Posterior = Posterior, ParamNames = colnames(Posterior))
}

BuildIndexHierarchical <- function(ParamNames, HasKappa = TRUE) {
  IxOne <- function(Name) match(Name, ParamNames)
  IxMany <- function(Names) match(Names, ParamNames)
  
  LCholNames <- c(
    "L_chol[1,1]", "L_chol[1,2]", "L_chol[1,3]",
    "L_chol[2,1]", "L_chol[2,2]", "L_chol[2,3]",
    "L_chol[3,1]", "L_chol[3,2]", "L_chol[3,3]"
  )
  
  Out <- list(
    SigmaResid = IxOne("Sigma_resid"),
    Lambda = IxOne("Lambda"),
    Nu = IxOne("Nu"),
    BetaBar = IxMany(c("Beta_RE_bar[1]", "Beta_RE_bar[2]", "Beta_RE_bar[3]")),
    LChol = IxMany(LCholNames),
    MuTau = IxOne("Mu_tau"),
    SigmaTau = IxOne("Sigma_tau")
  )
  
  if (HasKappa) {
    Out$MuKappa <- IxOne("Mu_kappa")
    Out$SigmaKappa <- IxOne("Sigma_kappa")
  }
  
  Out
}

RTruncNorm <- function(Num, Mean, Sd, Lower = -Inf, Upper = Inf) {
  if (!is.finite(Sd) || Sd <= 0) return(rep(Mean, Num))
  
  LowerP <- pnorm((Lower - Mean)/Sd)
  UpperP <- pnorm((Upper - Mean)/Sd)
  
  LowerP <- pmin(pmax(LowerP, .Machine$double.eps), 1 - .Machine$double.eps)
  UpperP <- pmin(pmax(UpperP, .Machine$double.eps), 1 - .Machine$double.eps)
  
  if (UpperP <= LowerP) return(rep(Mean, Num))
  
  U <- LowerP + runif(Num)*(UpperP - LowerP)
  U <- pmin(pmax(U, .Machine$double.eps), 1 - .Machine$double.eps)
  
  Mean + Sd*qnorm(U)
}

SimulateSkewTStdDirect <- function(NumObs, Lambda, Nu) {
  Lambda <- pmin(pmax(Lambda, -0.999), 0.999)
  Nu <- pmax(Nu, 2 + 1e-6)
  
  LogC <- lgamma((Nu + 1)/2) - 0.5*log(pi*(Nu - 2)) - lgamma(Nu/2)
  Cc <- exp(LogC)
  Aconst <- 4*Lambda*Cc*(Nu - 2)/(Nu - 1)
  Bconst <- sqrt(1 + 3*Lambda^2 - Aconst^2)
  Kfac <- sqrt(Nu/(Nu - 2))
  
  Pleft <- (1 - Lambda)/2
  U <- runif(NumObs)
  IsLeft <- U <= Pleft
  
  Ztilde <- numeric(NumObs)
  
  if (any(IsLeft)) {
    UL <- U[IsLeft]/(1 - Lambda)
    TL <- qt(UL, df = Nu)
    Ztilde[IsLeft] <- (1 - Lambda)*TL/Kfac
  }
  
  if (any(!IsLeft)) {
    UR <- (1 - U[!IsLeft])/(1 + Lambda)
    TR <- qt(UR, df = Nu)
    Ztilde[!IsLeft] <- -(1 + Lambda)*TR/Kfac
  }
  
  (Ztilde - Aconst)/Bconst
}

SimulateResponseMarginal <- function(
    PosteriorSamples,
    DataList,
    Ix,
    ModelType = c("Soft", "Bilinear"),
    Seed = 2026,
    KappaTol = 1e-4,
    ProgressEvery = 1000L
) {
  ModelType <- match.arg(ModelType)
  set.seed(Seed)
  
  NumDraws <- nrow(PosteriorSamples)
  NumObs <- DataList$Ntotal
  NumSubj <- DataList$N
  
  Id <- DataList$Id
  Time <- DataList$Month
  Upper <- DataList$Upper
  TauMax <- DataList$TauMax
  
  SimMat <- matrix(
    NA_real_,
    nrow = NumObs,
    ncol = NumDraws
  )
  
  for (s in seq_len(NumDraws)) {
    if (!is.null(ProgressEvery) &&
        is.finite(ProgressEvery) &&
        ProgressEvery > 0L &&
        s %% ProgressEvery == 0L) {
      message(
        "[Posterior predictive] ",
        ModelType,
        " draw ",
        s,
        " of ",
        NumDraws
      )
    }
    
    Theta <- PosteriorSamples[s, ]
    
    SigmaResid <- as.numeric(Theta[Ix$SigmaResid])
    Lambda <- as.numeric(Theta[Ix$Lambda])
    Nu <- as.numeric(Theta[Ix$Nu])
    
    BetaBar <- as.numeric(Theta[Ix$BetaBar])
    
    LVec <- as.numeric(Theta[Ix$LChol])
    LMat <- matrix(LVec, nrow = 3, ncol = 3, byrow = TRUE)
    LMat[is.na(LMat)] <- 0
    
    Prec <- LMat %*% t(LMat)
    Cov <- try(solve(Prec), silent = TRUE)
    if (inherits(Cov, "try-error")) {
      Cov <- diag(3)*1e6
    }
    
    V <- mvtnorm::rmvnorm(
      NumSubj,
      mean = BetaBar,
      sigma = Cov
    )
    
    Alpha0 <- V[, 1]
    Beta1 <- V[, 2]
    Beta2 <- V[, 3]
    
    MuTau <- as.numeric(Theta[Ix$MuTau])
    SigmaTau <- as.numeric(Theta[Ix$SigmaTau])
    
    Tau <- RTruncNorm(
      Num = NumSubj,
      Mean = MuTau,
      Sd = SigmaTau,
      Lower = 0,
      Upper = TauMax
    )
    
    if (ModelType == "Soft") {
      MuKappa <- as.numeric(Theta[Ix$MuKappa])
      SigmaKappa <- as.numeric(Theta[Ix$SigmaKappa])
      
      Kappa <- RTruncNorm(
        Num = NumSubj,
        Mean = MuKappa,
        Sd = SigmaKappa,
        Lower = 0,
        Upper = Inf
      )
    }
    
    TauObs <- Tau[Id]
    
    if (ModelType == "Bilinear") {
      H <- pmax(0, Time - TauObs)
    } else {
      KapObs <- Kappa[Id]
      
      H <- SoftHingeCenteredHinge(
        Time = Time,
        Tau = TauObs,
        Kappa = KapObs,
        KappaTol = KappaTol
      )
    }
    
    Mu <- Alpha0[Id] + Beta1[Id]*Time + Beta2[Id]*H
    
    Z <- SimulateSkewTStdDirect(
      NumObs = NumObs,
      Lambda = Lambda,
      Nu = Nu
    )
    
    Ylatent <- Mu + SigmaResid*Z
    Ysim <- ifelse(Ylatent <= Upper, Upper, Ylatent)
    
    SimMat[, s] <- Ysim
  }
  
  SimMat
}

BuildDharma <- function(SimMat, ObservedY) {
  ObservedY <- as.numeric(ObservedY)
  
  Pred <- rowMeans(SimMat, na.rm = TRUE)
  
  DHARMa::createDHARMa(
    simulatedResponse = SimMat,
    observedResponse = ObservedY,
    fittedPredictedResponse = Pred,
    integerResponse = FALSE
  )
}

PlotDharmaQq <- function(DharmaObj, FileName,
                         Width = 7, Height = 6,
                         BaseFontSize = 18, AxisLineWidth = 1.4,
                         PointCex = 0.55) {
  U <- as.numeric(DharmaObj$scaledResiduals)
  U <- U[is.finite(U)]
  U <- pmin(pmax(U, .Machine$double.eps), 1 - .Machine$double.eps)
  
  N <- length(U)
  Theoretical <- ppoints(N)
  Empirical <- sort(U)
  Lim <- range(c(Theoretical, Empirical), finite = TRUE)
  
  pdf(FileName, width = Width, height = Height)
  OldPar <- par(no.readonly = TRUE)
  on.exit({
    par(OldPar)
    dev.off()
  }, add = FALSE)
  
  par(
    ps = BaseFontSize,
    las = 1,
    bty = "l",
    lwd = AxisLineWidth,
    tcl = -0.25,
    mgp = c(2.3, 0.8, 0),
    col.axis = "black",
    col.lab = "black",
    fg = "black"
  )
  
  plot(
    Theoretical, Empirical,
    pch = 16,
    cex = PointCex,
    col = "blue",
    xlim = Lim,
    ylim = Lim,
    xlab = "Expected",
    ylab = "Observed"
  )
  
  abline(a = 0, b = 1, lwd = AxisLineWidth, col = "black")
  box(bty = "l", lwd = AxisLineWidth, col = "black")
}

PlotPitHistogram <- function(UAll, FileName,
                             Breaks = 50, Width = 7, Height = 6,
                             BaseFontSize = 18, AxisLineWidth = 1.4) {
  pdf(FileName, width = Width, height = Height)
  OldPar <- par(no.readonly = TRUE)
  on.exit({
    par(OldPar)
    dev.off()
  }, add = FALSE)
  
  par(
    ps = BaseFontSize,
    las = 1,
    bty = "l",
    lwd = AxisLineWidth,
    tcl = -0.25,
    mgp = c(2.3, 0.8, 0),
    col.axis = "black",
    col.lab = "black",
    fg = "black"
  )
  
  hist(
    UAll,
    breaks = Breaks,
    col = "white",
    border = "black",
    main = "",
    xlab = "u",
    ylab = "Count"
  )
  
  box(bty = "l", lwd = AxisLineWidth, col = "black")
}

PlotPitNormalQq <- function(UAll, FileName,
                            Width = 7, Height = 6,
                            BaseFontSize = 18, AxisLineWidth = 1.4,
                            PointCex = 0.55) {
  ZAll <- qnorm(UAll)
  ZAll <- ZAll[is.finite(ZAll)]
  
  N <- length(ZAll)
  Theoretical <- qnorm(ppoints(N))
  Empirical <- sort(ZAll)
  Lim <- range(c(Theoretical, Empirical), finite = TRUE)
  
  pdf(FileName, width = Width, height = Height)
  OldPar <- par(no.readonly = TRUE)
  on.exit({
    par(OldPar)
    dev.off()
  }, add = FALSE)
  
  par(
    ps = BaseFontSize,
    las = 1,
    bty = "l",
    lwd = AxisLineWidth,
    tcl = -0.25,
    mgp = c(2.3, 0.8, 0),
    col.axis = "black",
    col.lab = "black",
    fg = "black"
  )
  
  plot(
    Theoretical, Empirical,
    pch = 16,
    cex = PointCex,
    col = "blue",
    xlim = Lim,
    ylim = Lim,
    xlab = "Theoretical quantiles",
    ylab = "Empirical quantiles"
  )
  
  abline(a = 0, b = 1, lwd = AxisLineWidth, col = "black")
  box(bty = "l", lwd = AxisLineWidth, col = "black")
}

ComputePitFromSimMatRandomized <- function(SimMat, ObservedY, Seed = 2025) {
  set.seed(Seed)
  
  ObservedY <- as.numeric(ObservedY)
  
  FLower <- rowMeans(SimMat < ObservedY, na.rm = TRUE)
  FUpper <- rowMeans(SimMat <= ObservedY, na.rm = TRUE)
  
  U <- FLower + runif(length(ObservedY))*(FUpper - FLower)
  pmin(pmax(U, .Machine$double.eps), 1 - .Machine$double.eps)
}

LCholNames <- c(
  "L_chol[1,1]", "L_chol[1,2]", "L_chol[1,3]",
  "L_chol[2,1]", "L_chol[2,2]", "L_chol[2,3]",
  "L_chol[3,1]", "L_chol[3,2]", "L_chol[3,3]"
)

NeededSoft <- c(
  "Sigma_resid", "Lambda", "Nu",
  "Beta_RE_bar[1]", "Beta_RE_bar[2]", "Beta_RE_bar[3]",
  LCholNames,
  "Mu_tau", "Sigma_tau",
  "Mu_kappa", "Sigma_kappa"
)

NeededBilin <- c(
  "Sigma_resid", "Lambda", "Nu",
  "Beta_RE_bar[1]", "Beta_RE_bar[2]", "Beta_RE_bar[3]",
  LCholNames,
  "Mu_tau", "Sigma_tau"
)

ExtSoft <- ExtractPosteriorMatrix(SoftHingeMcmc, NeededSoft)
IxSoft <- BuildIndexHierarchical(ExtSoft$ParamNames, HasKappa = TRUE)

ExtBilin <- ExtractPosteriorMatrix(BilinearMcmc, NeededBilin)
IxBilin <- BuildIndexHierarchical(ExtBilin$ParamNames, HasKappa = FALSE)

SimSoftMarg <- SimulateResponseMarginal(
  PosteriorSamples = ExtSoft$Posterior,
  DataList = DataList,
  Ix = IxSoft,
  ModelType = "Soft",
  Seed = 2027,
  ProgressEvery = 1000L
)

SimBilinMarg <- SimulateResponseMarginal(
  PosteriorSamples = ExtBilin$Posterior,
  DataList = DataList,
  Ix = IxBilin,
  ModelType = "Bilinear",
  Seed = 2028,
  ProgressEvery = 1000L
)

PosteriorPredictiveDrawSummary <- data.frame(
  Model = c("Abrupt", "Smooth"),
  PosteriorPredictiveReplicates = c(
    ncol(SimBilinMarg),
    ncol(SimSoftMarg)
  )
)

print(PosteriorPredictiveDrawSummary)

write.csv(
  PosteriorPredictiveDrawSummary,
  "ACTG315_PosteriorPredictiveDrawSummary.csv",
  row.names = FALSE
)

DharmaSoftMarg <- BuildDharma(SimMat = SimSoftMarg, ObservedY = DataList$Y)
DharmaBilinMarg <- BuildDharma(SimMat = SimBilinMarg, ObservedY = DataList$Y)

PlotDharmaQq(
  DharmaObj = DharmaSoftMarg,
  FileName = "Viral_Load_DHARMa_SoftHinge_Marginal_QQ.pdf"
)

PlotDharmaQq(
  DharmaObj = DharmaBilinMarg,
  FileName = "Viral_Load_DHARMa_Bilinear_Marginal_QQ.pdf"
)

PitSoftU <- ComputePitFromSimMatRandomized(
  SimMat = SimSoftMarg,
  ObservedY = DataList$Y,
  Seed = 2025
)

PitBilinU <- ComputePitFromSimMatRandomized(
  SimMat = SimBilinMarg,
  ObservedY = DataList$Y,
  Seed = 2026
)

PlotPitHistogram(
  UAll = PitSoftU,
  FileName = "Viral_Load_PIT_SoftHinge_Marginal.pdf"
)

PlotPitHistogram(
  UAll = PitBilinU,
  FileName = "Viral_Load_PIT_Bilinear_Marginal.pdf"
)

PlotPitNormalQq(
  UAll = PitSoftU,
  FileName = "Viral_Load_PIT_SoftHinge_Marginal_QQNorm.pdf"
)

PlotPitNormalQq(
  UAll = PitBilinU,
  FileName = "Viral_Load_PIT_Bilinear_Marginal_QQNorm.pdf"
)

############################################################
# By-patient fitted profiles: abrupt vs smooth changepoint
############################################################

PrepareObservedProfiles <- function(ActgData) {
  Out <- ActgData
  
  Out$PatidFactor <- factor(
    Out$Patid,
    levels = sort(unique(Out$Patid))
  )
  
  Out$ObservationType <- ifelse(
    Out$Threshold == 0,
    "Censored at LLOQ",
    "Observed"
  )
  
  Out$ObservationType <- factor(
    Out$ObservationType,
    levels = c("Observed", "Censored at LLOQ")
  )
  
  Out[order(Out$Patid, Out$Month), ]
}

ExtractNeededDraws <- function(McmcObj, NeededPars, ModelName) {
  McmcList <- coda::as.mcmc.list(McmcObj)
  AvailablePars <- colnames(as.matrix(McmcList[[1]]))
  MissingPars <- setdiff(NeededPars, AvailablePars)
  
  if (length(MissingPars) > 0) {
    stop(
      ModelName,
      " is missing these parameters: ",
      paste(MissingPars, collapse = ", ")
    )
  }
  
  do.call(
    rbind,
    lapply(
      McmcList,
      function(Chain) {
        as.matrix(Chain[, NeededPars, drop = FALSE])
      }
    )
  )
}

GetPosteriorDrawMatrix <- function(Draws, ParamName, NumSubjects) {
  ParamCols <- paste0(ParamName, "[", seq_len(NumSubjects), "]")
  Draws[, ParamCols, drop = FALSE]
}

SoftHingeCenteredProfileMatrix <- function(TimeGrid, TauDraws, KappaDraws, KappaTol = 1e-4) {
  TimeGrid <- as.numeric(TimeGrid)
  TauDraws <- as.numeric(TauDraws)
  KappaDraws <- as.numeric(KappaDraws)
  
  NumDraws <- length(TauDraws)
  NumTimes <- length(TimeGrid)
  
  TimeMat <- matrix(TimeGrid, nrow = NumDraws, ncol = NumTimes, byrow = TRUE)
  TauMat <- matrix(TauDraws, nrow = NumDraws, ncol = NumTimes)
  KappaMat <- matrix(KappaDraws, nrow = NumDraws, ncol = NumTimes)
  
  DeltaT <- TimeMat - TauMat
  Delta0 <- -TauMat
  
  Out <- matrix(NA_real_, nrow = NumDraws, ncol = NumTimes)
  
  UseApprox <- KappaDraws < KappaTol
  UseExact <- !UseApprox
  
  if (any(UseExact)) {
    ZT <- KappaMat[UseExact, , drop = FALSE]*DeltaT[UseExact, , drop = FALSE]
    Z0 <- KappaMat[UseExact, , drop = FALSE]*Delta0[UseExact, , drop = FALSE]
    
    HT <- DeltaT[UseExact, , drop = FALSE]*pnorm(ZT) +
      dnorm(ZT)/KappaMat[UseExact, , drop = FALSE]
    
    H0 <- Delta0[UseExact, , drop = FALSE]*pnorm(Z0) +
      dnorm(Z0)/KappaMat[UseExact, , drop = FALSE]
    
    Out[UseExact, ] <- HT - H0
  }
  
  if (any(UseApprox)) {
    Phi0 <- dnorm(0)
    
    Out[UseApprox, ] <- 0.5*TimeMat[UseApprox, , drop = FALSE] +
      0.5*Phi0*KappaMat[UseApprox, , drop = FALSE]*
      (
        DeltaT[UseApprox, , drop = FALSE]^2 -
          Delta0[UseApprox, , drop = FALSE]^2
      )
  }
  
  Out
}

BuildPatientOverlayCurves <- function(
    ActgData,
    BilinearMcmc,
    SoftHingeMcmc,
    TimeGrid = seq(0, max(ActgData$Month, na.rm = TRUE), by = 0.05)
) {
  SubjectIds <- sort(unique(ActgData$Patid))
  NumSubjects <- length(SubjectIds)
  NumTimes <- length(TimeGrid)
  
  NeededBilinear <- c(
    paste0("Alpha0[", seq_len(NumSubjects), "]"),
    paste0("Beta1[", seq_len(NumSubjects), "]"),
    paste0("Beta2[", seq_len(NumSubjects), "]"),
    paste0("Tau[", seq_len(NumSubjects), "]")
  )
  
  NeededSoft <- c(
    paste0("Alpha0[", seq_len(NumSubjects), "]"),
    paste0("Beta1[", seq_len(NumSubjects), "]"),
    paste0("Beta2[", seq_len(NumSubjects), "]"),
    paste0("Tau[", seq_len(NumSubjects), "]"),
    paste0("Kappa[", seq_len(NumSubjects), "]")
  )
  
  BilinearDraws <- ExtractNeededDraws(
    McmcObj = BilinearMcmc,
    NeededPars = NeededBilinear,
    ModelName = "Abrupt model"
  )
  
  SoftDraws <- ExtractNeededDraws(
    McmcObj = SoftHingeMcmc,
    NeededPars = NeededSoft,
    ModelName = "Smooth model"
  )
  
  AbruptAlpha <- GetPosteriorDrawMatrix(BilinearDraws, "Alpha0", NumSubjects)
  AbruptBeta1 <- GetPosteriorDrawMatrix(BilinearDraws, "Beta1", NumSubjects)
  AbruptBeta2 <- GetPosteriorDrawMatrix(BilinearDraws, "Beta2", NumSubjects)
  AbruptTau <- GetPosteriorDrawMatrix(BilinearDraws, "Tau", NumSubjects)
  
  SmoothAlpha <- GetPosteriorDrawMatrix(SoftDraws, "Alpha0", NumSubjects)
  SmoothBeta1 <- GetPosteriorDrawMatrix(SoftDraws, "Beta1", NumSubjects)
  SmoothBeta2 <- GetPosteriorDrawMatrix(SoftDraws, "Beta2", NumSubjects)
  SmoothTau <- GetPosteriorDrawMatrix(SoftDraws, "Tau", NumSubjects)
  SmoothKappa <- GetPosteriorDrawMatrix(SoftDraws, "Kappa", NumSubjects)
  
  CurveList <- vector("list", length = 2*NumSubjects)
  ListIndex <- 1L
  
  for (s in seq_len(NumSubjects)) {
    ThisPatid <- SubjectIds[s]
    
    ##########################################################
    # Abrupt model: pointwise posterior median fitted curve
    ##########################################################
    
    NumAbruptDraws <- nrow(AbruptAlpha)
    TimeMatAbrupt <- matrix(
      TimeGrid,
      nrow = NumAbruptDraws,
      ncol = NumTimes,
      byrow = TRUE
    )
    
    AbruptHinge <- pmax(
      0,
      sweep(TimeMatAbrupt, 1, AbruptTau[, s], "-")
    )
    
    AbruptMeanDraws <- AbruptAlpha[, s] +
      AbruptBeta1[, s]*TimeMatAbrupt +
      AbruptBeta2[, s]*AbruptHinge
    
    CurveList[[ListIndex]] <- data.frame(
      Patid = ThisPatid,
      SubjectIndex = s,
      Month = TimeGrid,
      Median = apply(AbruptMeanDraws, 2, median, na.rm = TRUE),
      Model = "Abrupt"
    )
    
    ListIndex <- ListIndex + 1L
    
    ##########################################################
    # Smooth model: pointwise posterior median fitted curve
    ##########################################################
    
    NumSmoothDraws <- nrow(SmoothAlpha)
    TimeMatSmooth <- matrix(
      TimeGrid,
      nrow = NumSmoothDraws,
      ncol = NumTimes,
      byrow = TRUE
    )
    
    SmoothHinge <- SoftHingeCenteredProfileMatrix(
      TimeGrid = TimeGrid,
      TauDraws = SmoothTau[, s],
      KappaDraws = SmoothKappa[, s]
    )
    
    SmoothMeanDraws <- SmoothAlpha[, s] +
      SmoothBeta1[, s]*TimeMatSmooth +
      SmoothBeta2[, s]*SmoothHinge
    
    CurveList[[ListIndex]] <- data.frame(
      Patid = ThisPatid,
      SubjectIndex = s,
      Month = TimeGrid,
      Median = apply(SmoothMeanDraws, 2, median, na.rm = TRUE),
      Model = "Smooth"
    )
    
    ListIndex <- ListIndex + 1L
  }
  
  Curves <- bind_rows(CurveList)
  
  Curves$PatidFactor <- factor(
    Curves$Patid,
    levels = SubjectIds
  )
  
  Curves$Model <- factor(
    Curves$Model,
    levels = c("Abrupt", "Smooth")
  )
  
  Curves
}

PlotPatientOverlayPages <- function(
    ObservedData,
    FitCurves,
    FileName = "ACTG315_Patient_Fits_Abrupt_vs_Smooth.pdf",
    PatientsPerPage = 12,
    NumCols = 4
) {
  SubjectIds <- sort(unique(ObservedData$Patid))
  PageId <- ceiling(seq_along(SubjectIds)/PatientsPerPage)
  PatientPages <- split(SubjectIds, PageId)
  
  pdf(FileName, width = 12, height = 9)
  
  for (ThisPage in seq_along(PatientPages)) {
    PageSubjects <- PatientPages[[ThisPage]]
    
    ObsPage <- ObservedData[ObservedData$Patid %in% PageSubjects, ]
    FitPage <- FitCurves[FitCurves$Patid %in% PageSubjects, ]
    
    PlotObj <- ggplot() +
      geom_hline(
        yintercept = 2,
        linewidth = 0.35,
        linetype = "dotted",
        colour = "grey35"
      ) +
      geom_line(
        data = FitPage,
        aes(
          x = Month,
          y = Median,
          colour = Model,
          linetype = Model
        ),
        linewidth = 0.75
      ) +
      geom_point(
        data = ObsPage,
        aes(
          x = Month,
          y = Log10RNAcens,
          shape = ObservationType
        ),
        size = 1.8,
        stroke = 0.75,
        colour = "black",
        fill = "white"
      ) +
      facet_wrap(
        ~ PatidFactor,
        ncol = NumCols
      ) +
      scale_colour_manual(
        values = c(
          "Abrupt" = "grey25",
          "Smooth" = "blue"
        ),
        drop = FALSE
      ) +
      scale_linetype_manual(
        values = c(
          "Abrupt" = "dashed",
          "Smooth" = "solid"
        ),
        drop = FALSE
      ) +
      scale_shape_manual(
        limits = c("Observed", "Censored at LLOQ"),
        values = c(
          "Observed" = 16,
          "Censored at LLOQ" = 25
        ),
        drop = FALSE
      ) +
      scale_x_continuous(
        breaks = 0:6
      ) +
      coord_cartesian(
        ylim = c(0, 6.5)
      ) +
      labs(
        x = "Months since baseline",
        y = expression(log[10] ~ RNA ~ copies/mL),
        colour = "Model",
        linetype = "Model",
        shape = "Observation"
      ) +
      guides(
        colour = guide_legend(order = 1),
        linetype = guide_legend(order = 1),
        shape = guide_legend(order = 2)
      ) +
      theme_minimal(base_size = 15) +
      theme(
        panel.grid = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        legend.position = "bottom",
        legend.box = "horizontal",
        strip.text = element_text(face = "bold"),
        plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
      )
    
    print(PlotObj)
  }
  
  dev.off()
  
  invisible(FileName)
}

PlotSinglePatientOverlay <- function(
    ObservedData,
    FitCurves,
    PatientId,
    FileName = paste0("ACTG315_Patient_", PatientId, "_Abrupt_vs_Smooth.pdf")
) {
  ObsPatient <- ObservedData[ObservedData$Patid == PatientId, ]
  FitPatient <- FitCurves[FitCurves$Patid == PatientId, ]
  
  PlotObj <- ggplot() +
    geom_hline(
      yintercept = 2,
      linewidth = 0.45,
      linetype = "dotted",
      colour = "grey35"
    ) +
    geom_line(
      data = FitPatient,
      aes(
        x = Month,
        y = Median,
        colour = Model,
        linetype = Model
      ),
      linewidth = 1.0
    ) +
    geom_point(
      data = ObsPatient,
      aes(
        x = Month,
        y = Log10RNAcens,
        shape = ObservationType
      ),
      size = 2.4,
      stroke = 0.8,
      colour = "black",
      fill = "white"
    ) +
    scale_colour_manual(
      values = c(
        "Abrupt" = "grey25",
        "Smooth" = "blue"
      ),
      drop = FALSE
    ) +
    scale_linetype_manual(
      values = c(
        "Abrupt" = "dashed",
        "Smooth" = "solid"
      ),
      drop = FALSE
    ) +
    scale_shape_manual(
      limits = c("Observed", "Censored at LLOQ"),
      values = c(
        "Observed" = 16,
        "Censored at LLOQ" = 25
      ),
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = 0:6
    ) +
    coord_cartesian(
      ylim = c(0, 6.5)
    ) +
    labs(
      x = "Months since baseline",
      y = expression(log[10] ~ RNA ~ copies/mL),
      colour = "Model",
      linetype = "Model",
      shape = "Observation"
    ) +
    guides(
      colour = guide_legend(order = 1),
      linetype = guide_legend(order = 1),
      shape = guide_legend(order = 2)
    ) +
    theme_minimal(base_size = 17) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.ticks = element_line(colour = "black"),
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
    )
  
  ggsave(FileName, PlotObj, width = 9.5, height = 8.2)
  
  PlotObj
}

############################################################
# Build and save by-patient plots
############################################################

ObservedProfiles <- PrepareObservedProfiles(
  ActgData = Actg315
)

PlotTimeMax <- max(Actg315$Month, na.rm = TRUE)

PatientFitCurves <- BuildPatientOverlayCurves(
  ActgData = Actg315,
  BilinearMcmc = BilinearMcmc,
  SoftHingeMcmc = SoftHingeMcmc,
  TimeGrid = seq(0, PlotTimeMax, by = 0.05)
)

write.csv(
  PatientFitCurves,
  "ACTG315_Patient_Fit_Curves_Abrupt_vs_Smooth.csv",
  row.names = FALSE
)

PlotPatientOverlayPages(
  ObservedData = ObservedProfiles,
  FitCurves = PatientFitCurves,
  FileName = "ACTG315_Patient_Fits_Abrupt_vs_Smooth.pdf",
  PatientsPerPage = 12,
  NumCols = 4
)

SelectedPatients <- intersect(
  c(7, 10, 33, 46),
  sort(unique(Actg315$Patid))
)

for (ThisPatient in SelectedPatients) {
  PlotSinglePatientOverlay(
    ObservedData = ObservedProfiles,
    FitCurves = PatientFitCurves,
    PatientId = ThisPatient,
    FileName = paste0(
      "ACTG315_Patient_",
      ThisPatient,
      "_Abrupt_vs_Smooth.pdf"
    )
  )
}

############################################################
# JAGS runtime information
############################################################

FindRuntimeFields <- function(Object, ObjectName = "Object") {
  CatLine <- function(...) cat(..., "\n")
  
  CatLine("\n==============================")
  CatLine(ObjectName)
  CatLine("==============================")
  
  ObjectNames <- names(Object)
  AttributeNames <- names(attributes(Object))
  
  RuntimeNames <- grep(
    "time|runtime|elapsed|duration",
    ObjectNames,
    value = TRUE,
    ignore.case = TRUE
  )
  
  RuntimeAttrNames <- grep(
    "time|runtime|elapsed|duration",
    AttributeNames,
    value = TRUE,
    ignore.case = TRUE
  )
  
  CatLine("Possible object fields:")
  print(RuntimeNames)
  
  if (length(RuntimeNames) > 0) {
    for (Nm in RuntimeNames) {
      CatLine("\n$", Nm, ":")
      print(Object[[Nm]])
    }
  }
  
  CatLine("\nPossible attributes:")
  print(RuntimeAttrNames)
  
  if (length(RuntimeAttrNames) > 0) {
    for (Nm in RuntimeAttrNames) {
      CatLine("\nattr:", Nm)
      print(attr(Object, Nm))
    }
  }
  
  invisible(
    list(
      Fields = RuntimeNames,
      Attributes = RuntimeAttrNames
    )
  )
}

FindRuntimeFields(BilinearMcmc, "Abrupt model")
FindRuntimeFields(SoftHingeMcmc, "Smooth model")

FormatElapsed <- function(x) {
  Seconds <- as.numeric(x, units = "secs")
  
  Hours <- floor(Seconds/3600)
  Minutes <- floor((Seconds - 3600*Hours)/60)
  Secs <- Seconds - 3600*Hours - 60*Minutes
  
  sprintf("%d h %d min %.0f sec", Hours, Minutes, Secs)
}

RuntimeSummary <- data.frame(
  Model = c("Abrupt", "Smooth"),
  ElapsedSeconds = c(
    as.numeric(BilinearMcmc$timetaken, units = "secs"),
    as.numeric(SoftHingeMcmc$timetaken, units = "secs")
  ),
  ElapsedTime = c(
    FormatElapsed(BilinearMcmc$timetaken),
    FormatElapsed(SoftHingeMcmc$timetaken)
  )
)

RuntimeSummary