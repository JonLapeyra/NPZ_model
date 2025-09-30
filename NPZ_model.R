
# NPZ  model ####
#(mg C / mg N / mg Si units)
# P1 (diatoms): silica + nitrogen limited (Liebig min)
# P2 (dinoflagellates): nitrogen limited only
# Two panels per scenario: biomass & growth rates

#Package installation and library loading####

install.packages("deSolve")
library(deSolve)

# ---------- Core model ----------
np2pz_model <- function(t, state, pars) {
  with(as.list(c(state, pars)), {
    eps <- 1e-9
    
    # Non-negative guards for Monod terms
    N_eff <- pmax(N, 0)
    S_eff <- pmax(S, 0)
    
    # Species-specific light limitation
    fI1 <- 1 - exp(-I / Ik1)   # diatoms
    fI2 <- 1 - exp(-I / Ik2)   # dinos
    
    # Nutrient / silica limitations
    fN1  <- N_eff / (KN1 + N_eff)      # diatoms to N
    fN2  <- N_eff / (KN2 + N_eff)      # dinos to N
    fSi1 <- S_eff / (KSi1 + S_eff)     # diatoms to Si
    
    # Liebig min for diatoms; dinos only N-limited
    lim1 <- pmin(fN1, fSi1)
    lim2 <- fN2
    
    # Primary production (mg C m^-3 d^-1)
    Prod1 <- mu1 * fI1 * lim1 * P1
    Prod2 <- mu2 * fI2 * lim2 * P2
    
    # Zooplankton grazing (Holling II, preference; choose denominator weighting)
    Pden <- if (weighted_den) (w1 * P1 + w2 * P2) else (P1 + P2)
    G1   <- gmax * (w1 * P1) * Z / (Kg + Pden + eps)
    G2   <- gmax * (w2 * P2) * Z / (Kg + Pden + eps)
    Gsum <- G1 + G2
    
    # Remineralization (fraction of mortality returns to inorganic pools)
    RemC  <- rC * (mP1 * P1 + mP2 * P2 + mZ * Z)     # mg C m^-3 d^-1
    RemN  <- RemC / qCN_remin                        # mg N m^-3 d^-1
    RemSi <- rSi * (mP1 * P1) / qCSi1                # mg Si m^-3 d^-1 (from diatoms only)
    
    # Mixing (relaxation to external)
    dN_mix <- kmix * (N_ext - N)
    dS_mix <- kmix * (S_ext - S)
    dP1_mix <- -kmix * P1
    dP2_mix <- -kmix * P2
    dZ_mix  <- -kmix * Z
    
    # Stoichiometric uptakes
    dN_uptake <- -(Prod1 / qCN1 + Prod2 / qCN2)
    dS_uptake <- -(Prod1 / qCSi1)                    # only diatoms draw Si
    
    # ODEs
    dN  <- dN_uptake + RemN  + dN_mix
    dS  <- dS_uptake + RemSi + dS_mix
    dP1 <- Prod1 - G1 - mP1 * P1 + dP1_mix
    dP2 <- Prod2 - G2 - mP2 * P2 + dP2_mix
    dZ  <- eg * Gsum - mZ * Z + dZ_mix
    
    list(c(dN, dS, dP1, dP2, dZ),
         c(fI1=fI1, fI2=fI2, fN1=fN1, fSi1=fSi1, fN2=fN2,
           Prod1=Prod1, Prod2=Prod2, G1=G1, G2=G2,
           dP1_dt=dP1, dP2_dt=dP2, dZ_dt=dZ))
  })
}

# ---------- Plot helpers ----------
plot_biomass <- function(out, title_txt, pulse_day = NULL) {
  t <- out[,"time"]; N <- out[,"N"]; S <- out[,"S"]; P1 <- out[,"P1"]; P2 <- out[,"P2"]; Z <- out[,"Z"]
  plot(t, P1, type="n", xlab="Time (days)",
       ylab="Biomass / Conc. (mg C or mg N/Si m^-3)",
       ylim = range(c(P1,P2,Z,N,S), na.rm=TRUE))
  if (!is.null(pulse_day)) abline(v = pulse_day, lty = 2)
  lines(t, P1, col="forestgreen", lwd=2)        # Diatoms
  lines(t, P2, col="blue",        lwd=2, lty=2) # Dinoflagellates
  lines(t, Z,  col="red",         lwd=2, lty=3) # Zooplankton
  lines(t, N,  col="black",       lwd=2, lty=4) # Nitrogen
  lines(t, S,  col="darkgray",    lwd=2, lty=5) # Silica
  legend("topright",
         legend=c("Diatoms (P1) [mg C m^-3]","Dinoflagellates (P2) [mg C m^-3]",
                  "Zooplankton (Z) [mg C m^-3]","Nutrients (N) [mg N m^-3]","Silica (S) [mg Si m^-3]"),
         col=c("forestgreen","blue","red","black","darkgray"),
         lwd=2, lty=c(1,2,3,4,5), bty="n")
  title(title_txt)
}

plot_growth <- function(out, subtitle_txt, pulse_day = NULL) {
  t <- out[,"time"]
  dP1 <- out[,"dP1_dt"]; dP2 <- out[,"dP2_dt"]; dZ <- out[,"dZ_dt"]
  plot(t, dP1, type="n", xlab="Time (days)",
       ylab="Growth rate (mg C m^-3 d^-1)",
       ylim = range(c(dP1, dP2, dZ), na.rm=TRUE))
  abline(h=0, lty=3)
  if (!is.null(pulse_day)) abline(v = pulse_day, lty = 2)
  lines(t, dP1, col="forestgreen", lwd=2)
  lines(t, dP2, col="blue",        lwd=2, lty=2)
  lines(t, dZ,  col="red",         lwd=2, lty=3)
  legend("topright",
         legend=c("dP1/dt (diatoms)","dP2/dt (dinoflagellates)","dZ/dt (zooplankton)"),
         col=c("forestgreen","blue","red"), lwd=2, lty=c(1,2,3), bty="n")
  title(subtitle_txt)
}

# ---------- Runner (supports N & Si pulses on chosen day) ----------
run_and_plot <- function(state, pars, times, main_title,
                         pulse_amount_mgN = NULL, pulse_amount_mgSi = NULL,
                         pulse_day = 8) {
  events_df <- NULL
  if (!is.null(pulse_amount_mgN) && pulse_amount_mgN != 0)
    events_df <- rbind(events_df, data.frame(var="N", time=pulse_day, value=pulse_amount_mgN, method="add"))
  if (!is.null(pulse_amount_mgSi) && pulse_amount_mgSi != 0)
    events_df <- rbind(events_df, data.frame(var="S", time=pulse_day, value=pulse_amount_mgSi, method="add"))
  events <- if (is.null(events_df)) NULL else list(data = events_df)
  
  out <- ode(y = state, times = times, func = np2pz_model, parms = pars,
             method = "lsoda", events = events)
  
  par(mfrow=c(2,1), mar=c(4,4,2,1))
  plot_biomass(out, main_title, if (!is.null(events)) pulse_day else NULL)
  plot_growth(out, "Growth rates (mg C m^-3 d^-1)", if (!is.null(events)) pulse_day else NULL)
  invisible(out)
}

# ---------- Base parameters (tuned for visible predator–prey within 15 d) ----------

base_pars <- list(
  # Light forcing & photosynthesis response
  I   = 200,   # Irradiance driver (sets potential light supply); ↑I → faster potential growth.
  Ik1 = 90,    # Diatom light half-sat; lower = better low-light use (reaches fI sooner).
  Ik2 = 110,   # Dino light half-sat; higher = needs more light for same fI.
  
  # Phytoplankton intrinsic traits
  mu1 = 1.2,   # Max specific growth rate of diatoms (d^-1).
  mu2 = 0.6,   # Max specific growth rate of dinoflagellates (d^-1).
  KN1 = 0.5,   # N half-saturation for diatoms (mg N m^-3); lower = higher N affinity.
  KN2 = 0.1,   # N half-saturation for dinos (mg N m^-3); lower = higher N affinity.
  
  # Silica limitation (diatoms only)
  KSi1  = 0.5, # Si half-saturation for diatoms (mg Si m^-3); lower = higher Si affinity.
  qCSi1 = 6.6, # C:Si requirement for diatoms (mg C per mg Si). ↓qCSi1 ⇒ more Si needed per C produced.
  rSi   = 0.6, # Fraction of diatom silica returned to dissolved S upon mortality (0–1).
  
  # Grazing functional response (Holling II)
  gmax = 1.2,  # Max grazing rate at high prey (d^-1).
  Kg   = 3.5,  # Half-sat prey biomass for grazing (mg C m^-3); lower = strong grazing at low prey.
  w1   = 1.0,  # Grazer preference multiplier for diatoms (numerator); >1 biases intake toward P1.
  w2   = 1.0,  # Grazer preference multiplier for dinos (numerator); >1 biases intake toward P2.
  eg   = 0.35, # Zooplankton growth efficiency (assimilated C / ingested C), dimensionless.
  weighted_den = FALSE,  # If TRUE: denominator uses w1*P1+w2*P2; if FALSE: uses P1+P2 (prefs boost intake more).
  
  # Linear (non-grazing) mortalities
  mP1 = 0.05,  # Diatom mortality & linear losses (d^-1).
  mP2 = 0.05,  # Dino mortality & linear losses (d^-1).
  mZ  = 0.04,  # Zooplankton mortality (d^-1).
  
  # Stoichiometry & remineralization to inorganic pools
  rC = 0.6,       # Fraction of dead organic C remineralized (to N and, for P1, to Si), 0–1.
  qCN1 = 6.6,     # Diatom C:N (mg C per mg N) linking production to N uptake.
  qCN2 = 6.6,     # Dino   C:N (mg C per mg N) linking production to N uptake.
  qCN_remin = 6.6,# C:N of remineralized organic matter used to return N to the pool.
  
  # Physical exchange / external supplies (box–reservoir mixing)
  kmix = 0.01, # Exchange rate with external reservoir (d^-1); ↑kmix = faster relaxation.
  N_ext = 0,   # External dissolved inorganic N (mg N m^-3) the box relaxes toward via kmix.
  S_ext = 0    # External dissolved silica S (mg Si m^-3) the box relaxes toward via kmix.
)


# ---------- Time grid ----------
times <- seq(0, 15, by = 0.1)

# ---------- Scenario 1: High N & Si → diatom bloom then grazer clamp ----------
pars1 <- base_pars
pars1$I <- 250
pars1$mu1 <- 1.3; pars1$mu2 <- 0.5
pars1$KN1 <- 0.6; pars1$KN2 <- 0.15
pars1$w1 <- 1.4; pars1$w2 <- 0.9      # grazers prefer diatoms here
state1 <- c(N=8, S=6, P1=2, P2=1, Z=0.5)

out1 <- run_and_plot(
  state = state1, pars = pars1, times = times,
  main_title = "S1: Diatoms bloom (high N & Si) → grazer control"
  # , pulse_amount_mgN = 2, pulse_amount_mgSi = 1
)

# ---------- Scenario 2: No silica → diatoms cannot grow; dinos win ----------
pars2 <- base_pars
pars2$I <- 180
pars2$mu1 <- 0.9; pars2$mu2 <- 0.7
pars2$KN1 <- 0.5; pars2$KN2 <- 0.05
pars2$w1 <- 0.9; pars2$w2 <- 1.4      # grazers prefer dinos here
state2 <- c(N=0.6, S=0.0, P1=1.0, P2=1.5, Z=0.4)  # S=0 ⇒ lim1=0 ⇒ no P1 growth

out2 <- run_and_plot(
  state = state2, pars = pars2, times = times,
  main_title = "S2: No silica → diatoms stagnate; dinoflagellates win"
  # , pulse_amount_mgSi = 0.5   # try adding Si at day 8 to ‘rescue’ P1
)

# ---------- Scenario 3: Moderate N & Si + mixing → coexistence ----------
pars3 <- base_pars
pars3$I <- 160
pars3$mu1 <- 0.9; pars3$mu2 <- 0.8
pars3$KN1 <- 0.2; pars3$KN2 <- 0.12
pars3$w1 <- 1.1; pars3$w2 <- 1.1
pars3$kmix <- 0.05
pars3$N_ext <- 1.5
pars3$S_ext <- 1.0
state3 <- c(N=1.5, S=1.0, P1=1.2, P2=1.2, Z=0.8)

out3 <- run_and_plot(
  state = state3, pars = pars3, times = times,
  main_title = "S3: Coexistence (moderate N & Si with mixing)"
)

# ---------- Scenario 4: Same forcing, diatoms have intrinsic advantage ----------
# Use identical external forcing but tilt traits so P1 > P2 under same N, S, I
pars4 <- base_pars
pars4$I <- 180
pars4$mu1 <- 1.3;  pars4$mu2 <- 0.6         # faster diatoms
pars4$KN1 <- 0.2;  pars4$KN2 <- 0.5         # better N affinity for P1
pars4$KSi1 <- 0.3                           # easier Si for P1
pars4$mP1 <- 0.04; pars4$mP2 <- 0.06        # lower P1 mortality
pars4$w1  <- 0.85; pars4$w2 <- 1.15         # less grazing on P1
# (Light specialization already favors P1: Ik1 < Ik2)
state4 <- c(N=1.0, S=2.0, P1=1.0, P2=1.0, Z=0.6)

out4 <- run_and_plot(
  state = state4, pars = pars4, times = times,
  main_title = "S4: Equal forcing, intrinsic diatom advantage (P1 > P2)"
)

