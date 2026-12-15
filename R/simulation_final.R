# Recovered replay: incomplete exploratory definitions removed.
# Run in a separate directory; not yet runtime verified.
pdf("simulation_plots.pdf", width=15, height=10)
# Recovered chronological history; exploratory, not a verified clean run.
# Run from package root in an interactive R session; inspect errors before continuing.
set.seed(42)

# Simulation settings
dt <- 1
n <- 1800
time <- (0:(n-1))*dt

# Tank cross-sectional areas (m^2)
A1 <- 2
A2 <- 2.5

# Flow coefficients
k2 <- 0.015
k3 <- 0.015

# Initialize variables
h1 <- h2 <- numeric(n)
q2 <- q3 <- numeric(n)

h1[1] <- 1
h2[1] <- 1

# Variable inlet flow (m^3/s)
q1 <- 0.015 + 0.003*sin(2*pi*time/300)

# Physical leak begins at 600 seconds
leak <- ifelse(time >= 600, 0.002, 0)

# Sensor bias begins at 1000 seconds
bias <- ifelse(time >= 1000, 0.001, 0)

# Simulate physical process
for (i in 1:(n-1)) {

  q2[i] <- k2*sqrt(max(h1[i], 0))
  q3[i] <- k3*sqrt(max(h2[i], 0))

  h1[i+1] <- h1[i] +
    dt/A1*(q1[i]-q2[i]-leak[i])

  h2[i+1] <- h2[i] +
    dt/A2*(q2[i]-q3[i])
}

q2[n] <- k2*sqrt(max(h1[n], 0))
q3[n] <- k3*sqrt(max(h2[n], 0))

# Generate noisy sensor measurements
q1_m <- q1 + rnorm(n, 0, 0.0001)
q2_m <- q2 + bias + rnorm(n, 0, 0.0001)
q3_m <- q3 + rnorm(n, 0, 0.0001)

h1_m <- h1 + rnorm(n, 0, 0.0001)
h2_m <- h2 + rnorm(n, 0, 0.0001)

# Store simulated data
results <- data.frame(
  time, q1_m, q2_m, q3_m,
  h1_m, h2_m, leak, bias
)

head(results)
par(mfrow = c(2,2))

plot(time, h1_m, type="l",
     col="blue",
     xlab="Time (s)", ylab="Height (m)",
     main="Tank 1 Liquid Level")
abline(v=600, col="red", lty=2)

plot(time, h2_m, type="l",
     col="blue",
     xlab="Time (s)", ylab="Height (m)",
     main="Tank 2 Liquid Level")
abline(v=600, col="red", lty=2)

plot(time, q2_m*1000, type="l",
     col="darkgreen",
     xlab="Time (s)", ylab="Flow (L/s)",
     main="Measured Intermediate Flow")
abline(v=c(600,1000), col="red", lty=2)

plot(time, (q2_m-q2)*1000, type="l",
     col="gray",
     xlab="Time (s)", ylab="Error (L/s)",
     main="Sensor Measurement Error")
lines(time, bias*1000, col="red", lwd=2)
par(mfrow = c(2,2))

plot(time, h1_m, type="l",
     col="blue",
     xlab="Time (s)", ylab="Height (m)",
     main="Tank 1 Liquid Level")
abline(v=600, col="red", lty=2)

plot(time, h2_m, type="l",
     col="blue",
     xlab="Time (s)", ylab="Height (m)",
     main="Tank 2 Liquid Level")
abline(v=600, col="red", lty=2)

plot(time, q2_m*1000, type="l",
     col="darkgreen",
     xlab="Time (s)", ylab="Flow (L/s)",
     main="Measured Intermediate Flow")
abline(v=c(600,1000), col="red", lty=2)

plot(time, (q2_m-q2)*1000, type="l",
     col="gray",
     xlab="Time (s)", ylab="Error (L/s)",
     main="Sensor Measurement Error")
lines(time, bias*1000, col="red", lwd=2)
# Causal numerical derivatives
dh1 <- c(NA, diff(h1_m)/dt)
dh2 <- c(NA, diff(h2_m)/dt)

# Align flows with the preceding integration interval
q1_prev <- c(NA, head(q1_m, -1))
q2_prev <- c(NA, head(q2_m, -1))
q3_prev <- c(NA, head(q3_m, -1))

# Conservation residuals
r1 <- q1_prev - q2_prev - A1*dh1
r2 <- q2_prev - q3_prev - A2*dh2

# Reconstruct fault magnitudes
leak_est <- r1 + r2
bias_est <- r2

# Generate figures
par(mfrow=c(2,2))

plot(time, r1*1000, type="l",
     col="gray40",
     xlab="Time (s)", ylab="Residual (L/s)",
     main="Tank 1 Residual")
abline(v=c(600,1000), col="red", lty=2)

plot(time, r2*1000, type="l",
     col="gray40",
     xlab="Time (s)", ylab="Residual (L/s)",
     main="Tank 2 Residual")
abline(v=c(600,1000), col="red", lty=2)

plot(time, leak_est*1000, type="l",
     col="gray60",
     xlab="Time (s)", ylab="Leakage (L/s)",
     main="Estimated Physical Leak")
lines(time, leak*1000, col="red", lwd=2)

plot(time, bias_est*1000, type="l",
     col="gray60",
     xlab="Time (s)", ylab="Bias (L/s)",
     main="Estimated Sensor Bias")
lines(time, bias*1000, col="red", lwd=2)
# Integrated conservation residual function

integrated_residual <- function(qin, qout,
                                h, A, w, dt=1) {

  N <- length(h)
  residual <- rep(NA_real_, N)

  cumulative_flow <- c(
    0, cumsum((qin-qout)*dt)
  )

  for (i in (w+1):N) {

    flow_integral <-
      cumulative_flow[i] -
      cumulative_flow[i-w]

    accumulation <-
      A*(h[i]-h[i-w])

    residual[i] <-
      (flow_integral-accumulation)/(w*dt)
  }

  return(residual)
}

# Temporal scales
windows <- c(1, 5, 10, 30, 60, 120)

# Store fault estimates
multi_leak <- matrix(NA, n, length(windows))
multi_bias <- matrix(NA, n, length(windows))

for (j in seq_along(windows)) {

  w <- windows[j]

  R1 <- integrated_residual(
    q1_m, q2_m, h1_m, A1, w
  )

  R2 <- integrated_residual(
    q2_m, q3_m, h2_m, A2, w
  )

  multi_leak[,j] <- R1+R2
  multi_bias[,j] <- R2
}

colnames(multi_leak) <- windows
colnames(multi_bias) <- windows

cat("Multiscale computation complete\n")
par(mfrow=c(3,2),
    mar=c(4,4,3,1))

for (j in seq_along(windows)) {

  plot(time, multi_leak[,j]*1000,
       type="l",
       col="gray40",
       ylim=c(-1.5,4),
       xlab="Time (s)",
       ylab="Leakage (L/s)",
       main=paste("Window:",
                  windows[j], "s"))

  lines(time, leak*1000,
        col="red", lwd=2)

  abline(v=600, lty=2,
         col="blue")
}
# Known measurement uncertainties
sigma_q <- 0.0001
sigma_h <- 0.0001

# Theoretical leakage uncertainty
theory_leak <- sqrt(
  2*sigma_q^2*dt/windows +
  2*(A1^2+A2^2)*sigma_h^2/windows^2
)*1000

# Theoretical sensor bias uncertainty
theory_bias <- sqrt(
  2*sigma_q^2*dt/windows +
  2*A2^2*sigma_h^2/windows^2
)*1000

# Normal operating period
normal <- time >= 120 & time < 600

# Empirical standard deviations
observed_leak <- apply(
  multi_leak[normal, , drop=FALSE],
  2, sd
)*1000

observed_bias <- apply(
  multi_bias[normal, , drop=FALSE],
  2, sd
)*1000

# Comparison table
validation <- data.frame(
  Window = windows,
  Theory_Leak = theory_leak,
  Observed_Leak = observed_leak,
  Theory_Bias = theory_bias,
  Observed_Bias = observed_bias
)

validation$Leak_Error_Percent <-
  100*(observed_leak-theory_leak)/
  theory_leak

validation$Bias_Error_Percent <-
  100*(observed_bias-theory_bias)/
  theory_bias

print(round(validation, 5))
par(mfrow=c(1,2), mar=c(5,4,3,1))

plot(windows, theory_leak,
     type="l", log="xy",
     lwd=2, col="blue",
     xlab="Window duration (s)",
     ylab="Standard deviation (L/s)",
     main="Leakage Uncertainty")

points(windows, observed_leak,
       pch=19, col="red")

legend("topright",
       legend=c("Theoretical","Simulated"),
       col=c("blue","red"),
       lty=c(1,NA),
       pch=c(NA,19),
       bty="n")

plot(windows, theory_bias,
     type="l", log="xy",
     lwd=2, col="blue",
     xlab="Window duration (s)",
     ylab="Standard deviation (L/s)",
     main="Sensor Bias Uncertainty")

points(windows, observed_bias,
       pch=19, col="red")

legend("topright",
       legend=c("Theoretical","Simulated"),
       col=c("blue","red"),
       lty=c(1,NA),
       pch=c(NA,19),
       bty="n")
# Theoretical residual covariance matrix
residual_covariance <- function(w) {

  tau <- w*dt

  V1 <- 2*sigma_q^2*dt/tau +
        2*A1^2*sigma_h^2/tau^2

  V2 <- 2*sigma_q^2*dt/tau +
        2*A2^2*sigma_h^2/tau^2

  C12 <- -sigma_q^2*dt/tau

  matrix(c(V1, C12, C12, V2),
         nrow=2, byrow=TRUE)
}

covariance_results <- data.frame(
  Window=windows,
  Theory_Correlation=NA_real_,
  Observed_Correlation=NA_real_
)

normal <- time >= 120 & time < 600

for (j in seq_along(windows)) {

  w <- windows[j]

  R1 <- integrated_residual(
    q1_m, q2_m, h1_m, A1, w
  )

  R2 <- integrated_residual(
    q2_m, q3_m, h2_m, A2, w
  )

  S <- residual_covariance(w)

  covariance_results$Theory_Correlation[j] <-
    cov2cor(S)[1,2]

  covariance_results$Observed_Correlation[j] <-
    cor(R1[normal], R2[normal])
}

print(round(covariance_results, 5))
par(mfrow=c(1,1), mar=c(5,5,3,1))

plot(
  windows,
  covariance_results$Theory_Correlation,
  type="b", log="x",
  col="blue", lwd=2,
  ylim=range(c(-0.55, 0.1,
    covariance_results$Observed_Correlation)),
  xlab="Integration window (s)",
  ylab="Residual correlation",
  main="Topology-Induced Residual Correlation"
)

points(
  windows,
  covariance_results$Observed_Correlation,
  col="red", pch=19, cex=1.3
)

abline(h=-0.5, lty=2, col="gray")

legend(
  "topright",
  legend=c("Theoretical","Simulated"),
  col=c("blue","red"),
  lty=c(1,NA),
  pch=c(1,19),
  bty="n"
)
set.seed(2026)

B <- 2000

mc_results <- data.frame(
  Window = windows,
  Theory_Correlation = NA_real_,
  MC_Correlation = NA_real_,
  Theory_Leak_SD = NA_real_,
  MC_Leak_SD = NA_real_,
  Theory_Bias_SD = NA_real_,
  MC_Bias_SD = NA_real_
)

for (j in seq_along(windows)) {

  w <- windows[j]
  tau <- w*dt

  # Independent average flow errors
  e1 <- rnorm(B, 0, sigma_q/sqrt(w))
  e2 <- rnorm(B, 0, sigma_q/sqrt(w))
  e3 <- rnorm(B, 0, sigma_q/sqrt(w))

  # Independent endpoint height errors
  dh1_error <- rnorm(B, 0, sqrt(2)*sigma_h)
  dh2_error <- rnorm(B, 0, sqrt(2)*sigma_h)

  # Simulated residual errors
  R1 <- e1-e2-A1*dh1_error/tau
  R2 <- e2-e3-A2*dh2_error/tau

  # Theoretical covariance
  S <- residual_covariance(w)

  mc_results$Theory_Correlation[j] <-
    cov2cor(S)[1,2]

  mc_results$MC_Correlation[j] <-
    cor(R1,R2)

  mc_results$Theory_Leak_SD[j] <-
    sqrt(sum(S))*1000

  mc_results$MC_Leak_SD[j] <-
    sd(R1+R2)*1000

  mc_results$Theory_Bias_SD[j] <-
    sqrt(S[2,2])*1000

  mc_results$MC_Bias_SD[j] <-
    sd(R2)*1000
}

print(round(mc_results,5))
par(mfrow=c(1,1), mar=c(5,5,4,1))

plot(
  windows,
  mc_results$Theory_Correlation,
  type="b", log="x",
  col="blue", lwd=2,
  ylim=c(-0.8,0.1),
  xlab="Integration window (s)",
  ylab="Residual correlation",
  main="Monte Carlo Covariance Validation"
)

points(
  windows,
  covariance_results$Observed_Correlation,
  col="red", pch=19, cex=1.3
)

points(
  windows,
  mc_results$MC_Correlation,
  col="darkgreen", pch=17, cex=1.3
)

abline(h=-0.5, lty=2, col="gray")

legend(
  "topright",
  legend=c(
    "Theoretical",
    "Single simulation",
    "Monte Carlo"
  ),
  col=c("blue","red","darkgreen"),
  lty=c(1,NA,NA),
  pch=c(1,19,17),
  bty="n"
)
# Fault signature matrix

H <- matrix(
  c(1, 0, 1, -1,  0,
    0, 1, 0,  1, -1),
  nrow=2, byrow=TRUE
)

fault_names <- c(
  "Tank 1 Leak",
  "Tank 2 Leak",
  "Inlet Bias",
  "Intermediate Bias",
  "Outlet Bias"
)

colnames(H) <- fault_names

print(H)

cat("Matrix rank:", qr(H)$rank, "\n")

# Positive fault magnitude: 0.2 L/s
magnitude <- 0.0002

# Pairwise Mahalanobis separation
fault_distance <- function(w, magnitude) {

  S <- residual_covariance(w)
  S_inv <- solve(S)

  D <- matrix(0, ncol(H), ncol(H))

  for (i in seq_len(ncol(H))) {

    for (j in seq_len(ncol(H))) {

      delta <- magnitude*(H[,i]-H[,j])

      D[i,j] <- sqrt(
        drop(t(delta) %*% S_inv %*% delta)
      )
    }
  }

  rownames(D) <- fault_names
  colnames(D) <- fault_names

  return(D)
}

D1 <- fault_distance(1, magnitude)
D10 <- fault_distance(10, magnitude)
D120 <- fault_distance(120, magnitude)

print(round(D1, 3))
print(round(D10, 3))
print(round(D120, 3))
par(mfrow=c(1,3),
    mar=c(9,9,4,1))

short_names <- c(
  "Leak 1", "Leak 2",
  "Inlet", "Intermediate", "Outlet"
)

max_D <- max(D1, D10, D120)

draw_heatmap <- function(D, title) {

  image(
    1:5, 1:5, t(D),
    col=hcl.colors(50, "YlOrRd"),
    zlim=c(0,max_D),
    axes=FALSE,
    xlab="", ylab="",
    main=title
  )

  axis(1, at=1:5,
       labels=short_names, las=2)

  axis(2, at=1:5,
       labels=short_names, las=2)

  for(i in 1:5) {
    for(j in 1:5) {
      text(i,j,
           round(D[i,j],1),
           cex=0.8)
    }
  }

  box()
}

draw_heatmap(D1, "1-second window")
draw_heatmap(D10, "10-second window")
draw_heatmap(D120, "120-second window")
# Nominal physical model
A_nom <- c(A1*1.05, A2*0.95)

# Maximum parameter uncertainty
A_bound <- 0.10*A_nom

# Fault hypotheses
H_diag <- cbind(
  Normal = c(0,0),
  Leak1 = c(1,0),
  Leak2 = c(0,1),
  InletBias = c(1,0),
  IntermediateBias = c(-1,1),
  OutletBias = c(0,-1)
)

# Maximum candidate fault magnitude (L/s)
max_fault <- 5

# Conservative covariance in (L/s)^2
diagnostic_covariance <- function(w) {

  tau <- w*dt
  A_max <- A_nom + A_bound

  flow_var <- sigma_q^2/w

  S <- matrix(
    c(2*flow_var, -flow_var,
      -flow_var, 2*flow_var),
    nrow=2
  )

  S <- S + diag(
    2*A_max^2*sigma_h^2/tau^2
  )

  S*1e6
}

# Calculate residuals using imperfect model
R1_all <- sapply(windows, function(w) {
  integrated_residual(
    q1_m,q2_m,h1_m,A_nom[1],w,dt
  )
})

R2_all <- sapply(windows, function(w) {
  integrated_residual(
    q2_m,q3_m,h2_m,A_nom[2],w,dt
  )
})

# Fit each possible fault
fit_hypothesis <- function(r,G,S,H_i,name) {

  S_inv <- solve(S)

  objective <- function(p) {

    amplitude <- p[1]
    area_error <- p[2:3]

    e <- r - amplitude*H_i +
         drop(G %*% area_error)

    drop(t(e) %*% S_inv %*% e)
  }

  lower_amp <- if(name=="Normal") {
    0
  } else if(grepl("^Leak",name)) {
    0
  } else {
    -max_fault
  }

  upper_amp <- if(name=="Normal") {
    0
  } else {
    max_fault
  }

  fit <- optim(
    par=c(0,0,0),
    fn=objective,
    method="L-BFGS-B",
    lower=c(lower_amp,-A_bound),
    upper=c(upper_amp,A_bound)
  )

  if(fit$convergence != 0) {
    return(NA_real_)
  }

  fit$value
}

cat("Diagnostic model initialized\n")
diagnose <- function(t,w) {

  i <- which(time==t)
  j <- match(w,windows)

  tau <- w*dt

  # Residual vector in L/s
  r <- c(R1_all[i,j],R2_all[i,j])*1000

  # Dynamic model uncertainty
  G <- diag(c(
    (h1_m[i]-h1_m[i-w])/tau,
    (h2_m[i]-h2_m[i-w])/tau
  ))*1000

  S <- diagnostic_covariance(w)

  scores <- sapply(
    colnames(H_diag),
    function(name) {
      fit_hypothesis(
        r,G,S,H_diag[,name],name
      )
    }
  )

  # Conservative adjustment for six windows
  threshold <- qchisq(
    1-0.05/length(windows),df=2
  )

  data.frame(
    Time=t,
    Window=w,
    Hypothesis=names(scores),
    Score=round(scores,4),
    Feasible=scores<=threshold
  )
}

# Normal operating condition

# Physical leak condition

# Compare a longer window
multiscale_diagnosis <- function(t) {

  tables <- lapply(
    windows,
    function(w) diagnose(t,w)
  )

  feasible_sets <- lapply(
    tables,
    function(tab) {
      tab$Hypothesis[
        is.na(tab$Feasible) |
        tab$Feasible
      ]
    }
  )

  consensus <- Reduce(
    intersect,feasible_sets
  )

  decision <- if(length(consensus)==0) {
    "Unexplained"
  } else if(length(consensus)==1) {
    consensus
  } else {
    "Ambiguous"
  }

  list(
    Time=t,
    Decision=decision,
    Feasible_Hypotheses=consensus
  )
}

fit_hypothesis <- function(r,G,S,H_i,name) {

  S_inv <- solve(S)

  # Check input validity
  if(any(!is.finite(c(r,G,S,H_i)))) {
    stop("Non-finite diagnostic input")
  }

  # Normal operation: no fault amplitude
  if(name == "Normal") {

    objective <- function(p) {

      area_error <- p

      e <- r + drop(G %*% area_error)

      drop(t(e) %*% S_inv %*% e)
    }

    fit <- optim(
      par=c(0,0),
      fn=objective,
      method="L-BFGS-B",
      lower=-A_bound,
      upper=A_bound
    )

  } else {

    # Fault hypothesis
    objective <- function(p) {

      amplitude <- p[1]
      area_error <- p[2:3]

      e <- r - amplitude*H_i +
           drop(G %*% area_error)

      drop(t(e) %*% S_inv %*% e)
    }

    lower_amp <- if(grepl("^Leak",name)) {
      0
    } else {
      -max_fault
    }

    fit <- optim(
      par=c(0,0,0),
      fn=objective,
      method="L-BFGS-B",
      lower=c(lower_amp,-A_bound),
      upper=c(max_fault,A_bound)
    )
  }

  if(fit$convergence != 0) {
    return(NA_real_)
  }

  return(fit$value)
}

cat("Diagnostic optimizer corrected\n")
multiscale_diagnosis_v2 <- function(t) {

  tables <- lapply(
    windows,
    function(w) diagnose(t,w)
  )

  # Do not silently accept optimizer failures
  if(any(sapply(tables, function(tab) {
    any(is.na(tab$Feasible))
  }))) {
    return(list(
      Time=t,
      Decision="Numerical failure"
    ))
  }

  feasible_sets <- lapply(
    tables,
    function(tab) {
      tab$Hypothesis[tab$Feasible]
    }
  )

  consensus <- Reduce(
    intersect, feasible_sets
  )

  # Stage 1: Fault detection
  if("Normal" %in% consensus) {

    return(list(
      Time=t,
      Decision="No fault detected",
      Feasible_Hypotheses=consensus
    ))
  }

  # Stage 2: Fault isolation
  decision <- if(length(consensus)==0) {
    "Unexplained"
  } else if(length(consensus)==1) {
    consensus
  } else {
    "Ambiguous"
  }

  list(
    Time=t,
    Decision=decision,
    Feasible_Hypotheses=consensus
  )
}

H_expanded <- rbind(
  H,
  c(0,0,0,1,0),
  c(0,0,0,0,1)
)

rownames(H_expanded) <- c(
  "Tank1_Balance",
  "Tank2_Balance",
  "Hydraulic1",
  "Hydraulic2"
)

print(H_expanded)

cat("Original rank:",
    qr(H)$rank, "\n")

cat("Expanded rank:",
    qr(H_expanded)$rank, "\n")

cat("Original nullity:",
    ncol(H)-qr(H)$rank, "\n")

cat("Expanded nullity:",
    ncol(H_expanded)-
    qr(H_expanded)$rank, "\n")
ls()

cat("Tank 1 area:", A1, "\n")
cat("Tank 2 area:", A2, "\n")
cat("Time step:", dt, "\n")

print(head(results))
# Estimate hydraulic coefficients
k1_est <- median(
  q2_m[time < 600] /
  sqrt(h1_m[time < 600])
)

k2_est <- median(
  q3_m[time < 600] /
  sqrt(h2_m[time < 600])
)

cat("Estimated k1:", k1_est, "\n")
cat("Estimated k2:", k2_est, "\n")

# Hydraulic prediction errors
hydraulic1 <- q2_m - k1_est*sqrt(h1_m)
hydraulic2 <- q3_m - k2_est*sqrt(h2_m)

cat("Hydraulic 1 normal RMSE (L/s):",
    sqrt(mean(hydraulic1[time < 600]^2))*1000,
    "\n")

cat("Hydraulic 2 normal RMSE (L/s):",
    sqrt(mean(hydraulic2[time < 600]^2))*1000,
    "\n")
par(mfrow=c(2,1), mar=c(4,4,3,1))

plot(time, hydraulic1*1000,
     type="l", col="gray40",
     xlab="Time (s)",
     ylab="Residual (L/s)",
     main="Intermediate Hydraulic Residual")

abline(h=0, col="blue", lwd=2)
abline(v=c(600,1000), col="red", lty=2)

plot(time, hydraulic2*1000,
     type="l", col="gray40",
     xlab="Time (s)",
     ylab="Residual (L/s)",
     main="Outlet Hydraulic Residual")

abline(h=0, col="blue", lwd=2)
abline(v=c(600,1000), col="red", lty=2)
bounded_wls <- function(y, X, S, lower, upper) {

  # Transform to ordinary least squares
  U <- chol(S)
  yw <- forwardsolve(t(U), y)
  Xw <- forwardsolve(t(U), X)

  p <- ncol(X)

  # -1: lower bound
  #  0: free parameter
  #  1: upper bound

  states <- as.matrix(
    expand.grid(rep(list(c(-1,0,1)), p))
  )

  best_score <- Inf
  best_par <- rep(NA_real_, p)

  for(i in seq_len(nrow(states))) {

    state <- states[i,]
    beta <- numeric(p)

    beta[state == -1] <- lower[state == -1]
    beta[state == 1] <- upper[state == 1]

    fixed <- which(state != 0)
    free <- which(state == 0)

    target <- yw

    if(length(fixed) > 0) {
      target <- target -
        drop(Xw[,fixed,drop=FALSE] %*% beta[fixed])
    }

    if(length(free) > 0) {

      Xfree <- Xw[,free,drop=FALSE]

      if(qr(Xfree)$rank < length(free)) next

      beta[free] <- qr.solve(Xfree,target)
    }

    if(any(beta < lower-1e-9) ||
       any(beta > upper+1e-9)) next

    err <- yw-drop(Xw %*% beta)
    score <- sum(err^2)

    if(score < best_score) {
      best_score <- score
      best_par <- beta
    }
  }

  list(
    score=best_score,
    parameters=best_par
  )
}
fit_hypothesis <- function(r,G,S,H_i,name) {

  if(name == "Normal") {

    fit <- bounded_wls(
      y=r,
      X=-G,
      S=S,
      lower=-A_bound,
      upper=A_bound
    )

  } else {

    lower_amp <- if(grepl("^Leak",name)) {
      0
    } else {
      -max_fault
    }

    fit <- bounded_wls(
      y=r,
      X=cbind(H_i,-G),
      S=S,
      lower=c(lower_amp,-A_bound),
      upper=c(max_fault,A_bound)
    )
  }

  if(!is.finite(fit$score)) return(NA_real_)

  fit$score
}

cat("Bounded least squares initialized\n")

# Average over the preceding w intervals
# Uses left-endpoint samples

window_average <- function(x,w) {

  N <- length(x)
  out <- rep(NA_real_,N)
  cs <- c(0,cumsum(x))

  for(i in seq.int(w+1,N)) {

    out[i] <- (cs[i]-cs[i-w])/w
  }

  out
}

# Integrated conservation residual

balance_residual <- function(qin,qout,h,A,w) {

  N <- length(h)
  accumulation <- rep(NA_real_,N)

  for(i in seq.int(w+1,N)) {

    accumulation[i] <-
      A*(h[i]-h[i-w])/(w*dt)
  }

  window_average(qin-qout,w)-accumulation
}

# Reduced fault signature matrix

M <- matrix(
  c(1,0,-1,0,
    0,1,1,-1,
    0,0,1,0,
    0,0,0,1),
  nrow=4,byrow=TRUE
)

M_inv <- solve(M)

print(M_inv)

# Reconstruct simultaneous faults

reconstruct_faults <- function(
    w,
    area1=A1,
    area2=A2,
    coef1=k1_est,
    coef2=k2_est) {

  R1 <- balance_residual(
    q1_m,q2_m,h1_m,area1,w
  )

  R2 <- balance_residual(
    q2_m,q3_m,h2_m,area2,w
  )

  R3 <- window_average(
    q2_m-coef1*sqrt(h1_m),w
  )

  R4 <- window_average(
    q3_m-coef2*sqrt(h2_m),w
  )

  R <- cbind(R1,R2,R3,R4)*1000

  estimates <- R %*% t(M_inv)

  colnames(estimates) <- c(
    "Leak1_plus_Inlet",
    "Leak2",
    "IntermediateBias",
    "OutletBias"
  )

  data.frame(Time=time,estimates)
}

recon30 <- reconstruct_faults(30)

cat("Simultaneous reconstruction complete\n")
par(mfrow=c(2,2),mar=c(4,4,3,1))

truth <- cbind(
  leak*1000,
  rep(0,length(time)),
  bias*1000,
  rep(0,length(time))
)

titles <- c(
  "Tank 1 Leak + Inlet Bias",
  "Tank 2 Leakage",
  "Intermediate Sensor Bias",
  "Outlet Sensor Bias"
)

for(j in 1:4) {

  estimate <- recon30[,j+1]

  plot(
    time,estimate,
    type="l",
    col="gray40",
    ylim=range(c(estimate,truth[,j]),
               na.rm=TRUE),
    xlab="Time (s)",
    ylab="Fault magnitude (L/s)",
    main=titles[j]
  )

  lines(time,truth[,j],
        col="red",lwd=2)

  abline(v=c(600,1000),
         col="blue",lty=2)
}
# Introduce 5% nominal coefficient error

k_wrong <- k1_est*1.05

# Residual in L/s

r_wrong <- 1000*(
  q2_m-k_wrong*sqrt(h1_m)
)

# Select established operating periods

idx_normal <- time>=100 & time<600
idx_fault <- time>=1100

# Joint estimation during normal operation

fit_normal <- lm(
  r_wrong[idx_normal] ~
  sqrt(h1_m[idx_normal])
)

# Joint estimation during sensor fault

fit_fault <- lm(
  r_wrong[idx_fault] ~
  sqrt(h1_m[idx_fault])
)

cat("NORMAL OPERATION\n")
print(summary(fit_normal))

cat("\nSENSOR FAULT OPERATION\n")
print(summary(fit_fault))

cat("\nEstimated normal sensor bias:",
    coef(fit_normal)[1], "L/s\n")

cat("Estimated faulty sensor bias:",
    coef(fit_fault)[1], "L/s\n")

cat("Expected coefficient mismatch:",
    1000*(k1_est-k_wrong), "\n")
par(mfrow=c(1,2),mar=c(5,4,3,1))

plot(
  sqrt(h1_m[idx_normal]),
  r_wrong[idx_normal],
  pch=16,cex=0.5,col="gray50",
  xlab="Square root of liquid level",
  ylab="Hydraulic residual (L/s)",
  main="Normal Operation"
)

abline(fit_normal,col="blue",lwd=2)

plot(
  sqrt(h1_m[idx_fault]),
  r_wrong[idx_fault],
  pch=16,cex=0.5,col="gray50",
  xlab="Square root of liquid level",
  ylab="Hydraulic residual (L/s)",
  main="Sensor Fault Operation"
)

abline(fit_fault,col="red",lwd=2)
X_normal <- cbind(
  1,sqrt(h1_m[idx_normal])
)

X_fault <- cbind(
  1,sqrt(h1_m[idx_fault])
)

cat("Normal condition number:",
    kappa(X_normal,exact=TRUE), "\n")

cat("Fault condition number:",
    kappa(X_fault,exact=TRUE), "\n")

cat("\nNormal confidence intervals:\n")
print(confint(fit_normal))

cat("\nFault confidence intervals:\n")
print(confint(fit_fault))

cat("\nNormal liquid level variation:\n")
print(range(h1_m[idx_normal]))

cat("\nFault liquid level variation:\n")
print(range(h1_m[idx_fault]))
information_analysis <- function(x,y) {

  fit <- lm(y~x)

  N <- length(x)
  sigma <- summary(fit)$sigma

  X <- cbind(1,x)

  Info <- crossprod(X)/sigma^2

  Cov <- solve(Info)

  theoretical_se <- sqrt(Cov[1,1])

  data.frame(
    N=N,
    Mean_x=mean(x),
    SD_x=sd(x),
    Noise=sigma,
    Condition_Number=kappa(X,exact=TRUE),
    Information_Determinant=det(Info),
    Estimated_Bias=coef(fit)[1],
    Estimated_Mismatch=coef(fit)[2],
    Theoretical_SE=theoretical_se,
    Regression_SE=summary(fit)$coefficients[1,2],
    CI_Lower=confint(fit)[1,1],
    CI_Upper=confint(fit)[1,2]
  )
}

info_results <- rbind(
  Normal=information_analysis(
    sqrt(h1_m[idx_normal]),
    r_wrong[idx_normal]
  ),

  Fault=information_analysis(
    sqrt(h1_m[idx_fault]),
    r_wrong[idx_fault]
  )
)

print(t(info_results),digits=5)
set.seed(2026)

design_mc <- expand.grid(
  N=c(30,120,600),
  Excitation=c(0.005,0.01,0.025,0.05,0.10),
  Noise=c(0.05,0.10,0.20)
)

mc_identifiability <- do.call(
  rbind,
  lapply(seq_len(nrow(design_mc)),function(i) {

    N <- design_mc$N[i]
    excitation <- design_mc$Excitation[i]
    noise <- design_mc$Noise[i]

    # Fixed true parameters
    true_bias <- 1
    true_mismatch <- -0.75

    # Controlled operating trajectory
    x <- 1+excitation*sqrt(2)*
      sin(2*pi*(0:(N-1))/N)

    X <- cbind(1,x)

    theoretical_cov <-
      noise^2*solve(crossprod(X))

    theoretical_sd <-
      sqrt(theoretical_cov[1,1])

    estimates <- replicate(200,{

      y <- true_bias+
        true_mismatch*x+
        rnorm(N,0,noise)

      fit <- lm(y~x)

      ci <- confint(fit)[1,]

      c(
        Bias=coef(fit)[1],
        Covered=as.numeric(
          ci[1]<=true_bias &&
          ci[2]>=true_bias
        ),
        Detected=as.numeric(ci[1]>0)
      )
    })

    data.frame(
      N=N,
      Excitation=excitation,
      Noise=noise,
      Theoretical_SD=theoretical_sd,
      Simulated_SD=sd(estimates[1,]),
      RMSE=sqrt(mean(
        (estimates[1,]-true_bias)^2
      )),
      Coverage=mean(estimates[2,]),
      Detection_Power=mean(estimates[3,])
    )
  })
)

print(mc_identifiability,digits=4)
par(mfrow=c(1,3),mar=c(5,4,4,1))

for(noise in c(0.05,0.10,0.20)) {

  sub <- subset(
    mc_identifiability,
    Noise==noise
  )

  plot(
    NA,
    xlim=range(sub$Excitation),
    ylim=c(0,1),
    log="x",
    xlab="Operating variation (SD)",
    ylab="Detection probability",
    main=paste("Noise =",noise,"L/s")
  )

  cols <- c("red","blue","darkgreen")

  for(j in seq_along(c(30,120,600))) {

    nn <- c(30,120,600)[j]

    s <- subset(sub,N==nn)
    s <- s[order(s$Excitation),]

    lines(
      s$Excitation,
      s$Detection_Power,
      type="b",
      pch=19,
      col=cols[j],
      lwd=2
    )
  }

  abline(h=0.95,lty=2,col="gray50")

  legend(
    "bottomright",
    legend=c("N=30","N=120","N=600"),
    col=cols,lty=1,pch=19,
    bty="n",cex=0.8
  )
}
adaptive_diagnosis <- function(
    x,y,
    tolerance=0.25,
    alpha=0.05,
    min_N=30,
    step=10) {

  candidates <- seq(
    min_N,length(x),by=step
  )

  K <- length(candidates)

  for(N in candidates) {

    xx <- x[1:N]
    yy <- y[1:N]

    if(sd(xx)<1e-10) next

    fit <- lm(yy~xx)

    estimate <- coef(fit)[1]

    se <- summary(fit)$coefficients[1,2]

    critical <- qt(
      1-alpha/(2*K),
      df=N-2
    )

    half_width <- critical*se

    lower <- estimate-half_width
    upper <- estimate+half_width

    if(half_width<=tolerance) {

      decision <- if(lower>0 || upper<0) {
        "Sensor fault"
      } else {
        "Fault not established"
      }

      return(data.frame(
        N=N,
        Estimate=estimate,
        Lower=lower,
        Upper=upper,
        Half_Width=half_width,
        Decision=decision
      ))
    }
  }

  data.frame(
    N=length(x),
    Estimate=NA_real_,
    Lower=NA_real_,
    Upper=NA_real_,
    Half_Width=NA_real_,
    Decision="Insufficient information"
  )
}

cat("Adaptive diagnostic algorithm ready\n")
adaptive_normal <- adaptive_diagnosis(
  sqrt(h1_m[idx_normal]),
  r_wrong[idx_normal]
)

adaptive_fault <- adaptive_diagnosis(
  sqrt(h1_m[idx_fault]),
  r_wrong[idx_fault]
)

print(adaptive_normal)
print(adaptive_fault)
fixed_diagnosis <- function(
    x,y,N,alpha=0.05,
    tolerance=0.25) {

  fit <- lm(y[1:N]~x[1:N])

  estimate <- coef(fit)[1]
  se <- summary(fit)$coefficients[1,2]

  half_width <- qt(
    1-alpha/2,N-2
  )*se

  lower <- estimate-half_width
  upper <- estimate+half_width

  decision <- if(half_width>tolerance) {
    "Insufficient information"
  } else if(lower>0 || upper<0) {
    "Sensor fault"
  } else {
    "Fault not established"
  }

  data.frame(
    N=N,
    Estimate=estimate,
    Lower=lower,
    Upper=upper,
    Half_Width=half_width,
    Decision=decision
  )
}
set.seed(2027)

benchmark_design <- expand.grid(
  Excitation=c(0.01,0.05,0.10),
  Noise=c(0.05,0.10,0.20),
  True_Bias=c(0,1)
)

benchmark_results <- do.call(
  rbind,
  lapply(seq_len(nrow(benchmark_design)),
  function(i) {

    excitation <- benchmark_design$Excitation[i]
    noise <- benchmark_design$Noise[i]
    true_bias <- benchmark_design$True_Bias[i]

    do.call(rbind,lapply(1:100,function(rep_id) {

      N <- 600

      phase <- runif(1,0,2*pi)

      x <- 1+sqrt(2)*excitation*
        sin(2*pi*(0:(N-1))/100+phase)

      y <- true_bias-0.75*x+
        rnorm(N,0,noise)

      fits <- rbind(
        fixed_diagnosis(x,y,30),
        fixed_diagnosis(x,y,120),
        fixed_diagnosis(x,y,600),
        adaptive_diagnosis(x,y)
      )

      data.frame(
        Method=c(
          "Fixed30",
          "Fixed120",
          "Fixed600",
          "Adaptive"
        ),
        Replicate=rep_id,
        Excitation=excitation,
        Noise=noise,
        True_Bias=true_bias,
        fits
      )
    }))
  })
)

cat("Total method evaluations:",
    nrow(benchmark_results),"\n")
fixed_diagnosis <- function(
    x,y,N,alpha=0.05,
    tolerance=0.25) {

  fit <- lm(y[1:N]~x[1:N])

  estimate <- coef(fit)[1]
  se <- summary(fit)$coefficients[1,2]

  half_width <- qt(
    1-alpha/2,N-2
  )*se

  lower <- estimate-half_width
  upper <- estimate+half_width

  decision <- if(half_width>tolerance) {
    "Insufficient information"
  } else if(lower>0 || upper<0) {
    "Sensor fault"
  } else {
    "Fault not established"
  }

  data.frame(
    N=N,
    Estimate=estimate,
    Lower=lower,
    Upper=upper,
    Half_Width=half_width,
    Decision=decision
  )
}
set.seed(2027)

benchmark_design <- expand.grid(
  Excitation=c(0.01,0.05,0.10),
  Noise=c(0.05,0.10,0.20),
  True_Bias=c(0,1)
)

benchmark_results <- do.call(
  rbind,
  lapply(seq_len(nrow(benchmark_design)),
  function(i) {

    excitation <- benchmark_design$Excitation[i]
    noise <- benchmark_design$Noise[i]
    true_bias <- benchmark_design$True_Bias[i]

    do.call(rbind,lapply(1:100,function(rep_id) {

      N <- 600

      phase <- runif(1,0,2*pi)

      x <- 1+sqrt(2)*excitation*
        sin(2*pi*(0:(N-1))/100+phase)

      y <- true_bias-0.75*x+
        rnorm(N,0,noise)

      fits <- rbind(
        fixed_diagnosis(x,y,30),
        fixed_diagnosis(x,y,120),
        fixed_diagnosis(x,y,600),
        adaptive_diagnosis(x,y)
      )

      data.frame(
        Method=c(
          "Fixed30",
          "Fixed120",
          "Fixed600",
          "Adaptive"
        ),
        Replicate=rep_id,
        Excitation=excitation,
        Noise=noise,
        True_Bias=true_bias,
        fits
      )
    }))
  })
)

cat("Total method evaluations:",
    nrow(benchmark_results),"\n")
benchmark_results$Detected <-
  as.numeric(
    benchmark_results$Decision=="Sensor fault"
  )

benchmark_results$Abstained <-
  as.numeric(
    benchmark_results$Decision==
      "Insufficient information"
  )

benchmark_summary <- aggregate(
  cbind(N,Detected,Abstained)~
    Method+Excitation+Noise+True_Bias,
  data=benchmark_results,
  FUN=mean
)

cat("FAULT DETECTION RESULTS\n")

print(
  subset(benchmark_summary,True_Bias==1),
  digits=4
)

cat("\nFALSE ALARM RESULTS\n")

print(
  subset(benchmark_summary,True_Bias==0),
  digits=4
)
benchmark_results$Detected <-
  as.numeric(
    benchmark_results$Decision=="Sensor fault"
  )

benchmark_results$Abstained <-
  as.numeric(
    benchmark_results$Decision==
      "Insufficient information"
  )

benchmark_summary <- aggregate(
  cbind(N,Detected,Abstained)~
    Method+Excitation+Noise+True_Bias,
  data=benchmark_results,
  FUN=mean
)

cat("FAULT DETECTION RESULTS\n")

print(
  subset(benchmark_summary,True_Bias==1),
  digits=4
)

cat("\nFALSE ALARM RESULTS\n")

print(
  subset(benchmark_summary,True_Bias==0),
  digits=4
)
par(mfrow=c(1,3),mar=c(5,4,4,1))

methods <- c(
  "Fixed30","Fixed120",
  "Fixed600","Adaptive"
)

cols <- c(
  "gray40","blue",
  "darkgreen","red"
)

for(noise in c(0.05,0.10,0.20)) {

  sub <- subset(
    benchmark_summary,
    Noise==noise & True_Bias==1
  )

  plot(
    NA,
    xlim=c(0.01,0.10),
    ylim=c(0,1),
    xlab="Operating variation (SD)",
    ylab="Detection probability",
    main=paste("Noise =",noise)
  )

  for(j in seq_along(methods)) {

    s <- subset(sub,Method==methods[j])
    s <- s[order(s$Excitation),]

    lines(
      s$Excitation,s$Detected,
      type="b",pch=19,
      col=cols[j],lwd=2
    )
  }

  legend(
    "bottomright",
    legend=methods,
    col=cols,pch=19,lty=1,
    bty="n",cex=0.75
  )
}
fault_information <- function(H, G, Sigma,
                              tol=1e-10) {

  H <- as.matrix(H)
  G <- as.matrix(G)

  # Whiten using measurement covariance
  L <- t(chol(Sigma))

  Hw <- forwardsolve(L, H)
  Gw <- forwardsolve(L, G)

  # Remove nuisance parameter directions
  s <- svd(Gw)

  keep <- s$d > tol * max(s$d)

  if(any(keep)) {

    U <- s$u[,keep,drop=FALSE]

    Hp <- Hw - U %*% crossprod(U,Hw)

  } else {

    Hp <- Hw
  }

  # Nuisance-adjusted information
  J <- crossprod(Hp)

  eigenvalues <- eigen(
    J, symmetric=TRUE,
    only.values=TRUE
  )$values

  list(
    Information=J,
    Eigenvalues=eigenvalues,
    Projected_Signatures=Hp
  )
}

cat("Information framework loaded\n")
set.seed(2026)

N <- 120
noise <- 0.10

x <- 1 + rnorm(N,0,0.05)

H_test <- matrix(1,N,1)
G_test <- matrix(x,N,1)

Sigma_test <- diag(noise^2,N)

info <- fault_information(
  H_test,G_test,Sigma_test
)

J_numeric <- info$Information[1,1]

J_analytic <- (
  N - sum(x)^2/sum(x^2)
)/noise^2

print(data.frame(
  Numerical=J_numeric,
  Analytical=J_analytic,
  Difference=abs(J_numeric-J_analytic),
  Theoretical_SE=1/sqrt(J_numeric)
))
fault_information <- function(H, G, Sigma, tol=1e-10) {

  H <- as.matrix(H)
  G <- as.matrix(G)

  L <- t(chol(Sigma))

  Hw <- forwardsolve(L, H)
  Gw <- forwardsolve(L, G)

  s <- svd(Gw)

  keep <- s$d > tol * max(s$d)

  if (any(keep)) {
    U <- s$u[, keep, drop=FALSE]
    Hp <- Hw - U %*% crossprod(U, Hw)
  } else {
    Hp <- Hw
  }

  J <- crossprod(Hp)

  eigenvalues <- eigen(
    J,
    symmetric=TRUE,
    only.values=TRUE
  )$values

  return(list(
    Information=J,
    Eigenvalues=eigenvalues,
    Projected_Signatures=Hp
  ))
}
exists("fault_information")
set.seed(2026)

N <- 120
noise <- 0.10

x <- 1 + rnorm(N, 0, 0.05)

H_test <- matrix(1, N, 1)
G_test <- matrix(x, N, 1)

Sigma_test <- diag(noise^2, N)

info <- fault_information(
  H_test, G_test, Sigma_test
)

J_numeric <- info$Information[1,1]

J_analytic <- (
  N - sum(x)^2 / sum(x^2)
) / noise^2

print(data.frame(
  Numerical=J_numeric,
  Analytical=J_analytic,
  Difference=abs(J_numeric-J_analytic),
  Theoretical_SE=1/sqrt(J_numeric)
))

stopifnot(
  isTRUE(all.equal(J_numeric, J_analytic))
)

cat("Mathematical validation passed\n")
x_constant <- rep(1, N)

info_constant <- fault_information(
  H_test,
  matrix(x_constant, N, 1),
  Sigma_test
)

print(info_constant$Information)

cat("Information with variable operation:",
    J_numeric, "\n")

cat("Information with constant operation:",
    info_constant$Information[1,1], "\n")
H_unified <- matrix(
  c(
    1,0,1,-1,0,
    0,1,0,1,-1,
    0,0,0,1,0,
    0,0,0,0,1
  ),
  nrow=4,
  byrow=TRUE
)

colnames(H_unified) <- c(
  "Leak1","Leak2","InletBias",
  "IntermediateBias","OutletBias"
)

rownames(H_unified) <- c(
  "Balance1","Balance2",
  "Hydraulic1","Hydraulic2"
)

print(H_unified)
build_unified <- function(
    start_time,end_time,w=10) {

  ends <- seq(
    start_time+w,
    end_time,
    by=w
  )

  H_blocks <- list()
  G_blocks <- list()

  for(j in seq_along(ends)) {

    i <- match(ends[j],time)
    a <- match(ends[j]-w,time)

    if(is.na(i) || is.na(a)) {
      stop("Time index unavailable")
    }

    tau <- time[i]-time[a]

    d1 <- (h1_m[i]-h1_m[a])/tau
    d2 <- (h2_m[i]-h2_m[a])/tau

    idx <- (a+1):i

    x1 <- mean(sqrt(h1_m[idx]))
    x2 <- mean(sqrt(h2_m[idx]))

    G_blocks[[j]] <- diag(
      c(d1,d2,x1,x2)
    )

    H_blocks[[j]] <- H_unified
  }

  list(
    H=do.call(rbind,H_blocks),
    G=do.call(rbind,G_blocks),
    Intervals=length(ends)
  )
}
unified_data <- build_unified(
  start_time=100,
  end_time=500,
  w=10
)

M <- nrow(unified_data$H)

Sigma_unified <- diag(
  0.1^2,M
)

unified_info <- fault_information(
  unified_data$H,
  unified_data$G,
  Sigma_unified
)

cat("Fault information matrix:\n")
print(round(unified_info$Information,4))

cat("\nInformation eigenvalues:\n")
print(unified_info$Eigenvalues)

cat("\nNumber of intervals:\n")
print(unified_data$Intervals)
eig_fault <- eigen(
  unified_info$Information,
  symmetric=TRUE
)

rownames(eig_fault$vectors) <-
  colnames(H_unified)

colnames(eig_fault$vectors) <-
  paste0("Mode",1:5)

print(round(eig_fault$vectors,4))

tol_rank <- max(eig_fault$values)*1e-8

identifiable <- eig_fault$values >
  tol_rank

cat("Identifiable directions:",
    sum(identifiable),"\n")

cat("Unidentifiable directions:",
    sum(!identifiable),"\n")

cat("\nUnidentifiable fault combinations:\n")

print(round(
  eig_fault$vectors[
    ,!identifiable,drop=FALSE
  ],4
))
H_augmented <- rbind(
  H_unified,
  c(0,0,1,0,0)
)

G_augmented <- do.call(
  rbind,
  lapply(
    seq_len(unified_data$Intervals),
    function(j) {

      idx <- ((j-1)*4+1):(j*4)

      rbind(
        unified_data$G[idx,,drop=FALSE],
        c(0,0,0,0)
      )
    }
  )
)

H_augmented_all <- do.call(
  rbind,
  replicate(
    unified_data$Intervals,
    H_augmented,
    simplify=FALSE
  )
)

Sigma_augmented <- diag(
  0.1^2,
  nrow(H_augmented_all)
)

augmented_info <- fault_information(
  H_augmented_all,
  G_augmented,
  Sigma_augmented
)

cat("Original eigenvalues:\n")
print(unified_info$Eigenvalues)

cat("\nAugmented eigenvalues:\n")
print(augmented_info$Eigenvalues)
par(mfrow=c(1,1),mar=c(5,5,4,2))

e_original <- pmax(
  unified_info$Eigenvalues,0
)

e_augmented <- pmax(
  augmented_info$Eigenvalues,0
)

barplot(
  rbind(
    log10(1+e_original),
    log10(1+e_augmented)
  ),
  beside=TRUE,
  col=c("gray50","steelblue"),
  names.arg=paste("Mode",1:5),
  ylab="log10(1 + Information eigenvalue)",
  main="Effect of Sensor Augmentation"
)

legend(
  "topright",
  legend=c(
    "Original process",
    "Additional inlet measurement"
  ),
  fill=c("gray50","steelblue"),
  bty="n"
)
H_augmented <- rbind(
  H_unified,
  c(0,0,1,0,0)
)

G_augmented <- do.call(
  rbind,
  lapply(
    seq_len(unified_data$Intervals),
    function(j) {

      idx <- ((j-1)*4+1):(j*4)

      rbind(
        unified_data$G[idx,,drop=FALSE],
        c(0,0,0,0)
      )
    }
  )
)

H_augmented_all <- do.call(
  rbind,
  replicate(
    unified_data$Intervals,
    H_augmented,
    simplify=FALSE
  )
)

Sigma_augmented <- diag(
  0.1^2,
  nrow(H_augmented_all)
)

augmented_info <- fault_information(
  H_augmented_all,
  G_augmented,
  Sigma_augmented
)

cat("Original eigenvalues:\n")
print(unified_info$Eigenvalues)

cat("\nAugmented eigenvalues:\n")
print(augmented_info$Eigenvalues)
par(mfrow=c(1,1),mar=c(5,5,4,2))

e_original <- pmax(
  unified_info$Eigenvalues,0
)

e_augmented <- pmax(
  augmented_info$Eigenvalues,0
)

barplot(
  rbind(
    log10(1+e_original),
    log10(1+e_augmented)
  ),
  beside=TRUE,
  col=c("gray50","steelblue"),
  names.arg=paste("Mode",1:5),
  ylab="log10(1 + Information eigenvalue)",
  main="Effect of Sensor Augmentation"
)

legend(
  "topright",
  legend=c(
    "Original process",
    "Additional inlet measurement"
  ),
  fill=c("gray50","steelblue"),
  bty="n"
)
information_summary <- function(J) {

  ev <- eigen(J, symmetric=TRUE)

  lambda <- ev$values

  tol <- max(lambda)*1e-10

  identifiable <- lambda > tol

  SE <- rep(Inf,length(lambda))

  SE[identifiable] <-
    1/sqrt(lambda[identifiable])

  data.frame(
    Mode=seq_along(lambda),
    Eigenvalue=lambda,
    Identifiable=identifiable,
    Standard_Error=SE
  )
}

cat("ORIGINAL SYSTEM\n")

print(information_summary(
  unified_info$Information
))

cat("\nAUGMENTED SYSTEM\n")

print(information_summary(
  augmented_info$Information
))
practical_diagnosability <- function(
    J, delta=0.5,
    alpha=0.05, power=0.95) {

  values <- eigen(
    J,
    symmetric=TRUE,
    only.values=TRUE
  )$values

  tol <- max(values)*1e-10

  values[values < tol] <- 0

  required <- (
    qnorm(1-alpha/2)+qnorm(power)
  )^2/delta^2

  minimum <- min(values)

  data.frame(
    Minimum_Information=minimum,
    Required_Information=required,
    PDR=minimum/required,
    Sufficient=minimum >= required
  )
}

cat("Original process:\n")

print(practical_diagnosability(
  unified_info$Information
))

cat("\nAugmented process:\n")

print(practical_diagnosability(
  augmented_info$Information
))
N_grid <- seq(30, 1200, by=10)

excitation_grid <- seq(
  0, 0.30, length.out=150
)

noise_levels <- c(0.05, 0.10, 0.20)

required_info <- (
  qnorm(0.975)+qnorm(0.95)
)^2/0.5^2

information_formula <- function(
    N, excitation, noise, mu=1) {

  (N/noise^2) *
    excitation^2 /
    (mu^2+excitation^2)
}

par(
  mfrow=c(1,3),
  mar=c(5,4,4,1)
)

for(noise in noise_levels) {

  PDR_grid <- outer(
    N_grid,
    excitation_grid,
    function(N, excitation) {

      information_formula(
        N, excitation, noise
      ) / required_info
    }
  )

  image(
    N_grid,
    excitation_grid,
    log10(1+PDR_grid),
    col=hcl.colors(100,"YlGnBu"),
    zlim=c(0,4),
    xlab="Number of observations",
    ylab="Operating variation (SD)",
    main=paste("Noise =",noise,"L/s")
  )

  contour(
    N_grid,
    excitation_grid,
    PDR_grid,
    levels=1,
    add=TRUE,
    col="red",
    lwd=3,
    drawlabels=FALSE
  )

  legend(
    "topright",
    legend="PDR = 1",
    col="red",
    lwd=3,
    bty="n"
  )
}
minimum_observations <- function(
    excitation, noise, mu=1) {

  if(excitation <= 0) {
    return(Inf)
  }

  ceiling(
    required_info * noise^2 *
    (mu^2+excitation^2) /
    excitation^2
  )
}

planning_table <- expand.grid(
  Excitation=c(0,0.01,0.025,
               0.05,0.10,0.20),
  Noise=c(0.05,0.10,0.20)
)

planning_table$Minimum_N <- mapply(
  minimum_observations,
  planning_table$Excitation,
  planning_table$Noise
)

print(planning_table)
build_covariance <- function(
    start_time=100,
    end_time=500,
    w=10,
    augmented=FALSE,
    sigma_ref=0.0001) {

  ends <- seq(start_time+w,end_time,by=w)

  ids <- which(
    time >= start_time &
    time <= end_time
  )

  nt <- length(ids)
  m <- length(ends)
  p <- if(augmented) 5 else 4
  ns <- if(augmented) 6 else 5

  B <- matrix(0,p*m,ns*nt)

  for(j in seq_along(ends)) {

    a <- match(ends[j]-w,time)
    i <- match(ends[j],time)

    tau <- time[i]-time[a]

    idx <- (a+1):i

    loc <- match(idx,ids)

    la <- match(a,ids)
    li <- match(i,ids)

    weights <- rep(1/length(idx),
                   length(idx))

    rows <- (j-1)*p+seq_len(p)

    # Tank 1 conservation residual
    B[rows[1],loc] <- weights
    B[rows[1],nt+loc] <- -weights

    B[rows[1],3*nt+la] <- A1/tau
    B[rows[1],3*nt+li] <- -A1/tau

    # Tank 2 conservation residual
    B[rows[2],nt+loc] <- weights
    B[rows[2],2*nt+loc] <- -weights

    B[rows[2],4*nt+la] <- A2/tau
    B[rows[2],4*nt+li] <- -A2/tau

    # Intermediate hydraulic residual
    B[rows[3],nt+loc] <- weights

    B[rows[3],3*nt+loc] <-
      -weights*k1_est/
      (2*sqrt(h1_m[idx]))

    # Outlet hydraulic residual
    B[rows[4],2*nt+loc] <- weights

    B[rows[4],4*nt+loc] <-
      -weights*k2_est/
      (2*sqrt(h2_m[idx]))

    # Independent inlet reference sensor
    if(augmented) {

      B[rows[5],loc] <- weights

      B[rows[5],5*nt+loc] <- -weights
    }
  }

  sensor_sd <- c(
    rep(sigma_q,3*nt),
    rep(sigma_h,2*nt)
  )

  if(augmented) {
    sensor_sd <- c(
      sensor_sd,
      rep(sigma_ref,nt)
    )
  }

  # Convert flow residuals to L/s
  B <- B*1000

  BW <- sweep(B,2,sensor_sd,"*")

  Sigma <- tcrossprod(BW)

  list(
    Covariance=Sigma,
    Sensitivity=B,
    Intervals=m
  )
}

cat("Covariance framework loaded\n")
cov_original <- build_covariance(
  augmented=FALSE
)

cov_augmented <- build_covariance(
  augmented=TRUE
)

info_full <- fault_information(
  unified_data$H,
  unified_data$G,
  cov_original$Covariance
)

info_full_aug <- fault_information(
  H_augmented_all,
  G_augmented,
  cov_augmented$Covariance
)

cat("ORIGINAL SYSTEM\n")

print(information_summary(
  info_full$Information
))

cat("\nAUGMENTED SYSTEM\n")

print(information_summary(
  info_full_aug$Information
))

cat("\nORIGINAL PDR\n")

print(practical_diagnosability(
  info_full$Information
))

cat("\nAUGMENTED PDR\n")

print(practical_diagnosability(
  info_full_aug$Information
))
par(mfrow=c(1,2),mar=c(4,4,4,1))

image(
  cov2cor(cov_original$Covariance),
  col=hcl.colors(100,"Blue-Red 3"),
  zlim=c(-1,1),
  main="Original Residual Correlation",
  xlab="Residual index",
  ylab="Residual index"
)

image(
  cov2cor(cov_augmented$Covariance),
  col=hcl.colors(100,"Blue-Red 3"),
  zlim=c(-1,1),
  main="Augmented Residual Correlation",
  xlab="Residual index",
  ylab="Residual index"
)
cov_original <- build_covariance(
  augmented=FALSE
)

cov_augmented <- build_covariance(
  augmented=TRUE
)

info_full <- fault_information(
  unified_data$H,
  unified_data$G,
  cov_original$Covariance
)

info_full_aug <- fault_information(
  H_augmented_all,
  G_augmented,
  cov_augmented$Covariance
)

cat("ORIGINAL SYSTEM\n")

print(information_summary(
  info_full$Information
))

cat("\nAUGMENTED SYSTEM\n")

print(information_summary(
  info_full_aug$Information
))

cat("\nORIGINAL PDR\n")

print(practical_diagnosability(
  info_full$Information
))

cat("\nAUGMENTED PDR\n")

print(practical_diagnosability(
  info_full_aug$Information
))
par(mfrow=c(1,2),mar=c(4,4,4,1))

image(
  cov2cor(cov_original$Covariance),
  col=hcl.colors(100,"Blue-Red 3"),
  zlim=c(-1,1),
  main="Original Residual Correlation",
  xlab="Residual index",
  ylab="Residual index"
)

image(
  cov2cor(cov_augmented$Covariance),
  col=hcl.colors(100,"Blue-Red 3"),
  zlim=c(-1,1),
  main="Augmented Residual Correlation",
  xlab="Residual index",
  ylab="Residual index"
)
dir.create(
  "results",
  showWarnings=FALSE
)

validate_full_covariance <- function(
    augmented = TRUE,
    M = 3000,
    start_time = 100,
    end_time = 200,
    w = 10,
    sigma_ref = 0.0001) {

  set.seed(2026)

  model <- build_covariance(
    start_time = start_time,
    end_time = end_time,
    w = w,
    augmented = augmented,
    sigma_ref = sigma_ref
  )

  ids <- which(
    time >= start_time &
    time <= end_time
  )

  nt <- length(ids)

  ends <- seq(
    start_time + w,
    end_time,
    by = w
  )

  p <- if(augmented) 5 else 4

  residual_function <- function(
      Q1,Q2,Q3,H1,H2,Qref) {

    out <- numeric(p*length(ends))

    for(j in seq_along(ends)) {

      a <- match(ends[j]-w,time[ids])
      i <- match(ends[j],time[ids])

      idx <- (a+1):i
      tau <- time[ids[i]]-time[ids[a]]

      r1 <- mean(Q1[idx]-Q2[idx]) -
        A1*(H1[i]-H1[a])/tau

      r2 <- mean(Q2[idx]-Q3[idx]) -
        A2*(H2[i]-H2[a])/tau

      r3 <- mean(
        Q2[idx]-k1_est*sqrt(H1[idx])
      )

      r4 <- mean(
        Q3[idx]-k2_est*sqrt(H2[idx])
      )

      rr <- c(r1,r2,r3,r4)

      if(augmented) {
        rr <- c(
          rr,
          mean(Q1[idx]-Qref[idx])
        )
      }

      rows <- (j-1)*p+seq_len(p)

      out[rows] <- rr*1000
    }

    out
  }

  Q1 <- q1_m[ids]
  Q2 <- q2_m[ids]
  Q3 <- q3_m[ids]

  H1 <- h1_m[ids]
  H2 <- h2_m[ids]

  baseline <- residual_function(
    Q1,Q2,Q3,H1,H2,Q1
  )

  errors <- replicate(M,{

    residual_function(
      Q1+rnorm(nt,0,sigma_q),
      Q2+rnorm(nt,0,sigma_q),
      Q3+rnorm(nt,0,sigma_q),
      H1+rnorm(nt,0,sigma_h),
      H2+rnorm(nt,0,sigma_h),
      Q1+rnorm(nt,0,sigma_ref)
    )-baseline

  })

  empirical <- cov(t(errors))
  theoretical <- model$Covariance

  relative_error <- norm(
    empirical-theoretical,"F"
  )/norm(theoretical,"F")

  variance_error <- mean(
    abs(
      diag(empirical)/
      diag(theoretical)-1
    )
  )

  list(
    Theoretical=theoretical,
    Empirical=empirical,
    Errors=errors,
    Relative_Error=relative_error,
    Mean_Variance_Error=variance_error
  )
}

validation_original <-
  validate_full_covariance(FALSE)

validation_augmented <-
  validate_full_covariance(TRUE)

print(data.frame(
  System=c("Original","Augmented"),
  Relative_Covariance_Error=c(
    validation_original$Relative_Error,
    validation_augmented$Relative_Error
  ),
  Mean_Variance_Error=c(
    validation_original$Mean_Variance_Error,
    validation_augmented$Mean_Variance_Error
  )
))
resolution_diagnosability <- function(
    J,
    delta=0.5,
    confidence=0.95,
    tol=1e-10) {

  J <- (J+t(J))/2

  ev <- eigen(
    J,
    symmetric=TRUE,
    only.values=TRUE
  )$values

  p <- ncol(J)

  cutoff <- tol*max(1,max(abs(ev)))

  if(min(ev) < -cutoff) {
    stop("Information matrix is not PSD")
  }

  rank_J <- sum(ev > cutoff)

  lambda_min <- if(rank_J < p) {
    0
  } else {
    min(ev)
  }

  required <- qchisq(
    confidence,df=p
  )/delta^2

  radius <- if(lambda_min==0) {
    Inf
  } else {
    sqrt(
      qchisq(confidence,df=p)/
      lambda_min
    )
  }

  status <- if(rank_J < p) {

    "Structurally deficient"

  } else if(lambda_min < required) {

    "Practically deficient"

  } else {

    "Resolution sufficient"
  }

  data.frame(
    Rank=rank_J,
    Fault_Dimensions=p,
    Minimum_Information=lambda_min,
    Required_Information=required,
    Resolution_Radius=radius,
    Target_Resolution=delta,
    PDR=lambda_min/required,
    Status=status
  )
}

cat("ORIGINAL SYSTEM\n")

print(resolution_diagnosability(
  info_full$Information
))

cat("\nAUGMENTED SYSTEM\n")

print(resolution_diagnosability(
  info_full_aug$Information
))
evaluate_intervention <- function(
    T,
    augmented = TRUE,
    sigma_ref = 0.0001,
    delta = 0.5,
    w = 10) {

  p <- if(augmented) 5 else 4

  n_blocks <- T/w

  stopifnot(n_blocks == floor(n_blocks))

  rows <- seq_len(p*n_blocks)

  if(augmented) {

    H_now <- H_augmented_all[
      rows,,drop=FALSE
    ]

    G_now <- G_augmented[
      rows,,drop=FALSE
    ]

  } else {

    H_now <- unified_data$H[
      rows,,drop=FALSE
    ]

    G_now <- unified_data$G[
      rows,,drop=FALSE
    ]
  }

  covariance <- build_covariance(
    start_time=100,
    end_time=100+T,
    w=w,
    augmented=augmented,
    sigma_ref=sigma_ref
  )$Covariance

  stopifnot(
    nrow(H_now)==nrow(covariance),
    nrow(G_now)==nrow(covariance)
  )

  info <- fault_information(
    H_now,
    G_now,
    covariance
  )

  result <- resolution_diagnosability(
    info$Information,
    delta=delta
  )

  data.frame(
    Duration=T,
    Augmented=augmented,
    Reference_Noise=if(augmented) {
      sigma_ref*1000
    } else {
      NA_real_
    },
    Rank=result$Rank,
    Minimum_Information=
      result$Minimum_Information,
    Resolution_Radius=
      result$Resolution_Radius,
    PDR=result$PDR,
    Feasible=result$PDR>=1
  )
}

cat("Intervention evaluator loaded\n")
print(evaluate_intervention(
  T=400,
  augmented=FALSE
))

print(evaluate_intervention(
  T=400,
  augmented=TRUE,
  sigma_ref=0.0001
))
durations <- seq(50,400,by=50)

reference_noise <- c(
  0.000025,
  0.00005,
  0.0001,
  0.0002
)

intervention_results <- do.call(
  rbind,
  lapply(durations,function(T) {

    original <- evaluate_intervention(
      T=T,
      augmented=FALSE
    )

    augmented <- do.call(
      rbind,
      lapply(reference_noise,function(s) {

        evaluate_intervention(
          T=T,
          augmented=TRUE,
          sigma_ref=s
        )

      })
    )

    rbind(original,augmented)
  })
)

print(intervention_results)

cat("Total interventions evaluated:",
    nrow(intervention_results),"\n")
intervention_cost <- function(
    T,
    augmented,
    reference_noise,
    c_T=0.01,
    c_s=5,
    c_p=1,
    sigma_0=0.1) {

  if(!augmented) {
    return(c_T*T)
  }

  c_T*T+c_s+
    c_p*(sigma_0/reference_noise)^2
}

intervention_results$Cost <- mapply(
  intervention_cost,
  intervention_results$Duration,
  intervention_results$Augmented,
  intervention_results$Reference_Noise
)

select_intervention <- function(results) {

  feasible <- subset(
    results,
    Feasible==TRUE
  )

  if(nrow(feasible)==0) {

    best <- results[
      which.max(results$PDR),,
      drop=FALSE
    ]

    return(list(
      Status="No feasible intervention",
      Best_Available=best
    ))
  }

  optimal <- feasible[
    which.min(feasible$Cost),,
    drop=FALSE
  ]

  list(
    Status="Feasible intervention found",
    Optimal=optimal
  )
}

print(select_intervention(
  intervention_results
))
fault_labels <- c(
  "Tank 1 Leak",
  "Tank 2 Leak",
  "Inlet Bias",
  "Intermediate Bias",
  "Outlet Bias"
)

weakest_direction <- function(J) {

  J <- (J+t(J))/2

  e <- eigen(J,symmetric=TRUE)

  v <- e$vectors[,ncol(J)]

  data.frame(
    Fault=fault_labels,
    Loading=v,
    Contribution=v^2,
    Percent=100*v^2
  )
}

cat("ORIGINAL SYSTEM\n")

print(weakest_direction(
  info_full$Information
))

cat("AUGMENTED SYSTEM\n")

print(weakest_direction(
  info_full_aug$Information
))
weak <- weakest_direction(
  info_full_aug$Information
)

par(mfrow=c(1,1),mar=c(9,5,4,2))

barplot(
  weak$Percent,
  names.arg=weak$Fault,
  las=2,
  col="steelblue",
  ylab="Contribution to weakest mode (%)",
  main="Remaining Diagnostic Bottleneck"
)
# Targeted intervention screening

J_current <- info_full_aug$Information

fault_labels <- c(
  "Tank 1 Leak",
  "Tank 2 Leak",
  "Inlet Bias",
  "Intermediate Bias",
  "Outlet Bias"
)

sensor_noise <- c(
  0.025, 0.05, 0.1, 0.2, 0.5
)

screening_results <- do.call(
  rbind,
  lapply(1:5, function(j) {

    do.call(
      rbind,
      lapply(sensor_noise, function(s) {

        h <- numeric(5)
        h[j] <- 1

        J_new <- J_current +
          tcrossprod(h) / s^2

        result <- resolution_diagnosability(
          J_new,
          delta = 0.5
        )

        data.frame(
          Target = fault_labels[j],
          Noise = s,
          Minimum_Information =
            result$Minimum_Information,
          Resolution_Radius =
            result$Resolution_Radius,
          PDR = result$PDR,
          Feasible = result$PDR >= 1
        )
      })
    )
  })
)

print(screening_results)
J_current <- info_full_aug$Information

fault_labels <- c(
  "Tank 1 Leak",
  "Tank 2 Leak",
  "Inlet Bias",
  "Intermediate Bias",
  "Outlet Bias"
)

noise_levels <- c(
  0.025, 0.05, 0.1, 0.2, 0.5
)

joint_results <- list()
counter <- 1

for(k in 1:3) {

  combinations <- combn(
    1:5, k, simplify=FALSE
  )

  for(indices in combinations) {

    for(s in noise_levels) {

      J_new <- J_current

      for(j in indices) {

        h <- numeric(5)
        h[j] <- 1

        J_new <- J_new +
          tcrossprod(h)/s^2
      }

      result <- resolution_diagnosability(
        J_new,
        delta=0.5
      )

      joint_results[[counter]] <- data.frame(
        Sensors=k,
        Targets=paste(
          fault_labels[indices],
          collapse=" + "
        ),
        Noise=s,
        Minimum_Information=
          result$Minimum_Information,
        Resolution_Radius=
          result$Resolution_Radius,
        PDR=result$PDR,
        Feasible=result$PDR>=1
      )

      counter <- counter+1
    }
  }
}

joint_results <- do.call(
  rbind, joint_results
)

cat("Configurations evaluated:",
    nrow(joint_results), "\n")

cat("Feasible configurations:",
    sum(joint_results$Feasible), "\n")

print(head(
  joint_results[
    order(-joint_results$PDR),
  ], 15
))
adaptive_intervention <- function(
    J,
    noise = 0.1,
    delta = 0.5,
    max_sensors = 5) {

  p <- ncol(J)
  available <- seq_len(p)
  selected <- integer(0)

  history <- data.frame(
    Step = 0,
    Selected = "None",
    Minimum_Information = min(
      eigen(J, symmetric=TRUE)$values
    ),
    PDR = resolution_diagnosability(
      J, delta=delta
    )$PDR
  )

  for(step in seq_len(max_sensors)) {

    current <- resolution_diagnosability(
      J, delta=delta
    )

    if(current$PDR >= 1 ||
       length(available)==0) {
      break
    }

    scores <- sapply(
      available, function(j) {

        h <- diag(p)[,j]

        J_candidate <- J +
          tcrossprod(h)/noise^2

        min(eigen(
          J_candidate,
          symmetric=TRUE,
          only.values=TRUE
        )$values)
      }
    )

    chosen <- available[which.max(scores)]

    h <- diag(p)[,chosen]

    J <- J + tcrossprod(h)/noise^2

    selected <- c(selected,chosen)

    available <- setdiff(
      available,chosen
    )

    result <- resolution_diagnosability(
      J,delta=delta
    )

    history <- rbind(
      history,
      data.frame(
        Step=step,
        Selected=fault_labels[chosen],
        Minimum_Information=
          result$Minimum_Information,
        PDR=result$PDR
      )
    )
  }

  list(
    History=history,
    Selected=selected,
    Final_Information=J,
    Feasible=tail(history$PDR,1)>=1
  )
}

adaptive_result <- adaptive_intervention(
  J_current,
  noise=0.1
)

print(adaptive_result$History)
comparison_adaptive <- do.call(
  rbind,
  lapply(noise_levels,function(s) {

    a <- adaptive_intervention(
      J_current,
      noise=s,
      max_sensors=3
    )

    k <- length(a$Selected)

    candidates <- subset(
      joint_results,
      Noise==s & Sensors==k
    )

    optimal <- max(candidates$PDR)

    achieved <- tail(
      a$History$PDR,1
    )

    data.frame(
      Noise=s,
      Interventions=k,
      Adaptive_PDR=achieved,
      Optimal_PDR=optimal,
      Efficiency=achieved/optimal,
      Feasible=a$Feasible
    )
  })
)

print(comparison_adaptive)

print(comparison_adaptive,
      row.names=FALSE)
ceiling_results <- do.call(
  rbind,
  lapply(1:5, function(j) {

    remaining <- setdiff(1:5,j)

    J_restricted <- J_current[
      remaining,remaining,
      drop=FALSE
    ]

    lambda_limit <- min(eigen(
      J_restricted,
      symmetric=TRUE,
      only.values=TRUE
    )$values)

    required <- qchisq(
      0.95,df=5
    )/0.5^2

    data.frame(
      Target=fault_labels[j],
      Maximum_Information=lambda_limit,
      Maximum_PDR=lambda_limit/required,
      Ceiling_Above_Target=
        lambda_limit>required
    )
  })
)

print(ceiling_results)
intervention_ceiling <- function(
    J, a, delta=0.5, alpha=0.05) {

  p <- ncol(J)

  stopifnot(
    nrow(J) == p,
    length(a) == p,
    all(is.finite(a)),
    sum(a^2) > 0,
    p > 1
  )

  J <- (J + t(J))/2

  # Orthogonal complement of measurement direction
  Q_full <- qr.Q(
    qr(matrix(a, ncol=1)),
    complete=TRUE
  )

  Q <- Q_full[, -1, drop=FALSE]

  # Information in unmeasured directions
  J_restricted <- crossprod(Q, J %*% Q)

  lambda_limit <- max(
    0,
    min(eigen(
      J_restricted,
      symmetric=TRUE,
      only.values=TRUE
    )$values)
  )

  required <- qchisq(
    1-alpha, df=p
  )/delta^2

  data.frame(
    Maximum_Information=lambda_limit,
    Maximum_PDR=lambda_limit/required,
    Resolution_Limit=if(lambda_limit > 0) {
      sqrt(qchisq(1-alpha,p)/lambda_limit)
    } else {
      Inf
    },
    Potentially_Feasible=lambda_limit > required
  )
}

# Validate against previous coordinate-based ceilings

generalized_results <- do.call(
  rbind,
  lapply(1:5, function(j) {

    cbind(
      Target=fault_labels[j],
      intervention_ceiling(
        J_current,
        diag(5)[,j]
      )
    )
  })
)

print(generalized_results)

stopifnot(
  isTRUE(all.equal(
    generalized_results$Maximum_Information,
    ceiling_results$Maximum_Information
  ))
)

cat("Generalized ceiling validation passed\n")
eig <- eigen(
  J_current,
  symmetric=TRUE
)

weakest_direction <- eig$vectors[,5]

print(data.frame(
  Fault=fault_labels,
  Sensitivity=weakest_direction
))

print(intervention_ceiling(
  J_current,
  weakest_direction
))

cat("Second-smallest eigenvalue:",
    eig$values[4], "\n")
print(build_covariance)

print(dim(unified_data$H))
print(dim(unified_data$G))

print(dim(H_augmented_all))
print(dim(G_augmented))

print(head(unified_data$H,12))
print(head(H_augmented_all,15))
print(head(G_augmented,15))

print(sigma_q)
print(sigma_h)
physical_information <- function(
    refs = integer(0),
    sigma_ref = 0.0001) {

  refs <- sort(unique(refs))

  stopifnot(
    all(refs %in% 1:3),
    sigma_ref > 0
  )

  base <- build_covariance(
    augmented=FALSE
  )

  B0 <- base$Sensitivity
  H0 <- unified_data$H
  G0 <- unified_data$G

  m <- base$Intervals
  nt <- ncol(B0)/5

  nr <- length(refs)
  p <- 4 + nr

  stopifnot(
    nrow(H0)==4*m,
    nrow(G0)==4*m,
    nt==401
  )

  Bnew <- matrix(
    0,p*m,(5+nr)*nt
  )

  Hnew <- matrix(
    0,p*m,ncol(H0)
  )

  Gnew <- matrix(
    0,p*m,ncol(G0)
  )

  for(j in seq_len(m)) {

    old <- (j-1)*4 + 1:4
    new <- (j-1)*p + 1:4

    Bnew[new,seq_len(5*nt)] <-
      B0[old,,drop=FALSE]

    Hnew[new,] <- H0[old,]
    Gnew[new,] <- G0[old,]

    if(nr > 0) {

      idx <- ((j-1)*10+2):(j*10+1)

      for(k in seq_along(refs)) {

        sensor <- refs[k]

        row <- (j-1)*p+4+k

        original_cols <-
          (sensor-1)*nt+idx

        reference_cols <-
          (5+k-1)*nt+idx

        Bnew[row,original_cols] <-
          1000/length(idx)

        Bnew[row,reference_cols] <-
          -1000/length(idx)

        Hnew[row,sensor+2] <- 1
      }
    }
  }

  sensor_sd <- c(
    rep(sigma_q,3*nt),
    rep(sigma_h,2*nt),
    rep(sigma_ref,nr*nt)
  )

  BW <- sweep(
    Bnew,2,sensor_sd,"*"
  )

  Sigma <- tcrossprod(BW)

  info <- fault_information(
    Hnew,Gnew,Sigma
  )

  list(
    Information=info$Information,
    Covariance=Sigma,
    H=Hnew,
    G=Gnew,
    B=Bnew
  )
}

cat("Physical instrumentation model loaded\n")
physical_information <- function(
    refs = integer(0),
    sigma_ref = 0.0001) {

  refs <- sort(unique(refs))

  stopifnot(
    all(refs %in% 1:3),
    sigma_ref > 0
  )

  base <- build_covariance(
    augmented=FALSE
  )

  B0 <- base$Sensitivity
  H0 <- unified_data$H
  G0 <- unified_data$G

  m <- base$Intervals
  nt <- ncol(B0)/5

  nr <- length(refs)
  p <- 4 + nr

  stopifnot(
    nrow(H0)==4*m,
    nrow(G0)==4*m,
    nt==401
  )

  Bnew <- matrix(
    0,p*m,(5+nr)*nt
  )

  Hnew <- matrix(
    0,p*m,ncol(H0)
  )

  Gnew <- matrix(
    0,p*m,ncol(G0)
  )

  for(j in seq_len(m)) {

    old <- (j-1)*4 + 1:4
    new <- (j-1)*p + 1:4

    Bnew[new,seq_len(5*nt)] <-
      B0[old,,drop=FALSE]

    Hnew[new,] <- H0[old,]
    Gnew[new,] <- G0[old,]

    if(nr > 0) {

      idx <- ((j-1)*10+2):(j*10+1)

      for(k in seq_along(refs)) {

        sensor <- refs[k]

        row <- (j-1)*p+4+k

        original_cols <-
          (sensor-1)*nt+idx

        reference_cols <-
          (5+k-1)*nt+idx

        Bnew[row,original_cols] <-
          1000/length(idx)

        Bnew[row,reference_cols] <-
          -1000/length(idx)

        Hnew[row,sensor+2] <- 1
      }
    }
  }

  sensor_sd <- c(
    rep(sigma_q,3*nt),
    rep(sigma_h,2*nt),
    rep(sigma_ref,nr*nt)
  )

  BW <- sweep(
    Bnew,2,sensor_sd,"*"
  )

  Sigma <- tcrossprod(BW)

  info <- fault_information(
    Hnew,Gnew,Sigma
  )

  list(
    Information=info$Information,
    Covariance=Sigma,
    H=Hnew,
    G=Gnew,
    B=Bnew
  )
}

cat("Physical instrumentation model loaded\n")
physical_original <- physical_information()

physical_inlet <- physical_information(
  refs=1
)

error_original <- max(abs(
  physical_original$Information -
  info_full$Information
))

error_inlet <- max(abs(
  physical_inlet$Information -
  info_full_aug$Information
))

cat("Original information error:",
    error_original,"\n")

cat("Inlet information error:",
    error_inlet,"\n")

stopifnot(
  error_original < 1e-5,
  error_inlet < 1e-5
)

cat("Physical model validation passed\n")
physical_configs <- list(
  integer(0),
  1,
  2,
  3,
  c(1,2),
  c(1,3),
  c(2,3),
  c(1,2,3)
)

ref_labels <- c(
  "Inlet",
  "Intermediate",
  "Outlet"
)

physical_noise <- c(
  0.025,0.05,0.1,0.2,0.5
)

physical_results <- do.call(
  rbind,
  lapply(physical_configs,function(refs) {

    do.call(
      rbind,
      lapply(physical_noise,function(s) {

        model <- physical_information(
          refs=refs,
          sigma_ref=s/1000
        )

        d <- resolution_diagnosability(
          model$Information,
          delta=0.5
        )

        data.frame(
          Configuration=if(length(refs)==0) {
            "Original"
          } else {
            paste(
              ref_labels[refs],
              collapse=" + "
            )
          },
          Sensors=length(refs),
          Noise=s,
          Rank=d$Rank,
          Minimum_Information=
            d$Minimum_Information,
          Resolution=
            d$Resolution_Radius,
          PDR=d$PDR,
          Feasible=d$PDR>=1
        )
      })
    )
  })
)

print(physical_results)

cat("Feasible configurations:",
    sum(physical_results$Feasible),
    "\n")

cat("\nBEST PHYSICAL CONFIGURATIONS\n")

print(head(
  physical_results[
    order(-physical_results$PDR),
  ],10
))
selected <- subset(
  physical_results,
  Noise==0.1
)

par(mfrow=c(1,1),
    mar=c(10,5,4,2))

barplot(
  selected$PDR,
  names.arg=selected$Configuration,
  las=2,
  col=ifelse(
    selected$Feasible,
    "seagreen3",
    "steelblue"
  ),
  ylim=c(
    0,
    max(1.2,selected$PDR)*1.1
  ),
  ylab="Practical Diagnosability Ratio",
  main="Physical Instrumentation Optimization"
)

abline(
  h=1,
  col="red",
  lty=2,
  lwd=2
)

write.csv(
  physical_results,
  "results/Physical_Interventions.csv",
  row.names=FALSE
)

selected <- subset(
  physical_results,
  Noise == 0.1
)

par(mfrow=c(1,1), mar=c(11,5,3,2))

bp <- barplot(
  log10(1 + selected$PDR),
  names.arg=selected$Configuration,
  las=2,
  col=ifelse(
    selected$Feasible,
    "seagreen3",
    "steelblue"
  ),
  yaxt="n",
  ylim=c(
    0,
    max(log10(1+selected$PDR))*1.15
  ),
  ylab="Practical Diagnosability Ratio",
  main="Reference Instrumentation and Diagnosability",
  cex.names=0.75
)

ticks <- c(0,0.1,0.5,1,5,10,50,100,200)

axis(
  2,
  at=log10(1+ticks),
  labels=ticks,
  las=1
)

abline(
  h=log10(2),
  col="red",
  lty=2,
  lwd=2
)

text(
  bp,
  log10(1+selected$PDR),
  labels=formatC(
    selected$PDR,
    digits=3,
    format="f"
  ),
  pos=3,
  cex=0.75
)

print(selected, row.names=FALSE)
ls()
ls()
dir.create(
  "results",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results",
  recursive = TRUE,
  showWarnings = FALSE
)


dev.off()
cat("Replay reached end\n")
