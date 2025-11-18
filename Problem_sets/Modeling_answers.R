library(dplyr)

simulate_mm <- function(Vmax, Km, S, sd){

  vtrue <- (Vmax*S)/(Km + S)

  vnoisy <- rnorm(length(S), mean = vtrue, sd = sd)

  return(tibble(
    S = S,
    vmeas = vnoisy,
    vtrue = vtrue
  ))

}

simdata <- simulate_mm(2, 40, rep(c(1, 10, 40, 100,
                                  1, 10, 40, 100,
                                  1, 10, 40, 100,
                                  1, 10, 40, 100),
                                  times = 2), sd = 0.05)




plot(simdata$S, simdata$vmeas)
points(simdata$S, simdata$vtrue, col = "blue")

plot(numS_data$S, numS_data$v)
lines(numS_data$S, numS_data$vtrue)



simdata


mm_L <- function(pars, v, S){


  means <- exp(pars[1])*S / (exp(pars[2]) + S)

  ll <- dnorm(v, mean = means, sd = 0.05, log = TRUE)


  if(!all(is.finite(ll))){
    browser()
  }

  return(-sum(ll))

}

fit <- optim(
  par = c(5.5, 2.5),
  fn = mm_L,
  v = simdata$vmeas,
  S = simdata$S,
  # v = numS_data$v[numS_data$v > 0],
  # S = numS_data$v[numS_data$v > 0],
  method = "L-BFGS-B",
  lower = c(-Inf, -Inf),
  upper = c(Inf, Inf),
  hessian = TRUE
)

mm_L(fit$par, v = simdata$vmeas, S = simdata$S)

exp(fit$par)
sqrt(diag(solve(fit$hessian)))


N <- 1000
Km_grid <- rep(seq(from = log(0.01), to = log(10000), length.out = N),
               each = N)
Vmax_grid <- rep(seq(from = log(0.01), to = log(1000), length.out = N),
                 times = N)

ll_tbl <- tibble(
  Km = Km_grid,
  Vmax = Vmax_grid
) %>%
  rowwise() %>%
  mutate(
    ll = mm_L(pars = c(Vmax, Km), v = simdata$vmeas, S = simdata$S)
  )


ll_tbl %>%
  mutate(ll = ifelse(
    ll > 100, 100,
    ll
  )) %>%
  ggplot(
    aes(x = Km,
        y = Vmax,
        fill = ll)
  ) +
  geom_tile() +
  scale_fill_viridis_c() +
  xlab("Km") +
  ylab("Vmax")


