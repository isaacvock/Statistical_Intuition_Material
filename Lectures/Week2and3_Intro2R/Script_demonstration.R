### PURPOSE OF THIS SCRIPT
## Example of what your R script submissions (i.e., for problem sets or in-class
## exercises), can look like


# Solution to fake problem 1 ---------------------------------------------------

### Load dependencies
library(dplyr)
library(ggplot2)


### Code to generate required plot

dataset <- tibble(
  y = rnorm(1000),
  x = rnorm(1000)
)


dataset %>%
  ggplot(
    aes(x = x, y = y)
  ) +
  geom_point(alpha = 0.2) +
  stat_smooth(method = "lm",
              formula = y ~ x,
              geom = "smooth") +
  theme_classic() +
  ggtitle("My solution")


# Solution to fake problem 2 ---------------------------------------------------


### Load dependencies

library(dplyr)
library(ggplot2)


### Functions used throughout

simulate_nrseq <- function(nt = 200,
                           seqdepth = 1000*nt,
                           readlen = 150,
                           tl = 4,
                           phigh = 0.05,
                           pold = 0.002,
                           kdeg_logmean = -1.9,
                           kdeg_logsd = 0.7,
                           ksyn_logmean = 2.3,
                           ksyn_logsd = 0.7,
                           Ucont_alpha = 25,
                           Ucont_beta = 75){

  ### Simulate transcript parameters
  kdegs <- rlnorm(nt, kdeg_logmean, kdeg_logsd)
  ksyns <- rlnorm(nt, ksyn_logmean, ksyn_logsd)
  Rss <- ksyns / kdegs
  rel_abundance <- Rss / sum(Rss)
  fns <- 1 - exp(-kdegs*tl)

  Uconts <- rbeta(nt, Ucont_alpha, Ucont_beta)

  ### Simulate read counts for each transcript
  reads_per_t <- rmultinom(1,
                           size = seqdepth,
                           prob = rel_abundance)[,1]

  ### Simulate read-specific data

  newness <- rbinom(seqdepth,
                    size = 1,
                    prob = rep(fns, times = reads_per_t))

  nT <- rbinom(seqdepth,
               size = readlen,
               prob = rep(Uconts, times = reads_per_t))

  TC <- rbinom(seqdepth,
               size = nT,
               prob = phigh * newness + pold)

  ### Compile data

  sim_df <- tibble(
    transcript = paste0("transcript", rep(1:nt, times = reads_per_t)),
    TC = TC,
    nT = nT,
    newness = newness
  )

  par_df <- tibble(
    transcript = paste0("transcript", 1:nt),
    kdeg = kdegs,
    ksyn = ksyns,
    fn = fns,
    reads = reads_per_t
  )

  return(
    list(
      cB = sim_df,
      truth = par_df
    )
  )

}


# Logit and sigmoid
logit <- function(x) log(x / (1-x))
inv_logit <- function(x) exp(x) / (1 + exp(x))

# Two-component mixture model likelihood
tcbmm_L <- function(params, muts, nucs, n){

  ### Convert to natural scale
  phigh <- inv_logit(params[1])
  plow <- inv_logit(params[2])
  fxn_new <- inv_logit(params[3])

  ### Calculate likelihood
  L <- n*log(
    fxn_new * dbinom(muts, nucs, prob = phigh) +
      (1 - fxn_new) * dbinom(muts, nucs, prob = plow)
  )

  ### optim() minimizes by default
  ### minimizing negative likelihood = maximizing likelihood
  return(-sum(L))

}

### Simulate data
simdata <- simulate_nrseq(nt = 1000, phigh = 0.02)


### Analyze data
estimates <- simdata$cB %>%
  dplyr::count(transcript, TC, nT) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(transcript) %>%

  ## Fit model
  dplyr::summarise(
    fit = list(I(optim(
      c(logit(0.05),
        logit(0.002),
        logit(0.5)),
      fn = tcbmm_L,
      muts = TC,
      nucs = nT,
      n = n,
      method = "L-BFGS-B",
      lower = c(-9, -9, -9),
      upper = c(0, 0, 9)
    )))
  ) %>%

  ## Extract parameter estimates
  dplyr::mutate(
    p1 = inv_logit(purrr::map_dbl(fit, ~ .x$par[1])),
    p2 = inv_logit(purrr::map_dbl(fit, ~ .x$par[2])),
    fxn = inv_logit(purrr::map_dbl(fit, ~ .x$par[3]))
  ) %>%
  dplyr::ungroup() %>%
  dplyr::rowwise() %>%

  ## Deal with potential label flipping
  dplyr::mutate(
    phigh = pmax(p1, p2),
    plow = pmin(p1, p2),
    fxn_new = ifelse(p1 > p2, fxn, 1 - fxn)
  )

### Make plot

ptcbmm_rcol <- estimates %>%
  dplyr::inner_join(simdata$truth,
                    by = "transcript") %>%
  ggplot(aes(x = fn,
             y = fxn_new,
             color = log10(reads))) +
  geom_point(alpha = 0.75) +
  scale_color_viridis_c() +
  theme_classic() +
  geom_abline(slope = 1,
              intercept = 0,
              color = 'darkred',
              linewidth = 1,
              linetype = 'dotted') +
  xlab("True fn") +
  ylab("TCBMM fn est.")

ptcbmm_rcol


