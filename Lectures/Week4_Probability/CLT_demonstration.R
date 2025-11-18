### PURPOSE OF THIS SCRIPT
## Script to explore the Central Limit Theorem (CLT)


# Load dependencies ------------------------------------------------------------

library(dplyr)
library(ggplot2)


# CLT demonstration ------------------------------------------------------------




N <- 1
samps <- 100000

x <-  sapply(rep(N, times = samps),
             function(x) sum(rpois(x, 3)),
             simplify = TRUE) %>% as.vector()


combinedx <- c(x,
               rnorm(samps, mean = mean(x), sd = sd(x))
)


tibble(
  x = combinedx,
  distribution = factor(rep(
    c("Actual", "CLT"),
    each = samps
  ),
  levels = c("Actual", "CLT"))

) %>%
  ggplot(
    aes(x = x,
        color = distribution,
        fill = distribution)
  ) +
  geom_histogram(
    aes(
      y = after_stat(count / sum(count))
    ),
    alpha = 0.1,
    binwidth = 1,
    position = "identity"
  ) +
  scale_color_manual(
    values = c("black", "darkcyan")
  ) +
  scale_fill_manual(
    values = c("black", "darkcyan")
  ) +
  theme_classic() +
  xlab("x") +
  ylab("fraction of data")

