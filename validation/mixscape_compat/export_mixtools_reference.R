#!/usr/bin/env Rscript
# What the mixture fit of Seurat's RunMixscape returns on constructed projections, for the unit case
# mixscape_mixture_is_the_fit_runmixscape_gets (analysis/tests/unit/test_regulatory_perturbation.cpp).
# usage: export_mixtools_reference.R OUT.hpp
# mixtools::normalmixEM is called as RunMixscape calls it, by its documented arguments, and only what it returns is
# read (lambda, mu, sigma, loglik, all.loglik): first component fixed at the control mean and SD, no mixing
# proportions given, after set.seed(1) (RunMixscape's cell lookup, SeuratObject's WhichCells, calls set.seed(1)
# before every fit). The same call given lambda = runif(2) / sum(runif(2)) drawn after set.seed(1) is checked to
# return the same fit: that is the start in effect.
# The projections are formulas the test repeats: 200 control values and 80 target values, in two cases: targets
# half shifted by 2 (the fit meets its tolerance), and targets shifted by 0.15 (it does not within 60 iterations).
out <- commandArgs(TRUE)[1]
suppressPackageStartupMessages(library(mixtools))
num <- function(v) paste(sprintf('%.17g', v), collapse = ', ')
i <- 1:200; j <- 1:80
control <- 1.2 * sin(0.7 * i) + 0.3 * cos(1.9 * i)
cases <- list(separated = 0.9 * sin(1.3 * j) + 0.4 * cos(0.5 * j) + ifelse(j %% 2 == 1, 2, 0),
              near_null = 0.9 * sin(1.3 * j) + 0.4 * cos(0.5 * j) + 0.15)
fit <- function(target, maxit, lambda = NULL) { x <- c(target, control); set.seed(1)
  text <- capture.output(m <- normalmixEM(x = x, lambda = lambda, mu = c(mean(control), mean(target)), sigma = c(sd(control), sd(target)), k = 2,
    mean.constr = c(mean(control), NA), sd.constr = c(sd(control), NA), verb = FALSE, maxit = maxit, maxrestarts = 100))
  stopifnot(m$restarts == 0)
  list(lambda = m$lambda[2], mu = m$mu[2], sigma = m$sigma[2], loglik = m$loglik, iterations = length(m$all.loglik) - 1L,
       first = m$all.loglik[1:3], converged = !any(grepl('NOT CONVERGENT', text))) }
set.seed(1); u <- runif(2)
lines <- c('// The two-component fit of Seurat\'s RunMixscape on constructed projections, as mixtools::normalmixEM returns it',
           '// after set.seed(1) with no mixing proportions given. Written by',
           '// validation/mixscape_compat/export_mixtools_reference.R, which states the formulas of the values.',
           paste0('// mixtools ', packageVersion('mixtools'), ', ', R.version.string),
           '#pragma once', '', 'namespace mixscape_em_fixture {',
           sprintf('const double start_weight_perturbed = %s;  // u2 / (u1 + u2) of runif(2) after set.seed(1)', num(u[2] / sum(u))),
           'struct Fit {', '  const char* data;', '  int max_iterations;', '  bool converged;', '  int iterations;',
           '  double weight, mu, sd, loglik;  // of the perturbed component; the log-likelihood of the fit returned',
           '  double first_logliks[3];', '};', 'const Fit fits[] = {')
for (name in names(cases)) for (maxit in c(60L, 5000L)) {
  f <- fit(cases[[name]], maxit); g <- fit(cases[[name]], maxit, lambda = u / sum(u))
  stopifnot(identical(f, g))   # the start in effect is runif(2) / sum(runif(2)) after set.seed(1)
  lines <- c(lines, sprintf('    {"%s", %d, %s, %d, %s, %s, %s, %s, {%s}},', name, maxit, tolower(f$converged), f$iterations, num(f$lambda), num(f$mu), num(f$sigma),
                            num(f$loglik), num(f$first)))
}
lines <- c(lines, '};', '}  // namespace mixscape_em_fixture')
writeLines(lines, out)
