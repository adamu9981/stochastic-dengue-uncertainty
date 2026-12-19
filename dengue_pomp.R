## =====================================================================
##  Stochastic dengue model for Thailand: estimation with pomp
##  Section 4 of "From noisy data to robust decisions"
##
##  Parts:  0. set-up            3. global search (IF2)
##          1. pomp model        4. likelihood evaluation
##          2. smoke test        5. deterministic comparison
##
##  Run Part 2 first and check its output before running Parts 3-5.
## =====================================================================

## ---- 0. Set-up -------------------------------------------------------
## install.packages(c("pomp", "tidyverse", "foreach", "doParallel", "doRNG"))
library(pomp)
library(tidyverse)
library(foreach)
library(doParallel)
library(doRNG)

options(error = NULL)          # print errors instead of entering the debugger

n_cores <- max(1, parallel::detectCores() - 1)
registerDoParallel(n_cores)
registerDoRNG(2026)

## ---- 1. Data and pomp model -----------------------------------------
dat <- read_csv("thailand_monthly_dengue_2010_2025.csv",
                col_types = cols(month_start = col_date(), cases = col_double()))

origin <- as.Date("2010-01-01")
## time of each observation = end of its calendar month, in weeks since 1 Jan 2010
dat <- dat |>
  mutate(month_end = seq(as.Date("2010-02-01"), by = "month", length.out = n()),
         time = as.numeric(month_end - origin) / 7)

fit_dat <- dat |> filter(month_start <= as.Date("2023-12-01")) |>
  select(time, cases)                       # 168 months used for fitting

## COVID-period indicator; two specifications are compared
make_covar <- function(first_covid_year) {
  covariate_table(
    time  = c(0, dat$time),
    covid = c(0, as.numeric(format(dat$month_start, "%Y") %in%
                              as.character(first_covid_year:2022))),
    times = "time", order = "constant")
}
covar_A <- make_covar(2020)                 # r_C applies to 2020-2022
covar_B <- make_covar(2021)                 # r_C applies to 2021-2022

statenames <- c("s_n","s_h","e_h","i_ha","i_hs","h","r_1","r_2",
                "a_d","s_d","e_d","i_d","X","Cinc")

## fixed parameters (Table 4); names avoid clashes with C functions
fixed <- c(N_H = 71160187, mu_h = 0.0002512, gammaH = 1.1864, xi = 0.55,
           theta = 1.0938, psi = 1.4, sigma = 0.055, varphi = 1.638,
           chi = 0.62, rho = 0.0192, eta = 0.8, phiD = 2.87,
           bH = 0.375, bD = 0.375, tau = 21.12362, alpha = 0.56392,
           muA = 1.41218, muD = 0.21, epsD = 0.7, p_rep = 0.132)

## estimated parameters:
##   Khab  habitat parameter K          piD   durable-immunity fraction pi
##   amp, phase  seasonal amplitude and phase: a1 = amp cos(phase), b1 = amp sin(phase)
##   sigX, thX   diffusion coefficient and mean-reversion rate of X
##   rC    COVID reporting factor       kNB   negative-binomial dispersion
##   lam0  force of infection defining the initial state
est_names <- c("Khab","piD","amp","phase","sigX","thX","rC","kNB","lam0")

## --- initial state: human equilibrium under constant force of infection
##     lam0; vector at demographic equilibrium; infected vectors at
##     quasi-equilibrium; X from its stationary distribution
rinit <- Csnippet("
  double mu = mu_h;
  double p2 = gammaH + mu, p3 = theta + mu, p4 = psi + mu,
         p5 = varphi + mu, p7 = rho + mu;
  double qE = gammaH * (xi*theta/p3 + (1.0-xi)*psi/p4 *
                        (1.0 - sigma + sigma*varphi/p5));
  double lam = lam0;
  double sn = mu / (lam + mu);
  double e  = lam*sn / (p2 - chi*lam*rho*(1.0-piD)*qE / (p7*(chi*lam + mu)));
  double Q  = qE * e;
  s_n  = sn;
  e_h  = e;
  i_ha = xi*gammaH*e/p3;
  i_hs = (1.0-xi)*gammaH*e/p4;
  h    = sigma*psi*i_hs/p5;
  r_1  = (1.0-piD)*Q/p7;
  r_2  = piD*Q/mu;
  s_h  = rho*r_1/(chi*lam + mu);
  /* vector */
  double mut = muD, q = epsD + mut;
  double Rv  = alpha*tau/((alpha + muA)*mut);
  double ad0 = Khab*(alpha + muA)/muA*(Rv - 1.0);
  double m0  = alpha*ad0/mut;
  double lD  = phiD*bD*(eta*i_ha + i_hs);
  a_d = ad0;
  s_d = m0/(1.0 + lD/q + epsD*lD/(q*mut));
  e_d = lD*s_d/q;
  i_d = epsD*e_d/mut;
  X   = (sigX > 0) ? rnorm(0.0, sigX/sqrt(2.0*thX)) : 0.0;
  Cinc = 0.0;
")

## --- one step of length dt (weeks): semi-implicit, positivity-preserving
##     x_new = (x + inflow*dt) / (1 + outrate*dt); exact update for X
step <- Csnippet("
  double Ty = 365.25/7.0;
  double Z  = exp(X - sigX*sigX/(4.0*thX));
  double a1 = amp*cos(phase), b1 = amp*sin(phase);
  double phi = phiD*(1.0 + a1*cos(2.0*M_PI*t/Ty) + b1*sin(2.0*M_PI*t/Ty))*Z;
  double lH = phi*bH*i_d;
  double lD = phi*bD*(eta*i_ha + i_hs);
  double nd = s_d + e_d + i_d;
  double mu = mu_h;
  double p2 = gammaH + mu, p3 = theta + mu, p4 = psi + mu,
         p5 = varphi + mu, p7 = rho + mu;
  double mut = muD, q = epsD + mut;
  double Q  = theta*i_ha + (1.0-sigma)*psi*i_hs + varphi*h;

  Cinc += N_H*(1.0-xi)*gammaH*e_h*dt;      /* new clinically apparent infections */

  double sn  = (s_n + mu*dt)/(1.0 + (lH + mu)*dt);
  double sh  = (s_h + rho*r_1*dt)/(1.0 + (chi*lH + mu)*dt);
  double eh  = (e_h + lH*(s_n + chi*s_h)*dt)/(1.0 + p2*dt);
  double iha = (i_ha + xi*gammaH*e_h*dt)/(1.0 + p3*dt);
  double ihs = (i_hs + (1.0-xi)*gammaH*e_h*dt)/(1.0 + p4*dt);
  double hh  = (h + sigma*psi*i_hs*dt)/(1.0 + p5*dt);
  double r1  = (r_1 + (1.0-piD)*Q*dt)/(1.0 + p7*dt);
  double r2  = (r_2 + piD*Q*dt)/(1.0 + mu*dt);
  double ad  = (a_d + tau*nd*dt)/(1.0 + (alpha + muA*(1.0 + a_d/Khab))*dt);
  double sd  = (s_d + alpha*a_d*dt)/(1.0 + (lD + mut)*dt);
  double ed  = (e_d + lD*s_d*dt)/(1.0 + q*dt);
  double idd = (i_d + epsD*e_d*dt)/(1.0 + mut*dt);

  /* keep the human fractions summing to one */
  double tot = sn + sh + eh + iha + ihs + hh + r1 + r2;
  s_n = sn/tot; s_h = sh/tot; e_h = eh/tot; i_ha = iha/tot;
  i_hs = ihs/tot; h = hh/tot; r_1 = r1/tot; r_2 = r2/tot;
  a_d = ad; s_d = sd; e_d = ed; i_d = idd;

  /* exact Ornstein-Uhlenbeck update */
  if (sigX > 0) {
    double ex = exp(-thX*dt);
    X = X*ex + sigX*sqrt((1.0 - ex*ex)/(2.0*thX))*rnorm(0.0, 1.0);
  }
")

## --- deterministic skeleton (Z = exp(X) with X = 0 when sigX = 0)
skel <- Csnippet("
  double Ty = 365.25/7.0;
  double a1 = amp*cos(phase), b1 = amp*sin(phase);
  double phi = phiD*(1.0 + a1*cos(2.0*M_PI*t/Ty) + b1*sin(2.0*M_PI*t/Ty))*exp(X);
  double lH = phi*bH*i_d, lD = phi*bD*(eta*i_ha + i_hs);
  double nd = s_d + e_d + i_d;
  double mu = mu_h, p2 = gammaH + mu, p3 = theta + mu, p4 = psi + mu,
         p5 = varphi + mu, p7 = rho + mu, mut = muD, q = epsD + mut;
  double Q = theta*i_ha + (1.0-sigma)*psi*i_hs + varphi*h;
  Ds_n  = mu - lH*s_n - mu*s_n;
  Ds_h  = rho*r_1 - chi*lH*s_h - mu*s_h;
  De_h  = lH*(s_n + chi*s_h) - p2*e_h;
  Di_ha = xi*gammaH*e_h - p3*i_ha;
  Di_hs = (1.0-xi)*gammaH*e_h - p4*i_hs;
  Dh    = sigma*psi*i_hs - p5*h;
  Dr_1  = (1.0-piD)*Q - p7*r_1;
  Dr_2  = piD*Q - mu*r_2;
  Da_d  = tau*nd - muA*(1.0 + a_d/Khab)*a_d - alpha*a_d;
  Ds_d  = alpha*a_d - lD*s_d - mut*s_d;
  De_d  = lD*s_d - q*e_d;
  Di_d  = epsD*e_d - mut*i_d;
  DX    = -thX*X;
  DCinc = N_H*(1.0-xi)*gammaH*e_h;
")

## --- observation model: negative binomial with mean p_rep(m) * C_m
dmeas <- Csnippet("
  double rep = p_rep*((covid > 0.5) ? rC : 1.0);
  double m = rep*Cinc;
  if (m < 1e-6) m = 1e-6;
  lik = dnbinom_mu(nearbyint(cases), kNB, m, give_log);
")
rmeas <- Csnippet("
  double rep = p_rep*((covid > 0.5) ? rC : 1.0);
  double m = rep*Cinc;
  if (m < 1e-6) m = 1e-6;
  cases = rnbinom_mu(kNB, m);
")

make_pomp <- function(covar, cname) {
  pomp(fit_dat, times = "time", t0 = 0,
       cdir = getwd(), cfile = cname,      # compiled code kept in the working folder
       rinit = rinit,
       rprocess = euler(step, delta.t = 1/7),      # daily steps
       skeleton = vectorfield(skel),
       dmeasure = dmeas, rmeasure = rmeas,
       covar = covar,
       accumvars = "Cinc",
       statenames = statenames,
       paramnames = c(names(fixed), est_names),
       partrans = parameter_trans(
         log   = c("Khab", "sigX", "thX", "kNB", "lam0"),
         logit = c("piD", "amp", "rC")))
}
po_A <- make_pomp(covar_A, "dengue_model_A")
po_B <- make_pomp(covar_B, "dengue_model_B")

## starting values (from the prototype in Python)
start <- c(fixed, Khab = 0.0097, piD = 0.32, amp = 0.39, phase = -3.50,
           sigX = 0.008, thX = 0.02, rC = 0.22, kNB = 10, lam0 = 0.0014)

## ---- 2. Smoke test: run this first ------------------------------------
sims <- simulate(po_A, params = start, nsim = 5, format = "data.frame",
                 include.data = TRUE)
ggplot(sims, aes(time/52.18 + 2010, cases, group = .id,
                 colour = .id == "data")) +
  geom_line() + scale_colour_manual(values = c("grey60", "black"),
                                    labels = c("simulated", "data")) +
  labs(x = "Year", y = "Monthly cases", colour = NULL) + theme_bw()
ggsave("smoke_test_simulations.pdf", width = 8, height = 4)

pf <- pfilter(po_A, params = start, Np = 1000)
print(logLik(pf))                    # should be a finite number
print(min(eff_sample_size(pf)))      # minimum effective sample size

## ---- 3. Global search by iterated filtering (IF2) --------------------
## On Windows each parallel worker is a separate R session, so everything it
## needs is passed in as a function argument (fixed_pars, est).
run_global <- function(po, label, n_starts = 24, Np = 2000, Nmif = 100,
                       fixed_pars = fixed, est = est_names) {
  box <- rbind(Khab = c(0.006, 0.03), piD = c(0.2, 0.9),
               amp = c(0.2, 0.6), phase = c(-4.0, -3.0),
               sigX = c(0.005, 0.08), thX = c(0.005, 0.3),
               rC = c(0.2, 0.9), kNB = c(3, 50), lam0 = c(0.0005, 0.004))
  guesses <- as.data.frame(apply(box, 1, function(r) runif(n_starts, r[1], r[2])))
  foreach(i = seq_len(n_starts), .combine = rbind,
          .packages = "pomp") %dorng% {
    p0 <- c(fixed_pars, unlist(guesses[i, ]))
    mf <- mif2(po, params = p0, Np = Np, Nmif = Nmif,
               cooling.fraction.50 = 0.5,
               rw.sd = rw_sd(Khab = 0.02, piD = 0.02, amp = 0.02,
                             phase = 0.02, sigX = 0.02, thX = 0.02,
                             rC = 0.02, kNB = 0.02, lam0 = ivp(0.1)))
    ll <- replicate(10, logLik(pfilter(mf, Np = 5000)))
    ll <- logmeanexp(ll, se = TRUE)
    data.frame(spec = label, t(coef(mf)[est]),
               loglik = ll[1], loglik_se = ll[2])
  }
}
## Quick test (a few minutes): should print a two-row table
## test <- run_global(po_A, "test", n_starts = 2, Np = 200, Nmif = 5)
## print(test)

## Full search (one to a few hours)
t_start <- Sys.time()
results_A <- run_global(po_A, "COVID 2020-2022")
write_csv(results_A, "if2_results_A.csv")          # saved as soon as it finishes
results_B <- run_global(po_B, "COVID 2021-2022")
write_csv(results_B, "if2_results_B.csv")
results <- bind_rows(results_A, results_B) |> arrange(desc(loglik))
write_csv(results, "if2_global_results.csv")
print(Sys.time() - t_start)
print(results)

## ---- 4. Likelihood at the best estimate --------------------------------
## best <- results |> slice(1)
## p_best <- c(fixed, unlist(best[est_names]))
## po_best <- if (best$spec == "COVID 2020-2022") po_A else po_B
## ll_best <- logmeanexp(replicate(20, logLik(pfilter(po_best, params = p_best,
##                                                    Np = 10000))), se = TRUE)

## ---- 5. Deterministic comparison (sigma_X = 0) --------------------------
## Fit the skeleton by trajectory matching, with sigX = 0 and X = 0.
## p_det <- start; p_det["sigX"] <- 0
## ofun <- traj_objfun(po_A, est = c("Khab","piD","amp","phase","rC","kNB","lam0"),
##                     params = p_det)
## fit_det <- optim(coef(ofun, transform = TRUE), ofun, method = "Nelder-Mead",
##                  control = list(maxit = 5000))
## ll_det <- -fit_det$value
## Likelihood-ratio statistic for the noise (2 extra parameters, sigX and thX):
## LR <- 2 * (ll_best[1] - ll_det)
