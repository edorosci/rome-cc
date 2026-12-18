rome-cc/
├── README.md
├── dati_working.rds              monitoring stations: daily concentrations and covariates
├── brms_modsel_no2.R             covariate screening (brms)
├── fit_mcmc_no2.R                exposure model fit (spTReg::spTm, NO2)
├── loso_cv_spTm.R                leave-one-site-out cross-validation
├── kriging.R                     predictions on the 1 km grid
├── cc_fun.R                      conditional logistic regression, linear and spline models
└── cc_mi.R                       propagation of exposure uncertainty to the mortality estimates
