# Run from the repository root: Rscript tests/R/test_boreal_run_metadata.R
# Load function definitions without running the mapBoreal command-line entry point.
library(testthat)
code_path <- 'lib/mapBoreal_simple.R'
args <- commandArgs(trailingOnly=TRUE)
if (length(args)) code_path <- args[1]
env <- new.env(parent=globalenv())
for (expr in parse(code_path)) {
  if (is.call(expr) && identical(expr[[1]], as.name('<-')) &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name('function')))
    eval(expr, envir=env)
}
set.seed(41)
df <- data.frame(RH_98=seq(1, 20, length.out=40))
df$AGBD <- (1 + .5*df$RH_98 + rnorm(40, sd=.2))^2
model <- lm(sqrt(AGBD) ~ RH_98, data=df)
folder <- if (length(args) > 1) args[2] else tempfile('run_metadata_')
dir.create(folder, recursive=TRUE, showWarnings=FALSE)
paths <- file.path(folder, paste0(c('DBT', 'ENT', 'WORLD'), '.rds'))
for (path in paths) saveRDS(model, path)
base <- env$read_biomass_base_models(paths[1], paths[2], paths[3])
bank <- env$prepare_biomass_coefficient_draws(base, 3, 27183)
outputs <- c(map=file.path(folder,'map.tif'),
             biomass_models=file.path(folder,'models.csv'),
             run_metadata=file.path(folder,'run_metadata.json'),
             training=file.path(folder,'labels.parquet'),
             model_stats=file.path(folder,'stats.csv'))
arguments <- list(predict_var='AGB', year='2024', coefficient_seed=27183L, n_iters=3L,
                  mask=TRUE, ntree=50L, offset=100, val_frac=.1,
                  pred_vars='Red slope', hls_path='hls.tif', sar_path=NULL,
                  dbt_model_url=paths[1], ent_model_url=paths[2], world_model_url=paths[3])
data <- list(train_data=data.frame(y=c(2019L,2024L,2024L), model_id=c('ENT','DBT','DBT')),
             val_data=data.frame(y=2024L, model_id='ENT'))
rng <- list(kind=as.list(RNGkind()), state=.Random.seed)
env$write_biomass_model_manifest(bank, outputs[['biomass_models']])
# Only package version lookup is mocked: a local test need not install the full
# DPS modeling environment (randomForest/arrow). JSON/model math remain real.
actual_package_version <- utils::packageVersion
mock_package_version <- function(pkg, ...) {
  if (pkg %in% c('randomForest','arrow')) return(package_version('0.0.0'))
  actual_package_version(pkg, ...)
}
write_metadata <- function(data) {
  testthat::with_mocked_bindings(
    env$write_run_metadata(arguments, 'Red', data, outputs, '0002910', '2024', rng, bank),
    packageVersion=mock_package_version, .package='utils')
}

test_that('metadata preserves model draws, sample counts and JSON types', {
  before <- .Random.seed
  write_metadata(data)
  meta <- jsonlite::read_json(outputs[['run_metadata']], simplifyVector=FALSE)
  expect_identical(.Random.seed, before)
  expect_identical(meta$predictors, list('Red'))
  expect_identical(meta$parameters$mask, TRUE)
  expect_null(meta$input_paths$sar_path)
  expect_equal(meta$parameters$offset, 100)
  expect_equal(meta$samples$training$count, 3)
  expect_equal(meta$samples$training$years[['2024']], 2)
  expect_equal(meta$samples$validation$count, 1)
  expect_match(meta$training_asset_scope, 'before')
  expect_equal(meta$outputs$map, 'map.tif')
  expect_equal(meta$tile_num, 2910)
  expect_equal(meta$year, 2024)
  for (role in c('DBT','ENT','WORLD')) {
    recorded <- meta$biomass_models[[role]]
    expect_equal(unlist(recorded$original_coefficients), coef(model), tolerance=1e-14)
    expect_equal(do.call(rbind,lapply(recorded$coefficient_draws, unlist)),
                 unname(bank$coefficients[[role]]), ignore_attr=TRUE, tolerance=1e-14)
    expect_equal(recorded$correction_factor,
                 mean(model$model[['sqrt(AGBD)']]^2)/mean(model$fitted.values^2))
    expect_equal(recorded$file_md5, base$sources$file_md5[base$sources$role==role])
  }
})
test_that('no validation split is represented accurately', {
  data$val_data <- NULL
  write_metadata(data)
  meta <- jsonlite::read_json(outputs[['run_metadata']])
  expect_equal(meta$samples$validation$count, 0)
  expect_length(meta$samples$validation$years, 0)
  expect_length(meta$samples$validation$model_roles, 0)
})
# Leave a real R-generated fixture for an optional Python cross-language check.
write_metadata(data)
