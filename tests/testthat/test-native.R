test_that("native backend assets are named by platform and checked by checksum", {
  expect_match(native_platform(), "^[a-z]+-[a-z0-9_]+$")
  expect_match(native_asset("cranelift"), paste0("^bcn-cranelift-", native_platform(), "\\", .Platform$dynlib.ext, "$"))
  f <- tempfile()
  writeBin(charToRaw("abc\n"), f)
  skip_if(is.null(native_sha256()))
  expect_true(native_hash_ok(f, "edeaaff3f1774ad2888673770c6d64097e391bc362d7d6fb34982ddf0efd18cb"))
  expect_false(native_hash_ok(f, "0"))
})

test_that("a missing native backend gives an informative error", {
  old <- Sys.getenv("R_USER_DATA_DIR", NA)
  Sys.setenv(R_USER_DATA_DIR = tempfile())
  on.exit(if (is.na(old)) Sys.unsetenv("R_USER_DATA_DIR") else Sys.setenv(R_USER_DATA_DIR = old), add = TRUE)
  expect_error(native_load("llvm"), "bayescomp_install_backend")
  expect_error(bayescomp_install_backend("cranelift"), "'dir' must name a directory")
  expect_error(bayescomp_remove_backend("cranelift"), "'dir' must name a directory")
  d <- tempfile()
  expect_error(bayescomp_install_backend("cranelift", dir = d, path = tempfile()), "does not exist")
  local_mocked_bindings(native_platform = function() "plan9-mips")
  if (is.null(native_sha256())) expect_error(bayescomp_install_backend("cranelift", dir = d), "R 4.5")
  else expect_error(bayescomp_install_backend("cranelift", dir = d), "no prebuilt cranelift backend for plan9-mips")
  # nothing is written when the installation fails
  expect_false(file.exists(d))
})

test_that("installed libraries are found in the directories searched", {
  old <- Sys.getenv("R_USER_DATA_DIR", NA)
  Sys.setenv(R_USER_DATA_DIR = tempfile())
  on.exit(if (is.na(old)) Sys.unsetenv("R_USER_DATA_DIR") else Sys.setenv(R_USER_DATA_DIR = old), add = TRUE)
  expect_true(is.na(native_file("llvm")))
  d <- tempfile()
  f <- native_file_in(d, "llvm")
  dir.create(dirname(f), recursive = TRUE)
  file.create(f)
  op <- options(bayescompR.backend_dir = d)
  on.exit(options(op), add = TRUE)
  expect_equal(native_file("llvm"), f)
  options(bayescompR.backend_dir = NULL)
  expect_true(is.na(native_file("llvm")))
  unlink(d, recursive = TRUE)
})

test_that("every release asset has a recorded checksum", {
  expect_true(all(grepl("^[0-9a-f]{64}$", native_assets)))
  expect_setequal(names(native_assets), c(
    paste0("bcn-cranelift-", c("darwin-aarch64", "darwin-x86_64", "linux-aarch64", "linux-x86_64"), ".so"),
    "bcn-cranelift-windows-x86_64.dll", "bcn-llvm-darwin-aarch64.so", "bcn-llvm-linux-x86_64.so"))
  local_mocked_bindings(native_download = function(url, dest, quiet = TRUE) { writeBin(charToRaw("tampered"), dest); TRUE },
                        native_asset = function(backend) "bcn-cranelift-linux-x86_64.so")
  skip_if(is.null(native_sha256()))
  old <- Sys.getenv("R_USER_DATA_DIR", NA)
  Sys.setenv(R_USER_DATA_DIR = tempfile())
  on.exit(if (is.na(old)) Sys.unsetenv("R_USER_DATA_DIR") else Sys.setenv(R_USER_DATA_DIR = old), add = TRUE)
  d <- tempfile()
  expect_error(bayescomp_install_backend("cranelift", dir = d), "checksum")
  expect_false(file.exists(native_file_in(d, "cranelift")))
})

test_that("installing removes the libraries of other releases and nothing else", {
  d <- tempfile()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  root <- native_root(d)
  for (v in c("v0.0.9", "v0.0.8", "notes", native_release)) dir.create(file.path(root, v), recursive = TRUE)
  file.create(file.path(root, "v0.0.9", "bcn-llvm.so"), file.path(root, "v0.0.8", "mine.txt"))
  native_prune(d)
  expect_setequal(list.files(root), c("v0.0.8", "notes", native_release))
  expect_false(bayescomp_remove_backend("llvm", dir = d))
  expect_setequal(list.files(root), c("v0.0.8", "notes"))
  unlink(file.path(root, c("v0.0.8", "notes")), recursive = TRUE)
  expect_false(bayescomp_remove_backend("llvm", dir = d))
  expect_false(dir.exists(root))
  expect_true(dir.exists(d))
})

test_that("a locally built native library matches the R backend", {
  lib <- Sys.getenv("BAYESCOMPR_NATIVE_LIB")
  skip_if(!nzchar(lib) || !file.exists(lib))
  old <- Sys.getenv("R_USER_DATA_DIR", NA)
  Sys.setenv(R_USER_DATA_DIR = tempfile())
  on.exit(if (is.na(old)) Sys.unsetenv("R_USER_DATA_DIR") else Sys.setenv(R_USER_DATA_DIR = old), add = TRUE)
  d <- tempfile()
  # removed before the user data directory is restored
  on.exit(bayescomp_remove_backend("cranelift", dir = d), add = TRUE, after = FALSE)
  bayescomp_install_backend("cranelift", dir = d, path = lib)
  expect_true("cranelift" %in% bayescomp_backends()$name)
  code <- "data { int N; vector[N] y; } parameters { real mu; real<lower=0> s; } model { y ~ normal(mu, s); }"
  d <- list(N = 5, y = c(0.1, 0.5, -0.3, 1.2, 0.8))
  m <- bayescomp_model(code, data = d, backend = "cranelift", allow_fallback = TRUE)
  r <- bayescomp_model(code, data = d)
  expect_equal(bayescomp_grad_log_prob(m, c(0.2, 0.1)), bayescomp_grad_log_prob(r, c(0.2, 0.1)), tolerance = 1e-10)
  expect_error(bayescomp_log_prob(bayescomp_model("parameters { real<lower=0> s; } model { target += normal_lpdf(1 | 0, -s); }",
                                                  backend = "cranelift", allow_fallback = TRUE), 0),
               class = "bayescomp_domain_error")
  # a bad file does not replace the working library
  bad <- tempfile(fileext = .Platform$dynlib.ext)
  writeLines("not a library", bad)
  expect_error(bayescomp_install_backend("cranelift", dir = d, path = bad), "not a loadable")
  expect_equal(list.files(dirname(native_file("cranelift"))), basename(native_file("cranelift")))
  expect_equal(bayescomp_log_prob(m, c(0.2, 0.1)), bayescomp_log_prob(r, c(0.2, 0.1)), tolerance = 1e-10)
  # forked chains compile their own copies
  skip_on_os("windows")
  fit <- bayescomp_sample(m, chains = 2, cores = 2, iter_warmup = 50, iter_sampling = 50, seed = 1, refresh = 0)
  expect_equal(dim(fit$draws)[2], 2L)
})

test_that("strings in the IR are valid JSON with control characters", {
  x <- json_str(c(paste0("a", intToUtf8(1), "b\tc\r"), "q\"\\"))
  expect_equal(x, c("\"a\\u0001b\\tc\\r\"", "\"q\\\"\\\\\""))
})
