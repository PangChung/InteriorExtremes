## Helpers shared by the scripts. All scripts are run from the repository root.
## Command-line arguments are R assignments, e.g. Rscript code/simulation/run_task.R exp="'E2'" case=5 "reps=1:5"
parse.args <- function(defaults){ e = list2env(defaults); for(arg in commandArgs(TRUE)) eval(parse(text = arg), envir = e)
    mget(names(defaults), envir = e) }
logf <- function(...){ cat(sprintf(...), "\n", sep = ""); flush.console() }
src <- function() for(f in c("model", "simulate", "objectives", "optimise")) source(sprintf("code/R/%s.R", f))
fmt.par <- function(p, nm = names(p)) paste(sprintf("%s %.4g", nm, p), collapse = ", ")
## stop with exit status 3 after max.hours (the job script then resubmits); hours are counted from $JOB_START when it is set
make.timer <- function(max.hours){ T0 = as.numeric(Sys.getenv("JOB_START", NA)); if(is.na(T0)) T0 = as.numeric(Sys.time())
    el = function() (as.numeric(Sys.time()) - T0)/3600
    list(hours = el,
         up = function(where){ if(el() > max.hours){
             logf("max.hours = %g reached before %s: state saved; resubmit to resume", max.hours, where); quit(save = "no", status = 3) } }) }
## stop if a parallel::mclapply worker failed
mc.check <- function(r){ bad = vapply(r, function(z) is.null(z) || inherits(z, "try-error"), NA)
    if(any(bad)) stop("parallel worker failed: ", if(is.null(r[bad][[1]])) "no result (killed?)" else conditionMessage(attr(r[bad][[1]], "condition"))); r }
