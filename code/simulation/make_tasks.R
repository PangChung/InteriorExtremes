## Write the list of simulation tasks whose output is missing, one command per line (run by nci-parallel or run_lines.sh).
##   Rscript code/simulation/make_tasks.R "exps=c('E1','E2')" block=5 "task='code/jobs/task_nl.sh'" "out.dir='results/sim_nl'" "log.dir='logs/sim_nl'"
## block: replicates per task; nrep: number of replicates (default: design.R); root: absolute path of the repository.
source("code/R/utils.R"); source("code/R/model.R"); source("code/simulation/design.R")
A = parse.args(list(exps = c("E1", "E2", "E3"), block = 5, file = "code/jobs/sim_tasks.txt", nrep = NA, out.dir = "results/sim_nl", log.dir = "logs/sim_nl", root = "",
                    task = "code/jobs/task_nl.sh"))
if(!nzchar(A$root)) A$root = normalizePath(".")
dir.create(A$log.dir, recursive = TRUE, showWarnings = FALSE); lines = character(0)
for(ex in A$exps){ g = design[[ex]]; reps = seq_len(if(is.na(A$nrep)) g$reps else A$nrep); ps = if(ex == "E3") g$p else NA; miss = 0
    for(p in ps) for(cs in g$cases){
        f = file.path(A$out.dir, ex, sprintf("%s%s_c%02d_r%03d.rds", ex, if(ex == "E3") paste0("_p", p) else "", cs, reps)); todo = reps[!file.exists(f)]; miss = miss + length(todo)
        bl = if(ex == "E1" && A$task != "code/jobs/task_nl_block.sh") 1 else A$block                      # the pairwise fits of E1 are slow
        for(ch in split(todo, ceiling(seq_along(todo)/bl))){ if(!length(ch)) next
            id = sprintf("%s%s_c%02d_r%03d-%03d", ex, if(ex == "E3") paste0("_p", p) else "", cs, min(ch), max(ch))
            lines = c(lines, sprintf("bash %s/%s %s %s %d %s %s/%s.log%s", A$root, A$task, A$root, ex, cs, paste(ch, collapse = ","), A$log.dir, id,
                                     if(ex == "E3") sprintf(" %g", p) else "")) } }
    logf("%s: %d missing replicates", ex, miss) }
## longest tasks first
lines = c(grep(" E1 ", lines, value = TRUE), grep(" E1 ", lines, value = TRUE, invert = TRUE))
writeLines(lines, A$file); logf("%d tasks written to %s", length(lines), A$file)
