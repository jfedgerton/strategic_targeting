## config/settled.R -- SETTLED main-specification decisions (PI). Read by every script that builds or labels a MAIN result; each one stops if
## its settings disagree. Changing a value here needs the PI's explicit approval in writing (record it in docs/SETTLED_DECISIONS.md).
## Robustness cells may use other values; they must never be labelled "main".
SETTLED <- list(
  costart_weight = "1n",   # PI Dec 23 2026 (restated Dec 28): each onset co-starter is its own stage-1 decision, weight 1/n -> every coalition = ONE unit
  target_weight  = "1k",
  nonpart_weight = "full",   # PI Dec 23, clarified Dec 28: non-participant (no-war) state-years at FULL weight -- sampled at none_rate, each weighted 1/none_rate   # PI Dec 24 2026: an initiator with k first-year targets has k decisions, weight 1/k each
  frame          = "lead1n",
  tie            = "each",
  window         = 1L,
  sample         = "fmid",
  spec           = "BOOKraw_ptadesta|igo+def+off+pta+dca|pr",
  rivalry        = 1L
)
## Data invariant of the main stage-1 frame: the war-decision weights of one dispute sum to at most 1 (each dispute, and so each coalition, is
## one unit). check_main_weights() is called on every main export.
check_main_weights <- function(w, disp, what = "main stage-1 frame") {
  s <- tapply(w, disp, sum)
  if (any(s > 1 + 1e-9)) stop(sprintf("SETTLED rule violated in %s: %d dispute(s) weigh more than 1 (max %.3f); co-starters must be weighted 1/n (config/settled.R)",
                                      what, sum(s > 1 + 1e-9), max(s)))
  invisible(TRUE)
}
