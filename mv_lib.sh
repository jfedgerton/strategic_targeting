## mv_lib.sh -- the multiverse grid, shared by run_multiverse.sh (Mac) and roar/mv_tasks.sh (Roar) so both run exactly the same cells
## (PI 2026-12-24). Needs O (output folder) and MV (multiverse folder) set by the caller; NAMED and the config lists are defined here.
## lead1n configuration = "tie|weight|drop|controls|gaps|rivalry|targets":
##   tie      co-starter tie rule (R/lib/s2_cell.R s1_tie_rule; rand:<seed>)    weight   co-starter weight 1n | unit
##   drop     dispute to drop, or none                                           controls full | none (stage-1 dyadic controls)
##   gaps     raw | capped (1st / 99th percentile cap)                           rivalry  1 (main: strategic rivalry control) | 0
##   targets  all (main: one decision per first-year target, 1/k) | lowest (lowest-ccode target only; the lead1n_tl dump)
## staying-out configuration = "tier|tie|weight|drop|controls|rate|gaps|rivalry|targets" (rate = no-war sampling rate; weight seq = leadseq frame)
NAMED="${MAIN_SPEC};Graw_hyper_book|igo+def+off+dca+pta|pr"
wtag() { [ "$1" -gt 0 ] && echo "_w${1}d" || echo ""; }
base_dump() { echo $O/dumps/long_init_bon$(wtag $1)_relyear_$2.rds; }
model_dump() { local M=$1 W=$2 SM=$3; case $M in A) base_dump $W $SM;; C) echo $MV/dumps/pool$(wtag $W)_$SM.rds;; A_dispwt) echo $MV/dumps/dispwt$(wtag $W)_$SM.rds;; A_dropcoal) echo $MV/dumps/dropcoal6$(wtag $W)_$SM.rds;; C_dispwt) echo $MV/dumps/dispwt_pool$(wtag $W)_$SM.rds;; C_dropcoal) echo $MV/dumps/dropcoal6_pool$(wtag $W)_$SM.rds;; B) echo $MV/dumps/count$(wtag $W)_$SM.rds;; B_dispwt) echo $MV/dumps/dispwt_count$(wtag $W)_$SM.rds;; B_dropcoal) echo $MV/dumps/dropcoal6_count$(wtag $W)_$SM.rds;; A_lead1) echo $MV/dumps/lead1$(wtag $W)_$SM.rds;; A_leadonly) echo $MV/dumps/leadonly$(wtag $W)_$SM.rds;; A_leadentry) echo $MV/dumps/leadentry$(wtag $W)_$SM.rds;; A_leadseq) echo $MV/dumps/leadseq$(wtag $W)_$SM.rds;; A_lead1n|A_lead1n_dec|A_lead1n_one) echo $MV/dumps/lead1n$(wtag $W)_$SM.rds;; A_lead1n_tl) echo $MV/dumps/lead1ntl$(wtag $W)_$SM.rds;; esac; }
LEAD1N_MAIN="each|1n|none|full|raw|1|all"
lead1n_cfgs() { case $1 in
    A_lead1n) echo "$LEAD1N_MAIN";;
    A_lead1n_dec) local c="" t_ w_; for t_ in each avg lowest strongest weakest central isolated $(for s_ in ${MV_TIE_SEEDS:-}; do printf "rand:%s " $s_; done); do
                    for w_ in 1n unit; do [ "$t_|$w_" = "each|1n" ] || c="$c $t_|$w_|none|full|raw|1|all"; done; done; echo $c;;
    ## one change from the main spec each: drop dispute 31; no dyadic controls; capped gaps; no rivalry control; lowest-ccode target only
    A_lead1n_one) echo "each|1n|31|full|raw|1|all each|1n|none|none|raw|1|all each|1n|none|full|capped|1|all each|1n|none|full|raw|0|all each|1n|none|full|raw|1|lowest";;
    *) echo none;; esac; }
lead1n_outm() { local M=$1 CF=$2 t_ w_ d_ c_ g_ v_ k_; [ "$CF" = none ] && { echo $M; return; }; IFS='|' read -r t_ w_ d_ c_ g_ v_ k_ <<< "$CF"
  case $M in A_lead1n_dec) echo ${M%_dec}_t-${t_/:/}_w-$w_;;
    A_lead1n_one) if [ "$d_" != none ]; then echo ${M%_one}_o-drop$d_; elif [ "$c_" != full ]; then echo ${M%_one}_o-ctrl$c_; elif [ "$g_" != raw ]; then echo ${M%_one}_o-gaps$g_
                  elif [ "$v_" != 1 ]; then echo ${M%_one}_o-norivalry; elif [ "$k_" != all ]; then echo ${M%_one}_o-tgt$k_; else echo "BAD_CONFIG"; fi;;
    *) echo $M;; esac; }
## sweep arguments of a configuration, and its dump (the lowest-target option uses the lead1n_tl dump)
lead1n_args() { local CF=$1 t_ w_ d_ c_ g_ v_ k_ A; [ "$CF" = none ] && { echo ""; return; }; IFS='|' read -r t_ w_ d_ c_ g_ v_ k_ <<< "$CF"
  case $t_ in rand:*) A="--tie=rand --tie_seed=${t_#rand:}";; *) A="--tie=$t_";; esac
  A="$A --costart_weight=$w_ --controls=$c_ --gaps=$g_ --rivalry=$v_"; [ "$d_" = none ] || A="$A --drop_disp=$d_"; echo "$A"; }
cfg_dump() { local M=$1 CF=$2 W=$3 SM=$4 k_; [ "$CF" = none ] && { model_dump $M $W $SM; return; }; k_=${CF##*|}; [ "$k_" = lowest ] && model_dump A_lead1n_tl $W $SM || model_dump $M $W $SM; }
## staying-out configurations
SO_MAIN="main|each|1n|none|full|0.25|raw|1|all"   # co-starter weights 1/n: settled (config/settled.R, docs/SETTLED_DECISIONS.md; PI Dec 23, restated Dec 28)
so_named() { local c="" t_ w_; for t_ in each lowest strongest weakest central isolated $(for s_ in ${MV_TIE_SEEDS:-}; do printf "rand:%s " $s_; done); do
    for w_ in 1n unit; do [ "$t_|$w_" = "each|1n" ] || c="$c decision|$t_|$w_|none|full|0.25|raw|1|all"; done; done
  c="$c decision|each|seq|none|full|0.25|raw|1|all"   # sequential entry weight (A_leadseq frame)
  c="$c one-at-a-time|each|unit|31|full|0.25|raw|1|all one-at-a-time|each|unit|none|none|0.25|raw|1|all one-at-a-time|each|unit|none|full|0.1|raw|1|all one-at-a-time|each|unit|none|full|0.5|raw|1|all"
  c="$c one-at-a-time|each|unit|none|full|0.25|capped|1|all one-at-a-time|each|unit|none|full|0.25|raw|0|all one-at-a-time|each|unit|none|full|0.25|raw|1|lowest"; echo $c; }
so_cn() { local tier t_ w_ d_ c_ r_ g_ v_ k_; IFS='|' read -r tier t_ w_ d_ c_ r_ g_ v_ k_ <<< "$1"; echo "t-${t_/:/}_w-${w_}_d-${d_}_c-${c_}_r${r_}_g-${g_}_v-${v_}_k-${k_}"; }
so_args() { local tier t_ w_ d_ c_ r_ g_ v_ k_ A; IFS='|' read -r tier t_ w_ d_ c_ r_ g_ v_ k_ <<< "$1"
  A="--tie=${t_%%:*} --costart_weight=${w_/seq/1n} --controls=$c_ --none_rate=$r_ --gaps=$g_ --rivalry=$v_ --seed=123"
  [[ $t_ == rand:* ]] && A="$A --tie_seed=${t_#rand:}"; [ "$d_" = none ] || A="$A --drop_disp=$d_"; echo "$A"; }
so_dump() { local tier t_ w_ d_ c_ r_ g_ v_ k_; IFS='|' read -r tier t_ w_ d_ c_ r_ g_ v_ k_ <<< "$1"
  if [ "$w_" = seq ]; then model_dump A_leadseq $2 $3; elif [ "$k_" = lowest ]; then model_dump A_lead1n_tl $2 $3; else model_dump A_lead1n $2 $3; fi; }
so_tier() { echo "${1%%|*}"; }
