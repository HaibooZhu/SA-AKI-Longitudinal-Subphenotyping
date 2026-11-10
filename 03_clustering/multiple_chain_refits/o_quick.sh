umask 077
export PATH="$(dirname "${SAKI_RSCRIPT:?set SAKI_RSCRIPT}"):$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T=${SAKI_EICU_UO_DIR:?set SAKI_EICU_UO_DIR}
SRC="$(cd "$(dirname "$0")" && pwd)/fa5d5ab11e34_run_cluster_chain.R"
C=$T/code/run_cluster_chain_quickprofiles.R
# Copy of the chain runner with two extra short profiles only (preliminary read, not reportable).
sed 's#extended=c(burn=80000L,keep=16000L,thin=50L,info=4000L))#extended=c(burn=80000L,keep=16000L,thin=50L,info=4000L),\n                 r1depth=c(burn=50L,keep=2000L,thin=50L,info=500L),\n                 quick=c(burn=4000L,keep=2000L,thin=50L,info=1000L))#' $SRC > $C
diff <(cat $SRC) <(cat $C)
P=$T/cluster/plans/eicu__r1_original_uo_na__K3.json
RS=${SAKI_RSCRIPT:?set SAKI_RSCRIPT to the Rscript of the mixAK environment}
cd $T
for prof in r1depth quick; do
  for c in 1 2 3 4 5 6 7 8; do
    j=eicu__r1_original_uo_na__K3__c${c}__${prof}__O01
    setsid nohup /usr/bin/time -v -o $T/logs/$j.resources.txt $RS --vanilla $C $T/cluster $P $c $prof > $T/logs/$j.log 2>&1 < /dev/null &
    echo "$j $!" >> $T/logs/launch_pids.txt
  done
done
sleep 15
echo "running chain processes (time+R):"; pgrep -f "eicu__r1_original_uo_na__K3.json" | wc -l
grep -l FAILED $T/logs/*__O01.log 2>/dev/null | wc -l
echo "== R1 reference label candidates"
find "${SAKI_CLUSTER_ROOT:?set SAKI_CLUSTER_ROOT}" -maxdepth 3 \( -iname "*r1_reference*" -o -iname "*r1*label*" \) 2>/dev/null | head -10
