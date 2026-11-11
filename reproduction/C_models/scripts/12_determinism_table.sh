# usage: det.sh C_WORK ORIG_MODELS  -> TSV of per-run identity measures (run on IBEX)
C=$1; O=$2
echo -e "condition\tkey\tfilled_sha16\tfilled_same_as_shipped\tfilled_same_as_rebuild1\tpathways_same_as_rebuild1\treactions_rows\treactions_rows_diff_vs_shipped\treactions_rows_diff_vs_rebuild1"
for d in $C/rebuilt $C/repeat/rep1 $C/repeat/rep2 $C/repeat/rep3 $C/cause/t1_rep1 $C/cause/t1_rep2 $C/cause/noplaceholder $C/cause/pkgseq; do
  for k in 01_MR59-3 19_MR59-1 41_MR60-2 FLYE-MaxBin2-60-BF1.002 METAMDBG-MaxBin2-60-BF1.006; do
    [ -f $d/$k/$k-filled.xml ] || continue
    f=$(sha256sum $d/$k/$k-filled.xml | cut -c1-16); fo=$(sha256sum $O/$k/$k-filled.xml | cut -c1-16); fr=$(sha256sum $C/rebuilt/$k/$k-filled.xml | cut -c1-16)
    cmp -s $d/$k/$k-all-Pathways.tbl $C/rebuilt/$k/$k-all-Pathways.tbl && pw=1 || pw=0
    n=$(wc -l < $d/$k/$k-all-Reactions.tbl)
    dO=$(diff <(sort $d/$k/$k-all-Reactions.tbl) <(sort $O/$k/$k-all-Reactions.tbl) | grep -c '^[<>]')
    dR=$(diff <(sort $d/$k/$k-all-Reactions.tbl) <(sort $C/rebuilt/$k/$k-all-Reactions.tbl) | grep -c '^[<>]')
    echo -e "$(echo $d | sed "s#$C/##")\t$k\t$f\t$([ $f = $fo ] && echo 1 || echo 0)\t$([ $f = $fr ] && echo 1 || echo 0)\t$pw\t$n\t$dO\t$dR"
  done
done
