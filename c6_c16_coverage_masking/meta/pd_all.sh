for sp in tb kleb ecoli saur pneu campy salm; do src=$(awk -v s=$sp '$1==s{print $3}' sources.tsv); url=${src%.cluster_list.tsv}.SNP_distances.parquet
 date -u +%FT%TZ > pd_$sp.retrieved; python3 -I ${CAST_REPO:?path to antunderwood/cast}/analysis/discordance/pd_pairs.py $url tg_$sp.tsv pd_$sp.tsv 4 > pd_$sp.log 2>&1; echo "$sp rc=$?" >> pd_all.done; done
