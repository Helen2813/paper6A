set -e
for t in blca lihc hnsc stad thca ucec lgg sarc cesc;do (
base=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/${t}_tcga_pan_can_atlas_2018
curl -fsSL --retry 2 --max-time 150 "$base/data_mrna_seq_v2_rsem.txt" -o $t.tmp && mv $t.tmp $t.tsv
) & done;wait
