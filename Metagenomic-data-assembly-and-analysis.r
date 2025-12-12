source ~/.bashrc_all
ls list > sample.list
klab_metaqc list -i 02clean_data -s sample.list -t F2
cat sample.list | awk '{print $1}' > 11
#cat sample.list | awk -F "/" '{print $1}' > 11
#sed -i 's/.clean//g' 11;
paste 11 sample_clean.list | awk -F "\t" '{print $1 "\t" $3}'  > sample_clean.list.s
mkdir 0.3_all_bins
nohup Bin_as_binning.sh -s sample_clean.list.s -o 0.3_all_bins/0.3.1_bin_results -t 25 &
nohup Bin_as_binning_vagina.sh -s sample_clean.list.s -o 0.3_all_bins/0.3.1_bin_results -t 40 &
cd 0.3_all_bins/0.3.1_bin_results/03_binning/10_final_bin
cat D*/*cm.s > all_final_50_5.cm.s
more all_final_50_5.cm.s | awk -F "\t" '$3>80 && $4<5' > all_80_5_bins_cm.s
mkdir ../0.4_all_80_5_bins
cat all_80_5_bins_cm.s | awk -F "\t" '{print $1}' > all_80_5_bins_cm_names
mkdir bins_80_5 
cat all_80_5_bins_cm_names | parallel -j 50 cp S*/*links/{}.fa ./bins_80_5
mv bins_80_5/ all_80_5_bins_cm.s ../0.4_all_80_5_bins/
mv 0.4_all_80_5_bins ../../../
source activate galah
readlink -f 0.4_all_80_5_bins/bins_80_5/* > all_bins_80_5.path
galah cluster --ani 95 --min-aligned-fraction 30 --output-cluster-definition all_bins_80_5.cls.tsv -t 32 --genome-fasta-list all_bins_80_5.path
less -S all_bins_80_5.cls.tsv | perl -a -F"\t" -lne '@F[0]=~/.*\/(.*?).fa/; $o1=$1; @F[1]=~/.*\/(.*?).fa/; $o2=$1; print "$o1\t$o2" ' | sort -k1 | perl -a -F"\t" -lne 'BEGIN{$n=""; $c=0}; if(@F[0] ne $n){ $c++; $n=@F[0]}; $o="SGB.".$c; print "$_\t$o" ' | csvtk join -t -T -H -f"2;1" - all_80_5_bins_cm.s | perl -a -F"\t" -lne '$score=@F[4]-5*@F[5]; print "$_\t$score" ' |  sort -t $'\t' -k1,1 -k9,9nr -k7,7nr | perl -a -F"\t" -lne 'BEGIN{$n="";}; if(@F[0] ne $n){$o="Rep_genome"; $n=@F[0]}else{$o="Member"}; print "$_\t$o" ' > all_bins_80_5.cls.rep
mkdir bins_80_5_links
ln -s /ddnstor/imau_sunzhihong/userdata/data_mat/mat_meta/Postbiotics_diar/0.4_all_80_5_bins/bins_80_5/* /ddnstor/imau_sunzhihong/userdata/data_mat/mat_meta/Postbiotics_diar/0.4_all_80_5_bins/bins_80_5_links
mkdir rep_genome
grep Rep all_bins_80_5.cls.rep | cut -f2,3 | perl -lane 'print "cp -d /ddnstor/imau_sunzhihong/userdata/data_mat/mat_meta/mouse_micro_recovery_20211223/0.4_all_80_5_bins.renamed/@F[0].fa rep_genome/@F[1].fa" ' | rush {} -j 5
grep Rep all_bins_80_5.cls.rep | cut -f2,3 | perl -lane 'print "cp -d /ddnstor/imau_sunzhihong/imau_zhaofy/10_mice_japen/0.4_all_80_5_bins/bins_80_5/@F[0].fa rep_genome/@F[1].fa" ' | rush {} -j 5
grep Rep all_bins_80_5.cls.rep | cut -f2,3 | perl -lane 'print "cp -d /ddnstor/imau_sunzhihong/imau_zhaofy/22_zhangsheng/1.0_huxi/0.3_all_bins/0.4_all_80_5_bins/bins_80_5_links/@F[0].fa rep_genome/@F[1].fa" ' | rush {} -j 5
mkdir ../0.5_all_SGBs
cd ..
mv rep_genome 0.5_all_SGBs 
cd rep_genome
mkdir ../../0.6_all_SGBs/all_SGBs_bins/
ls -d *fa | parallel -j 30 cp {} ../../0.6_all_SGBs/all_SGBs_bins/
mkdir 0.6_all_SGBs_abundance
Bin_abundance.sh -s final_sample.list.s -r /ddnstor/imau_sunzhihong/userdata/data_mat/meta_item/diarrhea/0.5_all_SGBs/rep_genome -o 0.6_all_SGBs_abundance -t 32
for i in `ls -d *coverm.abundance`; do less ${i} | cut -f 1,2 > ${i}_v1; done
csvtk join -t -T *v1 > all_sample_abundance
less -S all_sample_abundance | sed 's/.rep.sort Relative Abundance (%)//g' > all_sample_abundance_1
rm -rf all_sample_abundance; mv all_sample_abundance_1 all_sample_abundance
for i in `ls -d *coverm.abundance`; do less ${i} | cut -f 1,3 > ${i}_v2; done
csvtk join -t -T *v2 > all_sample_rpkm
less -S all_sample_rpkm | sed 's/.rep.sort RPKM//g' > all_sample_rpkm_1
rm -rf all_sample_rpkm 
mv all_sample_rpkm_1 all_sample_rpkm
mkdir 0.7_SGBs_fastani
cd 0.7_SGBs_fastani
mkdir -p 0.7.1_fastANI
cd ../0.5_all_SGBs/
ls -d *fa | parallel -j 50 gzip {}
ls -d *.gz | parallel echo /ddnstor/imau_sunzhihong/userdata/data_mat/meta_item/diarrhea/0.5_all_SGBs/rep_genome/{} '>>' ../../0.7_SGBs_fastani/0.7.1_fastANI/own_list
cp /ddnstor/imau_sunzhihong/imau_zhaofy/10_mice_japen/0.7_SGBs_fastani/0.7.1_fastANI/ref_list.tsv ./
Bin_get_gtdb_annotation.sh -l own_list -o new
fastANI --ql own_list --refList ref_list.tsv --visualize --matrix -o GTDB_query -t 136
get_besthits.sh GTDB_query > GTDB_best_query
