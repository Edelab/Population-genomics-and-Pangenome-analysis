# Estimation of pN/pS and dN/dS ratio to detect selection patterns

1. First step is converting the vcf files into chromosome-level fasta:

```bash
vcf2fasta_haploid.py --vcf_file vcf_file.vcf
```

2. Then, we extract coding sequences. This run on one chromosome at a time

```bash
cutSeqGff.py chromosome1.fasta annotation.gff chromosome1 CDS_DIRECTORY
```

3. Then we clean alignment, assuming three files 1 2 3 containing the list of all samples in each cluster

```bash
ls CDS_DIRECTORY/*.fst >ali_to_clean
removeLastStopCodon -seq ali_to_clean -f fasta -code univ

for i in 1 2 3
do
  mkdir Cluster_$i Cluster_$i/CDS Cluster_$i/fourfold
  for fst in CDS_DIRECTORY/*fst.clean.fst
  do
    samtools faidx -r $i -o Cluster_$i/CDS/$(basename $fst) $fst
  done

  cd Cluster_$i
  ls CDS/ >file_to_clean
  cd CDS
  # As PNPS is a within population metric, we cleaned alignment within each cluster
  cleanAlignment -seq file_to_clean -f fasta -n 4
  cd ../..
```

4. Now we can collect generic metrics

```bash
for i in 1 2 3
do
  cd Cluster_$i
  seq_stat.sh CDS Cluster_$i fourfold
  cd ..
```

5. We can now calculate PnPs and merge results. Final output is the .cleanedresults file


```bash
for i in 1 2 3
do
  cd Cluster_$i
  ls CDS/*.fst.clean.fst.clean.fst > final_fasta_list
  python3 parse_PN_PS.py final_fasta_list Cluster_$i
  python3 parse_final_pnps_result.py Cluster_${i}.CDS.sumstats Cluster_$i.4fold.CDS.sumstats Cluster_${i}_PNPS Cluster_$i.completesumstat
  Rscript simplify_results.R Cluster_${i}_PNPS Cluster_$i.completesumstat Cluster_$i.cleanedresults
  cd ..
done
```

6. Then we estimate DNDS

```bash
echo -e "1\n2\n3" >group_list
ls Cluster_$i/CDS/*.fst.clean.fst.clean.fst | sed "@.*/@@" >seqlist_dnds
mkdir DNDS
python3 parse_DN_DS.py seqlist_dnds group_list
python3 parse_DNDS_results.py group_list DNDS
```



 
  


