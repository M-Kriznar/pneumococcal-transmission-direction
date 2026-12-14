##################################
##################################


# bwa index KK0981.fasta
# gatk CreateSequenceDictionary -R KK0981.fasta
# samtools faidx KK0981.fasta

#cat dir_list.txt | parallel -j 10 --bar bash pacbio_analyze.sh {}

eval "$(conda shell.bash hook)"

#	go from raw bam files to fastq, vcf, consensus
#	stringent min-alt-fraction for consensus building 
#	-F 0.50

for d in ./*/ ; do 
	(cd "$d" && for i in *.bam; do
	#samtools bam2fq $i > $i.fastq
	#minimap2 -a -x map-pb ../KK0981.fasta $i.fastq | samtools sort -o $i.fastq.bam -
	#samtools index $i.fastq.bam
	freebayes -f ../KK0981.fasta $i.fastq.bam --min-alternate-fraction 0.5 --haplotype-length -1 | vcffilter -f "QUAL > 20" > $i.fastq.bam.maf50.vcf
	bgzip $i.fastq.bam.maf50.vcf
	tabix -p vcf $i.fastq.bam.maf50.vcf.gz
	bcftools norm -m - $i.fastq.bam.maf50.vcf.gz | bcftools view -v snps -Oz -o $i.fastq.bam.maf50.vcf.gz.snps.vcf
	bgzip $i.fastq.bam.maf50.vcf.gz.snps.vcf
	tabix -p vcf $i.fastq.bam.maf50.vcf.gz.snps.vcf.gz
	cat ../KK0981.fasta | bcftools consensus $i.fastq.bam.maf50.vcf.gz.snps.vcf.gz > $i.fastq.bam.maf50.vcf.gz.snps.vcf.gz.consensus.fasta
	done);
done