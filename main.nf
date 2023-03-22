$HOSTNAME = ""
params.outdir = 'results'  

params.publishdict = [:]

def pathChecker(input, path, type){
	recursive = (type == "folder") ? "--recursive" : ""
	cmd = "mkdir -p out && mv ${input} out/. "
	if (!input || input.empty()){
		input = file(path).getName().toString()
		cmd = "mkdir -p out && cd out && ln -s ${path} ${input} && cd .."
		if (path.indexOf('s3:') > -1 || path.indexOf('S3:') >-1){
			cmd = "mkdir -p out && cd out && aws s3 cp ${recursive} ${path} ${workDir}/${input} && ln -s ${workDir}/${input} . && cd .."
		} else if (path.indexOf('/') == -1){
			cmd = ""
		}
}
	return [cmd,input]
}
if (!params.cmo_set){params.cmo_set = ""} 
if (!params.feature_reference){params.feature_reference = ""} 
if (!params.VDJ_reference){params.VDJ_reference = ""} 
if (!params.feature_ref){params.feature_ref = ""} 
if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.custom_additional_genome){params.custom_additional_genome = ""} 
if (!params.Metadata){params.Metadata = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)
ch_empty_file_4 = file("$baseDir/.emptyfiles/NO_FILE_4", hidden:true)
ch_empty_file_5 = file("$baseDir/.emptyfiles/NO_FILE_5", hidden:true)
ch_empty_file_6 = file("$baseDir/.emptyfiles/NO_FILE_6", hidden:true)
ch_empty_file_7 = file("$baseDir/.emptyfiles/NO_FILE_7", hidden:true)

g_10_cmo_set4_g_20 = params.cmo_set && file(params.cmo_set, type: 'any').exists() ? file(params.cmo_set, type: 'any') : ch_empty_file_4
g_11_feature_reference2_g_20 = params.feature_reference && file(params.feature_reference, type: 'any').exists() ? file(params.feature_reference, type: 'any') : ch_empty_file_2
g_12_VDJ_reference3_g_20 = params.VDJ_reference && file(params.VDJ_reference, type: 'any').exists() ? file(params.VDJ_reference, type: 'any') : ch_empty_file_3
g_17_feature_reference2_g_13 = params.feature_ref && file(params.feature_ref, type: 'any').exists() ? file(params.feature_ref, type: 'any') : ch_empty_file_1
if (params.reads){
Channel
	.fromFilePairs( params.reads , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 )
	.ifEmpty { error "Cannot find any reads matching: ${params.reads}" }
	.set{g_23_reads0_g_22}
 } else {  
	g_23_reads0_g_22 = Channel.empty()
 }

Channel.value(params.mate).set{g_24_mate1_g_22}
g_40_custom_fasta2_g50_58 = params.custom_additional_genome && file(params.custom_additional_genome, type: 'any').exists() ? file(params.custom_additional_genome, type: 'any') : ch_empty_file_1
g_43_inputFileTsv1_g51_0 = file(params.Metadata, type: 'any')

//* @style @array:{bcl_directory,mkfastq_sampleSheet} @multicolumn:{bcl_directory,mkfastq_sampleSheet}


process mkfastq_prep {


output:
 file "*"  into g_4_bcl00_g_0 mode flatten
 val bcl_directory  into g_4_bcl_directory16_g_20, g_4_bcl_directory13_g_13

when:
(params.run_mkfastq && (params.run_mkfastq == "yes")) || !params.run_mkfastq

script:
bcl_directory = params.mkfastq_prep.bcl_directory
mkfastq_sampleSheet = params.mkfastq_prep.mkfastq_sampleSheet
bcl_directory2 = bcl_directory.collect{ '"' + it + '"'}
mkfastq_sampleSheet2 = mkfastq_sampleSheet.collect{ '"' + it + '"'}
"""
#!/usr/bin/env python

import subprocess

def is_not_blank(s):
	return bool(s and not s.isspace())

bcl_directory = ${bcl_directory2}
mkfastq_sampleSheet = ${mkfastq_sampleSheet2}

for i in range(len(bcl_directory)):
	bcl = bcl_directory[i]
	sampleSheet = mkfastq_sampleSheet[i]
	# Remove last slash if exist
	bcl = bcl.rstrip('/')
	# Get name of the bcl directory
	bcl_name = bcl.rsplit('/', 1)[1]
    
	if is_not_blank(bcl_name) and bcl.startswith('s3:'):
		cmd = ["aws", "s3","cp",bcl+"/",bcl_name,"--recursive"]
		print(cmd)
		subprocess.run(cmd)
	else:
		cmd = ["ln", "-s",bcl,bcl_name]
		print(cmd)
		subprocess.run(cmd)
	
	if not is_not_blank(sampleSheet):
		sampleSheet = bcl+"/"+"SampleSheet.csv"
	
	if sampleSheet.startswith('s3:'):
		cmd = ["aws", "s3","cp",sampleSheet,bcl_name+"/SampleSheet.csv"]
		print(cmd)
		subprocess.run(cmd)
	else:
		cmd = ["ln", "-s",sampleSheet,bcl_name+"/SampleSheet.csv"]
		print(cmd)
		subprocess.run(cmd)
	

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 50
    $TIME = 1000
}
//* platform
//* platform
//* autofill

process mkfastq {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${bcl_files}_fastq$/) "mkfastq/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${bcl_files}_reports$/) "mkfastq/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${bcl_files}_laneBarcode.html$/) "mkfastq_report/$filename"}
input:
 file bcl_files from g_4_bcl00_g_0

output:
 file "${bcl_files}_fastq"  into g_0_reads00_g_33, g_0_reads00_g_20, g_0_reads00_g_13
 file "${bcl_files}_reports"  into g_0_outputDir11
 file "${bcl_files}_laneBarcode.html" optional true  into g_0_outputHTML22

when:
(params.run_mkfastq && (params.run_mkfastq == "yes")) || !params.run_mkfastq

script:
cellranger_mkfastq_parameters = params.mkfastq.cellranger_mkfastq_parameters
"""	
cellranger mkfastq --id=mkfastq --run=${bcl_files} --csv=${bcl_files}/SampleSheet.csv --output-dir=fastq --rc-i2-override=true ${cellranger_mkfastq_parameters}
mv fastq ${bcl_files}_fastq
mkdir ${bcl_files}_reports 

mv ${bcl_files}_fastq/Reports ${bcl_files}_reports/.
mv ${bcl_files}_fastq/Stats ${bcl_files}_reports/.
cp ${bcl_files}_reports/Reports/html/*/all/all/all/laneBarcode.html ${bcl_files}_laneBarcode.html
"""

}


process cellranger_fastq_prep {

input:
 set val(name), file(reads) from g_23_reads0_g_22
 val mate from g_24_mate1_g_22

output:
 file "reads/*"  into g_22_reads00_g_25

script:
bcl_directory = ["/reads"]
sample = name
nameAll = reads.toString()
nameArray = nameAll.split(' ')
if (mate == "pair"){
    read1 = nameArray[0]
    read2 = nameArray[1]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
        read1 = read1 + ".gz"
        read2 = read2 + ".gz"
        runGzip = "ls * | xargs -i echo gzip -f {} | sh"
    }
    mvReads = "mv " +read1 +" reads/"+ name + "_S1_L001_R1_001.fastq.gz && mv " +read2 +" reads/"+ name + "_S1_L001_R2_001.fastq.gz"  
} else {
    read1 = nameArray[0]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
        read1 = read1 + ".gz"
        runGzip = "ls * | xargs -i echo gzip -f {} | sh"
    }
    mvReads = "mv " +read1 +" reads/"+ name + "_S1_L001_R1_001.fastq.gz"
}

"""
$runGzip
mkdir reads
$mvReads



"""
}


process cellranger_fastq_collect {

input:
 file reads from g_22_reads00_g_25.collect()

output:
 val bcl_directory  into g_25_bcl_directory07_g_20, g_25_bcl_directory05_g_13
 file "reads_fastq"  into g_25_reads18_g_20, g_25_reads16_g_13

script:
bcl_directory = ["/reads"]
"""	
mkdir reads_fastq
mv $reads reads_fastq/.
"""
}

//libraries
sample = params.cellranger_count_prep.sample
lane_of_library = params.cellranger_count_prep.lane_of_library
library_types = params.cellranger_count_prep.library_types
//gene-expression
cellranger_count_expect_cells = params.cellranger_count_prep.cellranger_count_expect_cells
cellranger_count_r1_length = params.cellranger_count_prep.cellranger_count_r1_length
cellranger_count_chemistry = params.cellranger_count_prep.cellranger_count_chemistry
cellranger_count_parameters = params.cellranger_count_prep.cellranger_count_parameters

sample2 = sample.collect{ '"' + it + '"'}
lane_of_library2 = lane_of_library.collect{ '"' + it + '"'}
library_types2 = library_types.collect{ '"' + it + '"'}
//* @style @spreadsheet:{sample,lane_of_library,library_types}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 100
}
//* platform
//* platform
//* autofill

process cellranger_count_prep {


output:
 file "*.csv"  into g_27_csvFile04_g_13

when:
(params.run_cellranger_count && (params.run_cellranger_count == "yes")) || !params.run_cellranger_count

script:

"""
#!/usr/bin/env python

import subprocess
import csv  

def is_not_blank(s):
	return bool(s and not s.isspace() and s != "null" and not s.startswith('NO_FILE'))

# Group config files by using lanes:
all_lanes = ${lane_of_library2}
unique_lanes = list(set(all_lanes))
print(unique_lanes)
# remove "" from list if it has "any" in it
if '' in unique_lanes :
	unique_lanes.remove('')
	if 'any' not in unique_lanes :
		unique_lanes.append("any")

# if unique_lanes has "any" and it has more than 1 lanes then remove "any"
# other lanes will use "any"
if (len(unique_lanes) > 1) and ('any' in unique_lanes):
	unique_lanes.remove('any')
	
print(unique_lanes)

for l in range(len(unique_lanes)):
	f = open('config_'+unique_lanes[l]+'.csv', "w")


"""


}

//libraries
fastq_id = params.cellranger_multi_prep.fastq_id
lanes_10x = params.cellranger_multi_prep.lanes_10x
physical_library_id = params.cellranger_multi_prep.physical_library_id
feature_types = params.cellranger_multi_prep.feature_types
//gene-expression
expect_cells = params.cellranger_multi_prep.expect_cells
cellranger_multi_chemistry = params.cellranger_multi_prep.cellranger_multi_chemistry
r1_length = params.cellranger_multi_prep.r1_length
include_introns = params.cellranger_multi_prep.include_introns
//* params.cmo_set =  ""  //* @input @single_file @optional @description:"Optional. CMO set CSV file, declaring CMO constructs and associated barcodes."
//feature
//* params.feature_reference =  ""  //* @input  @optional @single_file @description:"Feature reference CSV file, declaring Feature Barcode constructs and associated barcodes. Required for Feature Barcode libraries, otherwise optional."
r1_length_feature = params.cellranger_multi_prep.r1_length_feature
//vdj
//* params.VDJ_reference =  ""  //* @input  @optional @single_file @description:"VDJ reference CSV file."
r1_length_vdj = params.cellranger_multi_prep.r1_length_vdj
//samples
sample_id = params.cellranger_multi_prep.sample_id
cmo_ids = params.cellranger_multi_prep.cmo_ids
lane_of_sample_10x = params.cellranger_multi_prep.lane_of_sample_10x
description = params.cellranger_multi_prep.description

fastq_id2 = fastq_id.collect{ '"' + it + '"'}
lanes_10x2 = lanes_10x.collect{ '"' + it + '"'}
physical_library_id2 = physical_library_id.collect{ '"' + it + '"'}
feature_types2 = feature_types.collect{ '"' + it + '"'}
sample_id2 = sample_id.collect{ '"' + it + '"'}
cmo_ids2 = cmo_ids.collect{ '"' + it + '"'}
lane_of_sample2 = []
if (lane_of_sample_10x instanceof List) {
	lane_of_sample2 = lane_of_sample_10x.collect{ '"' + it + '"'}	
} 
description2 = description.collect{ '"' + it + '"'}

//* @style @spreadsheet:{fastq_id,lanes_10x,physical_library_id,feature_types},{sample_id,cmo_ids,lane_of_sample_10x,description} 

process cellranger_multi_prep {


output:
 file "*.csv"  into g_5_csvFile05_g_20

when:
(params.run_cellranger_multi && (params.run_cellranger_multi == "yes")) || !params.run_cellranger_multi

script:

"""
#!/usr/bin/env python

import subprocess,sys
import csv,os  

def is_not_blank(s):
	return bool(s and not s.isspace() and s != "null" and not s.startswith('NO_FILE'))

lanes = ${lanes_10x2}
lane_of_samples = ${lane_of_sample2}

# Group config files by using lanes:  lanes + lane_of_samples
all_lanes = lanes + lane_of_samples
unique_lanes = list(set(all_lanes))
print(unique_lanes)
# remove "" from list if it has "any" in it
if '' in unique_lanes :
	unique_lanes.remove('')
	if 'any' not in unique_lanes :
		unique_lanes.append("any")

# if unique_lanes has "any" and it has more than 1 lanes then remove "any"
# other lanes will use "any"
if (len(unique_lanes) > 1) and ('any' in unique_lanes):
	unique_lanes.remove('any')
	
print(unique_lanes)

for l in range(len(unique_lanes)):
	f = open('config_'+unique_lanes[l]+'.csv', "w")
	

"""


}


if (!((params.run_FastQC && (params.run_FastQC == "yes")))){
g_0_reads00_g_33.set{g_33_reads00_g_34}
g_33_mate10_g_35 = Channel.empty()
} else {

process flatten_cellranger_reads {

input:
 file reads from g_0_reads00_g_33.collect()

output:
 file "allreads/*/*_{R1,R2}_001.fastq.gz"  into g_33_reads00_g_34
 val "single"  into g_33_mate10_g_35

when:
(params.run_FastQC && (params.run_FastQC == "yes"))

script:
"""
# rename Undetermined fastq's to prevent name clash in multiqc 
for r in */Undetermined*L00*_R*; do
    rname=\$(basename \$r)
    dirname=\${r%/*}
    prefix=\${r%_fastq/*}
    mv \$r \$dirname/\${prefix}_\${rname}
done

mkdir allreads
mv ${reads} allreads/.
"""

}
}



process file_to_set_conversion_for_reads {

input:
 file reads from g_33_reads00_g_34.flatten()

output:
 set val(name),file(reads)  into g_34_reads01_g_35

script:
name = reads.baseName
"""
echo "done"	
"""
}



if (!((params.run_FastQC && (params.run_FastQC == "yes")))){
g_34_reads01_g_35.set{g_35_reads11}
g_35_FastQCout04_g_52 = Channel.empty()
} else {

process FastQC_after_mkfastq {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.(html|zip)$/) "fastqc/$filename"}
input:
 val mate from g_33_mate10_g_35
 set val(name), file(reads) from g_34_reads01_g_35

output:
 file '*.{html,zip}'  into g_35_FastQCout04_g_52
 set val(name), file("reads/*")  into g_35_reads11

when:
(params.run_FastQC && (params.run_FastQC == "yes"))

script:
"""
fastqc ${reads} 
mkdir reads
mv ${reads} reads/.
"""
}
}


//* autofill
//* platform
//* platform
//* autofill

process MultiQC {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /multiqc_report.html$/) "multiqc/$filename"}
input:
 file "fastqc/*" from g_35_FastQCout04_g_52.flatten().toList()

output:
 file "multiqc_report.html" optional true  into g_52_outputHTML00

errorStrategy 'ignore'

script:
multiqc_parameters = params.MultiQC.multiqc_parameters
"""
multiqc ${multiqc_parameters} -e general_stats -d -dd 2 .
"""

}

//* params.gtf =  ""  //* @input
//* params.genome =  ""  //* @input
//* params.commondb =  ""  //* @input
//* params.genome_source =  ""  //* @input
//* params.gtf_source =  ""  //* @input
//* params.commondb_source =  ""  //* @input @optional

def downFile(path, task){
    if (path.take(1).indexOf("/") == 0){
      target=path
      if (task.executor == "awsbatch") {
      	a=file(path)
    	fname = a.getName().toString()
    	target = "${workDir}/${fname}"
    	if (!file(target).exists()){
    		a.copyTo(workDir)
    	}
      }
    } else {
      a=file(path)
      fname = a.getName().toString()
      target = "${workDir}/${fname}"
      if (!file(target).exists()){
    		a.copyTo(workDir)
      } 
    }
    return target
}

def getLastName (str){
	if (str.indexOf("/") > -1){
		return  str.substring(str.lastIndexOf('/')+1,str.length())
	} 
	return ""
}

process Check_and_Build_Module_Check_Genome_GTF {


output:
 file "${genomeName}"  into g50_21_genome00_g50_58
 file "${gtfName}"  into g50_21_gtfFile10_g50_57

when:
params.run_Download_Genomic_Sources == "yes"

script:
gtf_dir = ""
genome_dir = ""
if (params.gtf.indexOf('/') > -1){
	gtf_dir  = params.gtf.substring(0, params.gtf.lastIndexOf('/')) 
}
if (params.genome.indexOf('/') > -1){
	genome_dir  = params.genome.substring(0, params.genome.lastIndexOf('/')) 
}

downGenomePath = ""
downGtfPath = ""
downPathPrefix = (task.executor == "awsbatch") ? 's3:/' : ''
genomeSource = params.genome
gtfSource = params.gtf
genomeSource = !file("${params.genome}").exists() ? params.genome_source : params.genome
downGenomePath = (!file("${params.genome}").exists() || task.executor == "awsbatch" ) ? downPathPrefix + downFile(genomeSource, task) : ""
genomeName = getLastName(genomeSource)
gtfSource = !file("${params.gtf}").exists() ? params.gtf_source : params.gtf
downGtfPath= (!file("${params.gtf}").exists() || task.executor == "awsbatch" ) ? downPathPrefix + downFile(gtfSource, task) : ""
gtfName = getLastName(gtfSource)

"""
if [ ! -e "${params.genome}" ] ; then
    echo "${params.genome} not found"
    
    if [ "${task.executor}" != "awsbatch" ] ; then
    	if [  "${genome_dir}" != "" ] ; then
    		mkdir -p ${genome_dir}
    		cp -n $downGenomePath ${params.genome}
    		ln -s ${params.genome} ${genomeName}
    	else 
    		ln -s $downGenomePath ${genomeName}
    	fi
    else
    	aws s3 cp $downGenomePath ${genomeName}
    fi
else 
	ln -s ${params.genome} ${genomeName}
fi

if [ ! -e "${params.gtf}" ] ; then
    echo "${params.gtf} not found"
    
    if [ "${task.executor}" != "awsbatch" ] ; then
    	if [  "${gtf_dir}" != "" ] ; then
    		mkdir -p ${gtf_dir}
    		cp -n $downGtfPath ${params.gtf}
    		ln -s ${params.gtf} ${gtfName}
    	else 
    		ln -s $downGtfPath ${gtfName}
    	fi
    else
    	aws s3 cp $downGtfPath ${gtfName}
    fi
else 
	ln -s ${params.gtf} ${gtfName}
fi

"""




}


if (!(params.replace_geneID_with_geneName == "yes")){
g50_21_gtfFile10_g50_57.set{g50_57_gtfFile01_g50_58}
} else {

process Check_and_Build_Module_convert_gtf_attributes {

input:
 file gtf from g50_21_gtfFile10_g50_57

output:
 file "out/${gtf}"  into g50_57_gtfFile01_g50_58

when:
params.replace_geneID_with_geneName == "yes"

shell:
'''
#!/usr/bin/env perl 

## Replace gene_id column with gene_name column in the gtf file
## Also check if any transcript_id defined in multiple chromosomes.
system("mkdir out");

open(OUT1, ">out/!{gtf}");
open(OUT2, ">notvalid_!{gtf}");
my %transcipt;
my $file = "!{gtf}";
open IN, $file;
while( my $line = <IN>)  {
    chomp;
    @a=split("\\t",$line);
    @attr=split(";",$a[8]);
    my %h;
    for my $elem (@attr) {
        ($first, $rest) = split ' ', $elem, 2;
        $h{$first} = $rest.";";
    }
    my $geneId = "";
    my $transcript_id = "";
    if (exists $h{"gene_name"}){
        $geneId = $h{"gene_name"};
    } elsif (exists $h{"gene_id"}){
        $geneId = $h{"gene_id"};
    }
    if (exists $h{"transcript_id"}){
        $transcript_id = $h{"transcript_id"};
    } elsif (exists $h{"transcript_name"}){
        $transcript_id = $h{"transcript_name"};
    } elsif (exists $h{"gene_id"}){
        $transcript_id = $h{"gene_id"};
    }
    if ($geneId ne "" && $transcript_id ne ""){
        ## check if any transcript_id defined in multiple chromosomes.
        if (exists $transcipt{$transcript_id}){
             if ($transcipt{$transcript_id} ne $a[0]){
               print OUT2 "$transcript_id: $transcipt{$transcript_id} vs $a[0]\\n";
                next;
                }
        } else {
             $transcipt{$transcript_id} = $a[0];
        }
        $a[8]=join(" ",("gene_id",$geneId,"transcript_id",$transcript_id));
        print OUT1 join("\\t",@a), "\\n";
    }  else {
        print OUT2 "$line";
    }
}
close OUT1;
close OUT2;
close IN;
'''
}
}




if (!(params.add_sequences_to_reference == "yes")){
g50_21_genome00_g50_58.into{g50_58_genome00_g50_52; g50_58_genome01_g50_54}
g50_57_gtfFile01_g50_58.into{g50_58_gtfFile10_g50_53; g50_58_gtfFile10_g50_54}
} else {

process Check_and_Build_Module_Add_custom_seq_to_genome_gtf {

input:
 file genome from g50_21_genome00_g50_58
 file gtf from g50_57_gtfFile01_g50_58
 file custom_fasta from g_40_custom_fasta2_g50_58

output:
 file "${genomeName}_custom.fa"  into g50_58_genome00_g50_52, g50_58_genome01_g50_54
 file "${gtfName}_custom_sorted.gtf"  into g50_58_gtfFile10_g50_53, g50_58_gtfFile10_g50_54

when:
params.add_sequences_to_reference == "yes"

script:
genomeName = genome.baseName
gtfName = gtf.baseName
is_custom_genome_exists = custom_fasta.name.startsWith('NO_FILE') ? "False" : "True" 

"""
#!/usr/bin/env python 
import requests
import os
import pandas as pd
import re
import urllib
from Bio import SeqIO

def add_to_fasta(seq, sqid, out_name):
	new_line = '>' + sqid + '\\n' + seq + '\\n'
	with open(out_name + '.fa', 'a') as f:
		f.write(new_line)

def createCustomGtfFromFasta(fastaFile, outCustomGtfFile):

    fasta_sequences = SeqIO.parse(open(fastaFile),'fasta')
    with open(outCustomGtfFile, "w") as out_file:
        for fasta in fasta_sequences:
            name, sequence = fasta.id, str(fasta.seq)
            last = len(sequence)
            line1 = "{gene}\\tKNOWN\\tgene\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; gene_status \\"KNOWN\\"; level 1;".format(gene=name, first="1", last=last)
            line2 = "{gene}\\tKNOWN\\ttranscript\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; transcript_id \\"{gene}_trans\\"; transcript_version \\"1\\"; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; transcript_source \\"KNOWN\\"; gene_status \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; transcript_type \\"protein_coding\\"; transcript_status \\"KNOWN\\"; transcript_name \\"{gene}_1\\"; level 1; tag \\"basic\\"; transcript_biotype \\"protein_coding\\"; transcript_support_level \\"1\\";".format(gene=name, first="1", last=last)
            line3 = "{gene}\\tKNOWN\\texon\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; transcript_id \\"{gene}_trans\\"; transcript_version \\"1\\"; exon_number 1; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; transcript_source \\"KNOWN\\"; gene_status \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; transcript_type \\"protein_coding\\"; transcript_status \\"KNOWN\\"; transcript_biotype \\"protein_coding\\"; transcript_name \\"{gene}_1\\"; exon_number 1; exon_id \\"{gene}.1\\"; level 1; tag \\"basic\\"; transcript_support_level \\"1\\";".format(gene=name, first="1", last=last)
            out_file.write("{}\\n{}\\n{}\\n".format(line1, line2, line3))

	
os.system('cp ${genomeName}.fa ${genomeName}_custom.fa')  
os.system('cp ${gtfName}.gtf ${gtfName}_custom.gtf')  

if ${is_custom_genome_exists}:
	os.system('cat ${custom_fasta} >> ${genomeName}_custom.fa')
	createCustomGtfFromFasta("${custom_fasta}", "${custom_fasta}.gtf")
	os.system('cat ${custom_fasta}.gtf >> ${gtfName}_custom.gtf')
	
os.system('samtools faidx ${genomeName}_custom.fa')
os.system('igvtools sort ${gtfName}_custom.gtf ${gtfName}_custom_sorted.gtf')
os.system('igvtools index ${gtfName}_custom_sorted.gtf')

"""
}
}


//* params.gtf2bed_path =  ""  //* @input
//* params.bed =  ""  //* @input

process Check_and_Build_Module_Check_BED12 {

input:
 file gtf from g50_58_gtfFile10_g50_53

output:
 file "${gtfName}.bed"  into g50_53_bed03_g50_54

when:
params.run_Download_Genomic_Sources == "yes"

script:
gtfName  = gtf.baseName
beddir = ""
if (params.bed.indexOf('/') > -1){
	beddir  = params.bed.substring(0, params.bed.lastIndexOf('/')) 
}
"""

if [ ! -e "${params.bed}" ] ; then
    echo "${params.bed} not found"
    perl ${params.gtf2bed_path} $gtf > ${gtfName}.bed
else 
	cp -n ${params.bed} ${gtfName}.bed
fi
if [ "${beddir}" != "" ] ; then
	mkdir -p ${beddir}
	cp -n ${gtfName}.bed ${params.bed} 
fi
"""




}

//* params.gtf2bed_path =  ""  //* @input
//* params.genome_sizes =  ""  //* @input

process Check_and_Build_Module_Check_chrom_sizes_and_index {

input:
 file genome from g50_58_genome00_g50_52

output:
 file "${genomeName}.chrom.sizes"  into g50_52_genomeSizes02_g50_54

when:
params.run_Download_Genomic_Sources == "yes"

script:
genomeName  = genome.baseName
genome_sizes_dir = ""
if (params.genome_sizes.indexOf('/') > -1){
	genome_sizes_dir  = params.genome_sizes.substring(0, params.genome_sizes.lastIndexOf('/')) 
}

"""
if [ ! -e "${params.genome_sizes}" ] ; then
    echo "${params.genome_sizes} not found"
    cat ${genome} | awk '\$0 ~ ">" {print c; c=0;printf substr(\$1,2,100) "\\t"; } \$0 !~ ">" {c+=length(\$0);} END { print c; }' > ${genomeName}.chrom.sizes
    ##clean first empty line
    sed -i '1{/^\$/d}' ${genomeName}.chrom.sizes
    if [ "${genome_sizes_dir}" != "" ] ; then
    	mkdir -p ${genome_sizes_dir}
		cp -n ${genomeName}.chrom.sizes ${params.genome_sizes} 
	fi
else 
	cp ${params.genome_sizes} ${genomeName}.chrom.sizes
fi

"""




}

g50_58_gtfFile10_g50_54= g50_58_gtfFile10_g50_54.ifEmpty([""]) 
g50_58_genome01_g50_54= g50_58_genome01_g50_54.ifEmpty([""]) 
g50_52_genomeSizes02_g50_54= g50_52_genomeSizes02_g50_54.ifEmpty([""]) 
g50_53_bed03_g50_54= g50_53_bed03_g50_54.ifEmpty([""]) 


process Check_and_Build_Module_check_files {

input:
 file gtf from g50_58_gtfFile10_g50_54
 file genome from g50_58_genome01_g50_54
 file genomeSizes from g50_52_genomeSizes02_g50_54
 file bed from g50_53_bed03_g50_54

output:
 file "*/${gtf2}" optional true  into g50_54_gtfFile01_g_7
 file "*/${genome2}" optional true  into g50_54_genome10_g_7
 file "*/${genomeSizes2}" optional true  into g50_54_genomeSizes22
 file "*/${bed2}" optional true  into g50_54_bed33

script:
(cmd1, gtf2) = pathChecker(gtf, params.gtf, "file")
(cmd2, genome2) = pathChecker(genome, params.genome, "file")
(cmd3, genomeSizes2) = pathChecker(genomeSizes, params.genome_sizes, "file")
(cmd4, bed2) = pathChecker(bed, params.bed, "file")
"""
$cmd1
$cmd2
$cmd3
$cmd4
"""
}

//* params.gtf_type = 'ensembl'  //*  @dropdown @options:"ensembl","gencode"

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 64
}
//* platform
//* platform
//* autofill

process cellranger_mkref {

input:
 file genome from g50_54_genome10_g_7
 file gtf from g50_54_gtfFile01_g_7

output:
 file "ref"  into g_7_reference00_g_18

when:
(params.run_mkref && (params.run_mkref == "yes")) || !params.run_mkref

script:
optional_mkgtf_filtering_parameters = params.cellranger_mkref.optional_mkgtf_filtering_parameters
"""
if [ "${params.gtf_type}" == "gencode" ]; then
	# Define string patterns for GTF tags
# NOTES:
# - Since GENCODE release 31/M22 (Ensembl 97), the "lincRNA" and "antisense"
#   biotypes are part of a more generic "lncRNA" biotype.
# - These filters are relevant only to GTF files from GENCODE. The GTFs from
#   Ensembl release 98 have the following differences:
#   - The names "gene_biotype" and "transcript_biotype" are used instead of
#     "gene_type" and "transcript_type".
#   - Readthrough transcripts are present but are not marked with the
#     "readthrough_transcript" tag.
#   - Only the X chromosome versions of genes in the pseudoautosomal regions
#     are present, so there is no "PAR" tag.
	BIOTYPE_PATTERN="(protein_coding|lncRNA|IG_C_gene|IG_D_gene|IG_J_gene|IG_LV_gene|IG_V_gene|IG_V_pseudogene|IG_J_pseudogene|IG_C_pseudogene|TR_C_gene|TR_D_gene|TR_J_gene|TR_V_gene|TR_V_pseudogene|TR_J_pseudogene)"
	GENE_PATTERN="gene_type \\"\${BIOTYPE_PATTERN}\\""
	TX_PATTERN="transcript_type \\"\${BIOTYPE_PATTERN}\\""
	READTHROUGH_PATTERN="tag \\"readthrough_transcript\\""
	PAR_PATTERN="tag \\"PAR\\""


# Construct the gene ID allowlist. We filter the list of all transcripts
# based on these criteria:
#   - allowable gene_type (biotype)
#   - allowable transcript_type (biotype)
#   - no "PAR" tag (only present for Y chromosome PAR)
#   - no "readthrough_transcript" tag
# We then collect the list of gene IDs that have at least one associated
# transcript passing the filters.
	cat "${gtf}" \
    | awk '\$3 == "transcript"' \
    | grep -E "\$GENE_PATTERN" \
    | grep -E "\$TX_PATTERN" \
    | grep -Ev "\$READTHROUGH_PATTERN" \
    | grep -Ev "\$PAR_PATTERN" \
    | sed -E 's/.*(gene_id "[^"]+").*/\\1/' | sort | uniq > "gene_allowlist"

	# Filter the GTF file based on the gene allowlist
	# Copy header lines beginning with "#"
	grep -E "^#" "${gtf}" > filtered_${gtf}
	# Filter to the gene allowlist
	grep -Ff "gene_allowlist" "${gtf}" >> filtered_${gtf}
	
	cellranger mkgtf filtered_${gtf} mkgtf_${gtf} ${optional_mkgtf_filtering_parameters}
else 
	cellranger mkgtf $gtf mkgtf_${gtf} --attribute=gene_biotype:protein_coding ${optional_mkgtf_filtering_parameters}
fi

cellranger mkref --genome=ref --fasta=${genome} --genes=mkgtf_${gtf}
"""

}

g_7_reference00_g_18= g_7_reference00_g_18.ifEmpty([""]) 

//* params.transcriptome =  ""  //* @input

process cellranger_ref_checker {

input:
 file transcriptome from g_7_reference00_g_18

output:
 file "*/${transcriptome}" optional true  into g_18_reference01_g_20, g_18_reference01_g_13

script:
(cmd1, transcriptome) = pathChecker(transcriptome, params.transcriptome, "folder")
"""
$cmd1
"""
}

g_4_bcl_directory13_g_13= g_4_bcl_directory13_g_13.ifEmpty("") 
g_25_bcl_directory05_g_13= g_25_bcl_directory05_g_13.ifEmpty("") 
g_25_reads16_g_13= g_25_reads16_g_13.ifEmpty([""]) 

//* @style @array:{sample,library_types} @multicolumn:{sample,library_types}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process cellranger_count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${run_id}_outs$/) "count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${run_id}_web_summary.html$/) "cellranger_report/$filename"}
input:
 file reads from g_0_reads00_g_13.collect()
 file ref from g_18_reference01_g_13
 file feature_ref from g_17_feature_reference2_g_13
 val bcl_directory from g_4_bcl_directory13_g_13
 file config from g_27_csvFile04_g_13.flatten()
 val fastq_start_directory from g_25_bcl_directory05_g_13
 file fastq_start_reads from g_25_reads16_g_13.collect()

output:
 file "${run_id}_outs"  into g_13_outputDir00
 file "${run_id}_web_summary.html"  into g_13_outputHTML11
 set val(run_id), file("${run_id}_raw_feature_bc_matrix.h5")  into g_13_h5_file20_g51_0

when:
(params.run_cellranger_count && (params.run_cellranger_count == "yes")) || !params.run_cellranger_count

script:

config_id = config.toString().replace(".csv","").replace("config_","")
run_id = "run_"+config_id
bcl_directory2 = ""
if (bcl_directory){
	bcl_directory2 = bcl_directory.collect{ '"' + it + '"'}
} else if (fastq_start_directory){
	bcl_directory2 = fastq_start_directory.collect{ '"' + it + '"'}
}

"""
#!/usr/bin/env python

import subprocess
import csv  
import os
import sys
import glob

def is_not_blank(s):
	return bool(s and not s.isspace() and s != "null" and not s.startswith('NO_FILE'))

sample = ${sample2}
bcl_directory = ${bcl_directory2}
lane_of_library = ${lane_of_library2}
library_types = ${library_types2}
feature_reference_text = "--feature-ref=${feature_ref}" if is_not_blank("${feature_ref}") else ""
expect_cells_text = "--expect-cells=${cellranger_count_expect_cells}" if is_not_blank("${cellranger_count_expect_cells}") else ""
r1_length_text = "--r1-length=${cellranger_count_r1_length}" if is_not_blank("${cellranger_count_r1_length}") else ""

unique_lane_id = "${config_id}"
print("## All Files:")
for f in glob.glob('**/*', recursive=True):
	print(f)

with open(r'final_${config}', 'a') as f:
	w = csv.writer(f)
	if sample:
		w.writerow(["fastqs","sample","library_type"])
		for i in range(len(sample)):
			if (lane_of_library[i] == "any" or lane_of_library[i] == "") or (unique_lane_id == lane_of_library[i]) :
				for b in range(len(bcl_directory)):
					bcl_name = bcl_directory[b].rstrip('/').rsplit('/', 1)[1]
					## To Support multiple recursive directories
					for path, currentDirectory, files in os.walk(bcl_name+"_fastq"):
						if any(file.startswith(sample[i]+"_S") for file in files):
							cur_path = os.path.abspath(".")
							w.writerow([cur_path+"/"+path,sample[i],library_types[i]])
					# if any(fname.startswith(sample[i]) for fname in os.listdir(bcl_name+"_fastq")):
					# 	bcl_path = os.path.abspath(bcl_name+"_fastq")
					# 	w.writerow([bcl_path,sample[i],library_types[i]])

print("## Config File:")
with open('final_${config}', 'r') as f:
	print(f.read())

cmd = "cellranger count --localcores=16 --localmem=120 ${cellranger_count_parameters} --id=${run_id} --chemistry=${cellranger_count_chemistry} --libraries=final_${config} --transcriptome=${ref}"+" "+r1_length_text+" "+feature_reference_text+ " "+ expect_cells_text
print(cmd)

p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
stdout, stderr = p.communicate()
print(stdout.decode())
print(stderr.decode())
if p.returncode != 0:
	sys.exit(p.returncode)

subprocess.run("mv ${run_id}/outs ${run_id}_outs && rm -rf ${run_id}", shell=True, check=True)
subprocess.run("cp ${run_id}_outs/web_summary.html ${run_id}_web_summary.html", shell=True, check=True)
subprocess.run("cp ${run_id}_outs/*raw*.h5 ${run_id}_raw_feature_bc_matrix.h5")


"""


}


process scRNA_Analysis_Module_Load_Data_h5 {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_filtering_report.html$/) "QC_Reports/$filename"}
input:
 set val(name), file(Input) from g_13_h5_file20_g51_0
 file Metadata from g_43_inputFileTsv1_g51_0

output:
 set val(name),file("${name}.rds")  into g51_0_rdsFile00_g51_14
 set val(name),file("${name}_filtering_report.html")  into g51_0_outputFileHTML11

label 'scrna_seurat'

shell:
minUMI = params.scRNA_Analysis_Module_Load_Data_h5.minUMI
maxUMI = params.scRNA_Analysis_Module_Load_Data_h5.maxUMI
minFeature = params.scRNA_Analysis_Module_Load_Data_h5.minFeature
maxFeature = params.scRNA_Analysis_Module_Load_Data_h5.maxFeature
percent_mt = params.scRNA_Analysis_Module_Load_Data_h5.percent_mt
percent_ribo = params.scRNA_Analysis_Module_Load_Data_h5.percent_ribo
RawInput = params.scRNA_Analysis_Module_Load_Data_h5.RawInput
varFeatures = params.scRNA_Analysis_Module_Load_Data_h5.varFeatures
normMethod = params.scRNA_Analysis_Module_Load_Data_h5.normMethod
DoubletRemoval = params.scRNA_Analysis_Module_Load_Data_h5.DoubletRemoval
RemoveMitoGenes = params.scRNA_Analysis_Module_Load_Data_h5.RemoveMitoGenes
RemoveRiboGenes = params.scRNA_Analysis_Module_Load_Data_h5.RemoveRiboGenes

'''
#!/usr/bin/env perl

my $script = <<'EOF';

---
title: "Single Cell RNA-Seq QC and Filtering Report"
author: "Zhaorong Li"
output: 
  html_document:
    toc: true
    toc_float:
      toc_collapsed: true
      toc_depth: 3
    number_sections: true
    fig_caption: yes
    theme: cerulean
    code_folding: hide
editor_options: 
  chunk_output_type: console
params:
  SampleName: ''
  SamplePath: ''
  RawInput: FALSE
  nFeature_RNA_lower_threshold: 0.01
  nFeature_RNA_higher_threshold: 0.99
  nCount_RNA_lower_threshold: 0.01
  nCount_RNA_higher_threshold: 0.99
  ribosomal_contents_threshold: 25
  mitochondrial_contents_threshold: 50
  doubletpercentage: 0.01
  filtered_output: ""
  normMethod: "LogNormalize"
  varFeatures: 3000
  DoubletRemoval: TRUE
  Metadata: ''
  RemoveMitoGenes: FALSE
  RemoveRiboGenes: FALSE

---


```{r setup, include=FALSE}

suppressPackageStartupMessages({
library(dplyr)
library(Seurat)
library(ggplot2)
BiocManager::install("DropletUtils")
library(DropletUtils)
if(!require(remotes)) install.packages("remotes",repos = "http://cran.us.r-project.org")
remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
library(DoubletFinder)
if(!require(clustree)) install.packages("clustree",repos = "http://cran.us.r-project.org")
library(clustree)

})

```

# Read in samples

If the data is a raw Count Matrix, meaning that the empty droplets are not filtered out by cellranger pipeline or Drop-Seq pipeline, the emptyDrops algorithm from DropUtils will be run in order to remove the empty droplets.

```{r read in samples}
Data=Read10X_h5(params$SamplePath)
Data=Data[,colSums(Data)!=0]
if (params$RemoveRiboGenes) {
	
	
if (any(grepl("^RP[SL]",rownames(Data)))) {
	rb.genes <- rownames(Data)[grep("^RP[SL]",rownames(Data))]
	Data=Data[!rownames(Data)%in%rb.genes,]
}
else if (any(grepl("^Rp[sl]",rownames(Data)))) {
	rb.genes <- rownames(Data)[grep("^Rp[sl]",rownames(Data))]
	GTgenes=c("Gm42418","AY036118")
	rb.genes <-c(rb.genes,GTgenes)
	Data=Data[!rownames(Data)%in%rb.genes,]
}
}

if (params$RemoveMitoGenes) {
	
	
if (any(grepl("^MT-",rownames(Data)))) {
	mt.genes <- rownames(Data)[grep("^MT-",rownames(Data))]
	Data=Data[!rownames(Data)%in%mt.genes,]
}
else if (any(grepl("^mt-",rownames(Data)))) {
	mt.genes <- rownames(Data)[grep("^mt-",rownames(Data))]
	Data=Data[!rownames(Data)%in%mt.genes,]
}
}

if (params$RawInput) {
  empty=emptyDrops(Data)
  empty=data.frame(empty)
  empty=empty[!is.na(empty$FDR),]
  empty$DropIdentity=ifelse(empty$FDR<0.05,yes="Non Empty",
                            no="Empty")
  ggplot(empty,aes(x=DropIdentity,y=Total))+geom_bar(stat = 'identity')+xlab("Droplet classification")+ylab("Number of UMIs per cell")+ggtitle("Empty Droplet classification")
  Data=Data[,rownames(empty)[empty$FDR<0.05]]

}


```

# QC {.tabset}

In this section the number of genes, number of UMIs and the percentage of mitochondrial contents and ribosomal contents will be visualized.

Mitochondrial contents and ribosomal contents will be calculated based on the mitochondrial and ribosomal genes.

Cells with very high mitochondrial and ribosomal contents will bias the downstream clustering and differential expression analysis.

```{r QC, fig.width=10,fig.height=10}

Data=CreateSeuratObject(Data)
Data$sample=params$SampleName
Data$orig.ident=params$SampleName

if (any(grepl("^MT-",rownames(Data)))|any(grepl("^mt-",rownames(Data)))) {
	if (any(grepl("^MT-",rownames(Data)))) {
	Data[["percent.mt"]]=PercentageFeatureSet(Data,pattern="^MT-")
	rb.genes <- rownames(Data)[grep("^RP[SL]",rownames(Data))]
	Data[["percent.ribo"]] <- PercentageFeatureSet(Data, features = rb.genes)	


}
else if (any(grepl("^mt-",rownames(Data)))) {
	Data[["percent.mt"]]=PercentageFeatureSet(Data,pattern="^mt-")
	
	rb.genes <- rownames(Data)[grep("^Rp[sl]",rownames(Data))]
	GTgenes=c("Gm42418","AY036118")
	rb.genes <-c(rb.genes,GTgenes)
	Data[["percent.ribo"]] <- PercentageFeatureSet(Data, features = rb.genes)	

}} else {
	Data[["percent.mt"]]=0
		Data[["percent.ribo"]]=0

}

Unfiltered = Data

```

## Violin plot of number of gene per cell

``` {r vnFeature, fig.width=10,fig.height=10}
VlnPlot(Unfiltered,features = c("nFeature_RNA"),pt.size = 0)
```

## Violin plot of number of UMIs per cell

``` {r vnCount, fig.width=10,fig.height=10}
VlnPlot(Unfiltered,features = c("nCount_RNA"),pt.size = 0)
```

## Violin plot of mitochondrial contents per cell

``` {r vmt, fig.width=10,fig.height=10}
VlnPlot(Unfiltered,features = c("percent.mt"),pt.size = 0)
```

## Violin plot of ribosomal contents per cell

``` {r vrb, fig.width=10,fig.height=10}
VlnPlot(Unfiltered,features = c("percent.ribo"),pt.size = 0)
```

## Scatter plot of number of genes per cell vs number of UMIs per cell

``` {r sfu, fig.width=10,fig.height=10}
FeatureScatter(Unfiltered,
               feature1 = "nFeature_RNA",
               feature2 = "nCount_RNA")+ NoLegend()
```

## Scatter plot of mitochondrial contents

``` {r smfu, fig.width=10,fig.height=10}
if (isFALSE(all(Unfiltered[["percent.mt"]]==0))){
  FeatureScatter(Unfiltered,
               feature1 = "nFeature_RNA",
               feature2 = "percent.mt")+ NoLegend()

  FeatureScatter(Unfiltered,
               feature1 = "nCount_RNA",
               feature2 = "percent.mt")+ NoLegend()
  }

```

## Scatter plot of mitochondrial contents

``` {r srfu, fig.width=10,fig.height=10}
if (isFALSE(all(Unfiltered[["percent.ribo"]]==0))){
  FeatureScatter(Unfiltered,
               feature1 = "nFeature_RNA",
               feature2 = "percent.ribo")+ NoLegend()

  FeatureScatter(Unfiltered,
               feature1 = "nCount_RNA",
               feature2 = "percent.ribo")+ NoLegend()
}

```

# Doublet Classification {.tabset}

Doublets, or sometimes called multiplets, are the droplets which include two or more cells. Including these droplets in the downstream analysis will bias the results because these droplets include gene expression profiles of more than 1 cell.

DoubletFinder is used to classify the doublet. The violin plot in this section will show the number features and UMIs of the doublets vs that of non-doublets.

## Doublet Simulation and detection 
```{r Doublet Removal, error=FALSE, fig.height=15, fig.width=15, message=FALSE, warning=FALSE,results = FALSE}

DoubletRemoval <- NormalizeData(Data)
DoubletRemoval <- FindVariableFeatures(DoubletRemoval)
DoubletRemoval <- ScaleData(DoubletRemoval)

DoubletRemoval <- RunPCA(DoubletRemoval,npcs=100)

pc.changes=diff(diff(DoubletRemoval@reductions$pca@stdev))
pc.changes=abs(pc.changes)
pc.changes=which(pc.changes>=mean(pc.changes))

DoubletRemoval=FindNeighbors(DoubletRemoval,dims = 1:(max(pc.changes)+2),reduction = "pca")

DoubletRemoval=FindClusters(DoubletRemoval,resolution = seq(2.0,0.1,-0.1))

names=paste0(DefaultAssay(DoubletRemoval),"_snn_res.")
SC3_Stability=clustree(DoubletRemoval,prefix = names)
SC3_Stability.results=SC3_Stability$data
SC3_Stability.results=SC3_Stability.results[,c(names,"sc3_stability")]
colnames(SC3_Stability.results)[1]="resolution"
SC3_Stability.results.mean=aggregate(sc3_stability~resolution,SC3_Stability.results,mean)
colnames(SC3_Stability.results.mean)[2]="sc3_stability_mean"
Idents(DoubletRemoval)=paste0(DefaultAssay(DoubletRemoval),"_snn_res.",max(as.numeric(as.character(SC3_Stability.results.mean$resolution))[SC3_Stability.results.mean$sc3_stability_mean==max(SC3_Stability.results.mean$sc3_stability_mean)]))

DoubletRemoval$seurat_clusters=Idents(DoubletRemoval)



params_selection <- paramSweep_v3(DoubletRemoval, PCs = 1:(max(pc.changes)+2), sct = F)
params_selection <- summarizeSweep(params_selection, GT = FALSE)
params_selection <- find.pK(params_selection)



annotations <- DoubletRemoval@meta.data$DoubletRemoval$seurat_clusters

homotypic.prop <- modelHomotypic(annotations) 
nExp_poi <- round(params$doubletpercentage*nrow(DoubletRemoval@meta.data))  
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))


DoubletRemoval <- doubletFinder_v3(DoubletRemoval, PCs = 1:(max(pc.changes)+2), pN = 0.25, pK =as.numeric(as.character(params_selection$pK))[params_selection$BCmetric==max(params_selection$BCmetric)], nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
doublet.classification.name=colnames(DoubletRemoval@meta.data)[ncol(DoubletRemoval@meta.data)]
DoubletRemoval$Doublet.Classification=DoubletRemoval@meta.data[,doublet.classification.name]

Data$Doublet.Classification=DoubletRemoval$Doublet.Classification


```

## Doublet Visualization

```{r Doublet Visualization, error=FALSE, fig.height=15, fig.width=15, message=FALSE, warning=FALSE,results = FALSE }
VlnPlot(DoubletRemoval,c("nCount_RNA","nFeature_RNA"),group.by = "Doublet.Classification",pt.size = 0)+NoLegend()

```

# Filtering {.tabset}

Based on the quantile information, cells with too low or too high number of features and UMIs are filtered out, which can be observed on the violin plot.

## Violin Plots of number of genes and UMIs of doublets and singlets

```{r Filtering, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE}

if (params$DoubletRemoval){
Data$Filtering = ifelse(
  Data$Doublet.Classification!='Doublet'&
  Data$nFeature_RNA>quantile(Data$nFeature_RNA,params$nFeature_RNA_lower_threshold)&
  Data$nFeature_RNA<quantile(Data$nFeature_RNA,params$nFeature_RNA_higher_threshold)&
  Data$nCount_RNA>quantile(Data$nCount_RNA,params$nCount_RNA_lower_threshold)&
  Data$nCount_RNA<quantile(Data$nCount_RNA,params$nCount_RNA_higher_threshold)&
  Data$percent.mt<params$mitochondrial_contents_threshold&
  Data$percent.ribo<params$ribosomal_contents_threshold,
  yes="Keep",
  no="Drop"
)

} else {
Data$Filtering = ifelse(
  Data$nFeature_RNA>quantile(Data$nFeature_RNA,params$nFeature_RNA_lower_threshold)&
  Data$nFeature_RNA<quantile(Data$nFeature_RNA,params$nFeature_RNA_higher_threshold)&
  Data$nCount_RNA>quantile(Data$nCount_RNA,params$nCount_RNA_lower_threshold)&
  Data$nCount_RNA<quantile(Data$nCount_RNA,params$nCount_RNA_higher_threshold)&
  Data$percent.mt<params$mitochondrial_contents_threshold&
  Data$percent.ribo<params$ribosomal_contents_threshold,
  yes="Keep",
  no="Drop")
}

VlnPlot(Data,features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.ribo",pt.size = 0),group.by = "Filtering",ncol = 2,pt.size = 0)+NoLegend()

Data=subset(Data,subset=Filtering=="Keep")

```

## Barplot of filtering results

```{r Filtering barplot, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE}

Filtering_statistics=data.frame(Category=c("Unfiltered","Filtered"),CellNumber=c(ncol(Unfiltered),ncol(Data)))
Filtering_statistics$Category=factor(Filtering_statistics$Category,levels = c("Unfiltered","Filtered"))

ggplot(Filtering_statistics,aes(x=Category,y=CellNumber))+geom_bar(stat="identity")

```


# Normalization

As the violin plots shown in the QC section, the sequencing depth and coverage of each cell in a single cell RNA-Seq dataset vary significantly.

The normalization step normalize the gene expression profile of each cell, which makes them comparable to each other in the downstream analysis.

The SCTransform is recommended as it enhances the biological signature in the data, however it is quite time-consuming and memory-consuming. 

The LogNormalize is very standard practice time-efficient.

```{r Normalization, error=FALSE, fig.height=15, fig.width=15, message=FALSE, warning=FALSE,results = FALSE}

if (file.exists(params$Metadata)) {
	Metadata=read.table(params$Metadata,sep="\t",check.names=F,header=T,row.names=NULL)
	if ("Sample"%in%colnames(Metadata)) {
	AttributeList=colnames(Metadata)[colnames(Metadata)!="Sample"]
	if (params$SampleName%in%Metadata$Sample) {
		for (i in 1:length(AttributeList)) {
			Data[[AttributeList[i]]]=as.character(Metadata[Metadata$Sample==params$SampleName,AttributeList[i]])
		}
	} else {
		for (i in 1:length(AttributeList)) {
			Data[[AttributeList[i]]]=""
		}
	}

}
}


if (params$normMethod=="SCT") {
	if (all(Data[["percent.mt"]]==0)) {
		Data <- SCTransform(Data,variable.features.n=params$varFeatures)
	} else {
		Data <- SCTransform(Data,variable.features.n=params$varFeatures,vars.to.regress="percent.mt")

	}
	} else {
	Data <- NormalizeData(object = Data,normalization.method=params$normMethod)
}

saveRDS(Data,params$filtered_output)


```




EOF

open OUT, ">!{name}_filtering_rmark.rmd";
print OUT $script;
close OUT;

runCommand("Rscript -e 'rmarkdown::render(\\"!{name}_filtering_rmark.rmd\\",\\"html_document\\", output_file = \\"!{name}_filtering_report.html\\",
params = list(SampleName=\\"!{name}\\",
SamplePath=\\"!{Input}\\",
nFeature_RNA_lower_threshold=as.numeric(!{minFeature}),
RawInput=as.logical(\\"!{RawInput}\\"),
nFeature_RNA_higher_threshold=as.numeric(!{maxFeature}),
nCount_RNA_lower_threshold=as.numeric(!{minUMI}),
nCount_RNA_higher_threshold=as.numeric(!{maxUMI}),
ribosomal_contents_threshold=as.numeric(!{percent_ribo}),
mitochondrial_contents_threshold=as.numeric(!{percent_mt}),
filtered_output=\\"!{name}.rds\\",
normMethod=\\"!{normMethod}\\",
varFeatures=as.numeric(!{varFeatures}),
DoubletRemoval=as.logical(\\"!{DoubletRemoval}\\"),
Metadata=\\"!{Metadata}\\",
RemoveMitoGenes=as.logical(\\"!{RemoveMitoGenes}\\"),
RemoveRiboGenes=as.logical(\\"!{RemoveRiboGenes}\\")
))'");

sub runCommand {
            my ($com) = @_;
            my $error = system($com);
            if   ($error) { die "Command failed: $error $com\\n"; }
            else          { print "Command successful: $com\\n"; }
          }

'''



}

g_0_reads00_g_20= g_0_reads00_g_20.ifEmpty([""]) 
g_4_bcl_directory16_g_20= g_4_bcl_directory16_g_20.ifEmpty("") 
g_25_bcl_directory07_g_20= g_25_bcl_directory07_g_20.ifEmpty("") 
g_25_reads18_g_20= g_25_reads18_g_20.ifEmpty([""]) 

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 128
}
//* platform
//* platform
//* autofill


if (!((params.run_cellranger_multi && (params.run_cellranger_multi == "yes")) || !params.run_cellranger_multi)){
g_5_csvFile05_g_20.set{g_20_csvFile22}
g_20_outputDir00 = Channel.empty()
g_20_outputHTML11 = Channel.empty()
} else {


process cellranger_multi {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${run_id}_outs$/) "multi/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_web_summary.html$/) "cellranger_report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /final_${config}$/) "multi/$filename"}
input:
 file reads from g_0_reads00_g_20.collect()
 file ref from g_18_reference01_g_20
 file feature_reference from g_11_feature_reference2_g_20
 file VDJ_reference from g_12_VDJ_reference3_g_20
 file cmo_set from g_10_cmo_set4_g_20
 file config from g_5_csvFile05_g_20.flatten()
 val bcl_directory from g_4_bcl_directory16_g_20
 val fastq_start_directory from g_25_bcl_directory07_g_20
 file fastq_start_reads from g_25_reads18_g_20.collect()

output:
 file "${run_id}_outs"  into g_20_outputDir00
 file "*_web_summary.html"  into g_20_outputHTML11
 file "final_${config}"  into g_20_csvFile22

when:
(params.run_cellranger_multi && (params.run_cellranger_multi == "yes")) || !params.run_cellranger_multi

script:
config_id = config.toString().replace(".csv","").replace("config_","")
run_id = "run_"+config_id
bcl_directory2 = ""
if (bcl_directory){
	bcl_directory2 = bcl_directory.collect{ '"' + it + '"'}
} else if (fastq_start_directory){
	bcl_directory2 = fastq_start_directory.collect{ '"' + it + '"'}
}


"""
#!/usr/bin/env python

import subprocess,sys
import csv,os  
import glob

def is_not_blank(s):
	return bool(s and not s.isspace() and s != "null" and not s.startswith('NO_FILE'))

bcl_directory = ${bcl_directory2}
fastq_id = ${fastq_id2}
lanes10x = ${lanes_10x2}
physical_library_id = ${physical_library_id2}	
feature_types = ${feature_types2}
sample_id = ${sample_id2}
cmo_ids = ${cmo_ids2} 
lane_of_samples = ${lane_of_sample2}
description = ${description2}

unique_lane_id = "${config_id}"

with open(r'final_${config}', 'a') as f:
	w = csv.writer(f)
	w.writerow(["[gene-expression]"])
	ref_path = os.path.abspath("${ref}")
	w.writerow(["reference",ref_path])
	if is_not_blank("${cmo_set}") and ("${cmo_set}" != "NA"):
		cmo_path = os.path.abspath("${cmo_set}")
		w.writerow(["cmo-set",cmo_path])
	if is_not_blank("${expect_cells}"):
		w.writerow(["expect-cells","${expect_cells}"])
	if is_not_blank("${cellranger_multi_chemistry}"):
		w.writerow(["chemistry","${cellranger_multi_chemistry}"])
	if is_not_blank("${r1_length}"):
		w.writerow(["r1-length","${r1_length}"])
	if is_not_blank("${include_introns}"):
		w.writerow(["include-introns","${include_introns}"])
	if (is_not_blank("${feature_reference}") and ("${feature_reference}" != "NA")) or is_not_blank("${r1_length_feature}"):
		w.writerow(["[feature]"])
		if is_not_blank("${feature_reference}") and ("${feature_reference}" != "NA"):
			feature_reference_path = os.path.abspath("${feature_reference}")
			w.writerow(["reference",feature_reference_path])
		if is_not_blank("${r1_length_feature}"):
			w.writerow(["r1-length","${r1_length_feature}"])
	if is_not_blank("${VDJ_reference}") and ("${VDJ_reference}" != "NA"):
		w.writerow(["[vdj]"])
		vdj_path = os.path.abspath("${VDJ_reference}")
		w.writerow(["reference",vdj_path])
		if is_not_blank("${r1_length_vdj}"):
			w.writerow(["r1-length","${r1_length_vdj}"])

	if fastq_id:
		w.writerow(["[libraries]"])
		w.writerow(["fastq_id","fastqs","physical_library_id","feature_types"])
		for i in range(len(fastq_id)):
			if (lanes10x[i] == "any" or lanes10x[i] == "") or (unique_lane_id == lanes10x[i]) :
				for b in range(len(bcl_directory)):
					bcl_name = bcl_directory[b].rstrip('/').rsplit('/', 1)[1]
					print(bcl_name)
					if any(fname.startswith(fastq_id[i]) for fname in os.listdir(bcl_name+"_fastq")):
						bcl_path = os.path.abspath(bcl_name+"_fastq")
						print("directory: "+bcl_path)
						print(glob.glob(bcl_name+"_fastq/"+fastq_id[i]+"*"))
						w.writerow([fastq_id[i],bcl_path,physical_library_id[i],feature_types[i]])

	if sample_id: 
		w.writerow(["[samples]"])
		w.writerow(["sample_id","cmo_ids","description"])
		for i in range(len(sample_id)):
			if (lane_of_samples[i] == "any" or lane_of_samples[i] == "") or (unique_lane_id == lane_of_samples[i]) :
				w.writerow([sample_id[i],cmo_ids[i],description[i]])
				
print("## Config File:")
with open('final_${config}', 'r') as f:
	print(f.read())
    
cmd = ["cellranger","multi","--id=${run_id}","--csv=final_${config}","--localcores=16","--localmem=120"]
print(cmd)

p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
stdout, stderr = p.communicate()
print(stdout.decode())
print(stderr.decode())
if p.returncode != 0:
	sys.exit(p.returncode)

subprocess.run("mv ${run_id}/outs ${run_id}_outs && rm -rf ${run_id}", shell=True, check=True)
subprocess.run("for i in \$(ls ${run_id}_outs/per_sample_outs); do cp ${run_id}_outs/per_sample_outs/\${i}/web_summary.html lane10x_${config_id}_\${i}_web_summary.html; done", shell=True, check=True)



"""


}
}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 20
}
//* platform
//* platform
//* autofill

process scRNA_Analysis_Module_Merge_Seurat_Objects {

input:
 file seurat_obj from g51_0_rdsFile00_g51_14.collect()

output:
 file "merged_filtered_seurat.rds"  into g51_14_rdsFile00_g51_17

label 'scrna_seurat'

shell:

'''
#!/usr/bin/env Rscript

library(Seurat)
list_of_samples <- list.files(pattern = "*.rds")

if (length(list_of_samples)==1) {
	list_of_seurat=list()
	obj = readRDS(list_of_samples[1])
	list_of_seurat[[list_of_samples[1]]]=obj
} else {
list_of_seurat <- list()
for(i in 1:length(list_of_samples)){
  # print name
  print(list_of_samples[i])
  list_of_seurat[[i]] <- readRDS(list_of_samples[i])
}

}
saveRDS(list_of_seurat, file="merged_filtered_seurat.rds")

'''


}


process scRNA_Analysis_Module_PCA_and_Batch_Effect_Correction {

input:
 file seurat_object from g51_14_rdsFile00_g51_17

output:
 file "Reduced_and_Corrected.rds"  into g51_17_rdsFile00_g51_19

label 'scrna_seurat'


shell:

varFeatures = params.scRNA_Analysis_Module_PCA_and_Batch_Effect_Correction.varFeatures

selmethod = params.scRNA_Analysis_Module_PCA_and_Batch_Effect_Correction.selmethod

Batch_Effect_Correction = params.scRNA_Analysis_Module_PCA_and_Batch_Effect_Correction.Batch_Effect_Correction

'''
#!/usr/bin/env Rscript

# libraries
library(Seurat)
library(dplyr)
install.packages("harmony",repos = "http://cran.us.r-project.org")
library(harmony)

selmethod <- "!{selmethod}"
varFeatures <- "!{varFeatures}"

Data=readRDS("!{seurat_object}")

if (length(Data)==1) {
	Data=Data[[1]]
	if (DefaultAssay(Data)=="SCT"){
		Data=RunPCA(Data,npcs=100)
	} else {
		Data <- FindVariableFeatures(Data,selection.method=selmethod,nfeatures=as.numeric(varFeatures))
		if (all(Data[["percent.mt"]]==0)) {
		Data <- ScaleData(Data)
		} else {
		Data <- ScaleData(Data,vars.to.regress="percent.mt")
		}
		Data=RunPCA(Data,npcs=100)
	}
} else {
	if (DefaultAssay(Data[[1]])=="SCT") {
		variable.features=SelectIntegrationFeatures(object.list = Data, nfeatures = as.numeric(varFeatures))
		Data <- merge(Data[[1]],Data[-1])
		VariableFeatures(Data) <- variable.features

		if (all(Data[["percent.mt"]]==0)) {
			Data <- ScaleData(Data)
		} else {
			Data <- ScaleData(Data,vars.to.regress="percent.mt")
			}
		Data=RunPCA(Data,npcs=100)
		if (as.logical("!{Batch_Effect_Correction}")){
		Data=RunHarmony(Data,assay.use = DefaultAssay(Data),group.by.vars = "sample",max.iter.harmony = 10000,max.iter.cluster = 10000)
		}
	} else {
		Data <- merge(Data[[1]],Data[-1])
		Data <- FindVariableFeatures(Data,selection.method=selmethod,nfeatures=as.numeric(varFeatures))
		if (all(Data[["percent.mt"]]==0)) {
			Data <- ScaleData(Data)
		} else {
			Data <- ScaleData(Data,vars.to.regress="percent.mt")
		}
		Data=RunPCA(Data,npcs=100)
		if (as.logical("!{Batch_Effect_Correction}")){
		Data=RunHarmony(Data,assay.use = DefaultAssay(Data),group.by.vars = "sample",max.iter.harmony = 10000,max.iter.cluster = 10000)
		}

	}
}




#if (DefaultAssay(Data)=="SCT"){
#
#if (length(unique(Data$sample))==1) {
#	Data=RunPCA(Data,npcs=100)
#} else {
#	Data <- SplitObject(Data, split.by = "sample")
#	variable.features=SelectIntegrationFeatures(object.list = Data, nfeatures = as.numeric(varFeatures))
#	Data <- merge(Data[[1]],Data[-1])
#	VariableFeatures(Data) <- variable
#	if (all(Data[["percent.mt"]]==0)) {
#		Data <- ScaleData(Data)
#	} else {
#		Data <- ScaleData(Data,vars.to.regress="percent.mt")
#	}
#
#	Data=RunPCA(Data,npcs=100)
#	Data=RunHarmony(Data,assay.use = DefaultAssay(Data),group.by.vars = "sample",max.iter.harmony = 10000,max.iter.cluster = 10000)
#}
#} else {
#	Data <- FindVariableFeatures(Data,selection.method=selmethod,nfeatures=as.numeric(varFeatures))
#	if (all(Data[["percent.mt"]]==0)) {
#		Data <- ScaleData(Data)
#	} else {
#		Data <- ScaleData(Data,vars.to.regress="percent.mt")
#	}
#	Data=RunPCA(Data,npcs=100)
#	if (length(unique(Data$sample))>1) {
#		Data=RunHarmony(Data,assay.use = DefaultAssay(Data),group.by.vars = "sample",max.iter.harmony = 10000,max.iter.cluster = 10000)
#	}
#}
saveRDS(Data,"Reduced_and_Corrected.rds")

'''


}


process scRNA_Analysis_Module_Clustering_and_Find_Markers {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /Final_Report.html$/) "Final_Report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /Final_Analysis.rds$/) "analysis/$filename"}
input:
 file seurat_object from g51_17_rdsFile00_g51_19

output:
 file "Final_Report.html"  into g51_19_outputHTML00
 file "Final_Analysis.rds"  into g51_19_rdsFile10_g51_22, g51_19_rdsFile10_g51_25

label 'scrna_seurat'

shell:
minRes = params.scRNA_Analysis_Module_Clustering_and_Find_Markers.minRes
maxRes = params.scRNA_Analysis_Module_Clustering_and_Find_Markers.maxRes
npcs = params.scRNA_Analysis_Module_Clustering_and_Find_Markers.npcs

'''
#!/usr/bin/env perl

my $script = <<'EOF';

---
title: "Single Cell RNA-Seq Clustering Report"
author: "Zhaorong Li"
output: 
  html_document:
    toc: true
    toc_float:
      toc_collapsed: true
      toc_depth: 3
    number_sections: true
    fig_caption: yes
    theme: cerulean
    code_folding: hide
editor_options: 
  chunk_output_type: console
params:
  
  SamplePath: ""
  npcs: 25
  minRes: 0.1
  maxRes: 2.0
  filtered_output: ""
  algorithm: 2
---


```{r setup, include=FALSE}

suppressPackageStartupMessages({
library(dplyr)
library(Seurat)
library(ggplot2)
if(!require(remotes)) install.packages("remotes",repos = "http://cran.us.r-project.org")
if(!require(data.table)) install.packages("remotes",repos = "http://cran.us.r-project.org")
if(!require(DT)) install.packages("DT",repos = "http://cran.us.r-project.org")
if(!require(clustree)) install.packages("clustree",repos = "http://cran.us.r-project.org")

remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")
library(DoubletFinder)
library(data.table)
library(DT)
library(clustree)


})
library(cluster)
Data=readRDS(params$SamplePath)
```

# Sample Statistics {.tabset}

In this section violin plots will show the number of genes, UMIs, mitochondrial percentages and ribosomal percentages of cells after filtering.

If there is more than 1 sample in the dataset, the violin plots will group the cells by samples. This is a very good way to compare quality of cells.

## Number of genes per cell

```{r Number of genes per cell by sample, fig.width=10,fig.height=10}

VlnPlot(Data,"nFeature_RNA",group.by="sample",pt.size = 0)+NoLegend()

```

## Number of UMIs per cell

```{r Number of UMIs per cell by sample, fig.width=10,fig.height=10}

VlnPlot(Data,"nCount_RNA",group.by="sample",pt.size = 0)+NoLegend()

```

## mitochondrial percentage per cell

```{r mitochondrial percentage per cell by sample, fig.width=10,fig.height=10}

VlnPlot(Data,"percent.mt",group.by="sample",pt.size = 0)+NoLegend()

```

## ribosomal percentage per cell

```{r ribosomal percentage per cell by sample, fig.width=10,fig.height=10}

VlnPlot(Data,"percent.ribo",group.by="sample",pt.size = 0)+NoLegend()

```

# Visualize PCA results

The results of principle component analysis give more insight than people usually realize. For example, the genes that contribute the most to the top principle components can help people to do sanity check of the data: ideally these genes will match the gene markers of the cell sub-populations in the data. This means that the cell heterogeneity is being captured.

```{r Dimension Reduction heatmap, fig.width=10,fig.height=10}

DimHeatmap(Data,dims = 1:10,nfeatures = 9,balanced = T,cells = 500,ncol = 3)

```

The genes that contribute the most to the top principle components can be visualized using Dimention Reduction heatmap shown above.


Another good way to visualize the PCA results is elbow plot, which plot the standard deviation of cells on each principle components. 

```{r Elbow Plot, fig.width=10,fig.height=10}

ElbowpotData=data.frame(stdev=Data@reductions[[ifelse("harmony"%in%names(Data@reductions),yes="harmony",no="pca")]]@stdev,PCs=seq(1,length(Data@reductions[[ifelse("harmony"%in%names(Data@reductions),yes="harmony",no="pca")]]@stdev)))

pc.changes=diff(diff(ElbowpotData$stdev))
pc.changes=abs(pc.changes)
pc.changes=which(pc.changes>=mean(pc.changes))
ggplot(ElbowpotData,aes(x=PCs,y=stdev,label=PCs))+geom_point()+theme_bw()+geom_vline(xintercept = max(pc.changes)+2,color='darkred')+geom_vline(xintercept = params$npcs,color='green')


```

# Visualize the UMAP and TSNE {.tabset}

Before doing any clustering, let us first use tSNE and UMAP to see if the batch effects between samples are removed.

If you only have one sample in this analysis, then please just enjoy the beautiful tSNE and UMAP. 

## tSNE {.tabset}

```{r tSNE, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

Data=RunTSNE(Data,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+2,no=params$npcs)
,reduction = ifelse("harmony"%in%names(Data@reductions),
                   yes="harmony",
                   no="pca"))
```

### tSNE colored by sample

```{r tSNE colored by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "tsne")+NoLegend()
} else {
  DimPlot(Data,reduction = "tsne",group.by="sample")+NoLegend()

}
```

### tSNE colored by sample without batch effect correction

```{r tSNE without batch effect correction, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

  Temp=Data
  Temp=RunTSNE(Temp,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+2,no=params$npcs),reduction = "pca")
  DimPlot(Temp,reduction = "tsne",group.by="sample")+NoLegend()

```

### tSNE split by sample

```{r tSNE split by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "tsne")+NoLegend()
} else {
  DimPlot(Data,reduction = "tsne",split.by="sample",ncol=2)+NoLegend()
}
```

### tSNE split by sample without batch effect correction

```{r tSNE split by sample without batch effect correction, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

  DimPlot(Temp,reduction = "tsne",split.by="sample",ncol=2)+NoLegend()
  rm(Temp)

```

## UMAP {.tabset}

```{r umap, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

Data=RunUMAP(Data,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+2,no=params$npcs),reduction = ifelse("harmony"%in%names(Data@reductions),
                   yes="harmony",
                   no="pca"))
```

### UMAP colored by sample

```{r UMAP colored by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "umap")+NoLegend()
} else {
  DimPlot(Data,reduction = "umap",group.by="sample")+NoLegend()

}
```

### UMAP colored by sample without batch effect correction

```{r UMAP without batch effect correction, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}
  Temp=Data
  Temp=RunUMAP(Temp,dims = 1:(ifelse(params$npcs==0,yes=max(pc.changes)+2,no=params$npcs)),reduction = "pca")
  DimPlot(Temp,reduction = "umap",group.by="sample")+NoLegend()
```

### UMAP split by sample

```{r UMAP split by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "umap")+NoLegend()
} else {
  DimPlot(Data,reduction = "umap",split.by="sample",ncol=2)+NoLegend()
}
```

### UMAP split by sample without batch effect correction

```{r UMAP split by sample without batch effect correction, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

  DimPlot(Temp,reduction = "umap",split.by="sample",ncol=2)+NoLegend()
  rm(Temp)
  
```



## Note on tSNE and UMAP.

Both visualizations are widely used. Feel free to choose the one you like.

One thing to take in mind is that it is faster to generate UMAP reduction than to generate tSNE reduction.

# Clustering

## Building the nearest neighborhood graph

In order to cluster the cells, the shared nearest neighborhood graph of cells are constructed using the top principle components (default is 25).


```{r Build snn graph, error=FALSE, fig.height=15, fig.width=15, message=FALSE, warning=FALSE,results = FALSE}

Data=FindNeighbors(Data,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+2,no=params$npcs),reduction = ifelse("harmony"%in%names(Data@reductions),
                   yes="harmony",
                   no="pca"))



```


## Clustering {.tabset}

And then Graph Based Community Detection Algorithm is used to cluster the cells.

In order to select the best clustering resolution, the sc3 stability index is calculate for each resolution. The resolution with the highest mean sc3 stability index (marked by red line in the figure below).

```{r Clustering, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}

Data=FindClusters(Data,algorithm = params$algorithm,resolution = seq(params$maxRes,params$minRes,-0.1))

names=paste0(DefaultAssay(Data),"_snn_res.")
SC3_Stability=clustree(Data,prefix = names)
SC3_Stability.results=SC3_Stability$data
SC3_Stability.results=SC3_Stability.results[,c(names,"sc3_stability")]
colnames(SC3_Stability.results)[1]="resolution"
SC3_Stability.results.mean=aggregate(sc3_stability~resolution,SC3_Stability.results,mean)
colnames(SC3_Stability.results.mean)[2]="sc3_stability_mean"
Idents(Data)=paste0(DefaultAssay(Data),"_snn_res.",max(as.numeric(as.character(SC3_Stability.results.mean$resolution))[SC3_Stability.results.mean$sc3_stability_mean==max(SC3_Stability.results.mean$sc3_stability_mean)]))

Data$seurat_clusters=Idents(Data)

Cluster.distribution=data.frame(table(Data$seurat_clusters,Data$sample))
colnames(Cluster.distribution)=c("Cluster","Sample","CellNumber")



```

### Cluster stability assessment

```{r Cluster stability assessment, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}
ggplot(SC3_Stability.results,aes(x=resolution,y=sc3_stability))+geom_boxplot()+geom_line(data=SC3_Stability.results.mean,aes(x=resolution,y=sc3_stability_mean,group=1))+geom_vline(xintercept = SC3_Stability.results.mean$resolution[SC3_Stability.results.mean$sc3_stability_mean==max(SC3_Stability.results.mean$sc3_stability_mean)],color='red')
```

### Clustree assessment

This figure shows how the cells are assigned as the resolution changes. The color of the arrow shows the amount of cells going into the cluster in the next level and the direction of the arrow shows the identity of cluster that the cells are going to.

As the resolution increases, the arrows will start to appear "messy". This means that the clustering algorithm is having trouble assigning cells.

```{r Clustree assessment, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}
SC3_Stability
```

### Sample Distribution over Cluster
```{r Sample distribution, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}



ggplot(Cluster.distribution,aes(y=Cluster,x=CellNumber,fill=Sample))+geom_bar(stat="identity",position="fill")

```

### Cluster Distribution over Sample
```{r Cluster distribution, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}

Cluster.distribution=data.frame(table(Data$seurat_clusters,Data$sample))
colnames(Cluster.distribution)=c("Cluster","Sample","CellNumber")

ggplot(Cluster.distribution,aes(y=Sample,x=CellNumber,fill=Cluster))+geom_bar(stat="identity",position="fill")

```

### tSNE Visualization of the Cluster

```{r tSNE Visualization of the Cluster, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}
DimPlot(Data,reduction = "tsne",label = T)

```

### tSNE distributed by sample

```{r tSNE distributed by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "tsne")+NoLegend()
} else {
  DimPlot(Data,reduction = "tsne",split.by="sample",ncol=2)+NoLegend()
}
```

### UMAP Visualization of the Cluster

```{r UMAP Visualization of the Cluster, fig.width=15,fig.height=15,error=FALSE,warning=FALSE,message=FALSE,results=FALSE,echo=FALSE}
DimPlot(Data,reduction = "umap",label = T)

```

### UMAP distributed by sample

```{r UMAP distributed by sample, fig.width=10,fig.height=10,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

if (length(unique(Data$sample))==1){
DimPlot(Data,reduction = "umap")+NoLegend()
} else {
  DimPlot(Data,reduction = "umap",split.by="sample",ncol=2)+NoLegend()
}
```



## Cluster Results Quality Control {.tabset}

In this section the number of genes, UMIs, mitochondrial percentages and ribosomal percentages will be plotted by cluster. This step is to check whether the clustering results are significantly biased by the sequencing depth, sequencing coverage and cell viability.

However, researches have shown (insert reference here later) that number of genes, UMIs and mitochondrial contents will vary between cell types and sub-populations. 

### Violin Plots {.tabset}

#### number of genes per cluster

```{r number of genes per cluster v, fig.width=10,fig.height=10}

VlnPlot(Data,"nFeature_RNA",group.by="seurat_clusters",pt.size = 0)+NoLegend()

```

#### number of UMIs per cluster

```{r number of UMIs per cluster v, fig.width=10,fig.height=10}

VlnPlot(Data,"nCount_RNA",group.by="seurat_clusters",pt.size = 0)+NoLegend()

```

#### mitochondrial percentages per cluster

```{r mitochondrial percentages per cluster v, fig.width=10,fig.height=10}

VlnPlot(Data,"percent.mt",group.by="seurat_clusters",pt.size = 0)+NoLegend()

```

#### ribosomal percentages per cluster

```{r ribosomal percentages per cluster v, fig.width=10,fig.height=10}

VlnPlot(Data,"percent.ribo",group.by="seurat_clusters",pt.size = 0)+NoLegend()

```

### Ridge Plots {.tabset}

#### number of genes per cluster

```{r number of genes per cluster r, fig.width=10,fig.height=10}

RidgePlot(Data,"nFeature_RNA",group.by="seurat_clusters")+NoLegend()

```

#### number of UMIs per cluster

```{r number of UMIs per cluster r, fig.width=10,fig.height=10}

RidgePlot(Data,"nCount_RNA",group.by="seurat_clusters")+NoLegend()

```

#### mitochondrial percentages per cluster

```{r mitochondrial percentages per cluster r, fig.width=10,fig.height=10}

RidgePlot(Data,"percent.mt",group.by="seurat_clusters")+NoLegend()

```

#### ribosomal percentages per cluster

```{r ribosomal percentages per cluster r, fig.width=10,fig.height=10}

RidgePlot(Data,"percent.ribo",group.by="seurat_clusters")+NoLegend()

```


## Cluster Markers {.tabset}

Use differential expression analysis to find Gene markers for each cluster. These gene markers are very helpful in identifying Cell types.

```{r Find Cluster markers, fig.width=15,fig.height=20,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}

Data=NormalizeData(Data,assay = "RNA")

DefaultAssay(Data)="RNA"

Data.markers=FindAllMarkers(Data,only.pos = T)

#if ("cluster" %in% colnames(Data.markers)){
top10 = Data.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
#} else {
#	top10=NULL
#}
saveRDS(Data,"Final_Analysis.rds")

```

### Top gene markers for clusters

```{r Top gene markers for clusters, fig.width=15,fig.height=20,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}
#if (!is.null(top10)){
DT::datatable(top10,filter = "top",options = list(autoWidth = TRUE))
#}
```

### Heatmap of top gene markers for clusters

```{r heatmap of Top gene markers for clusters, fig.width=15,fig.height=20,error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}
#if (!is.null(top10)){
Vis=ScaleData(Data,features = top10$gene,assay = "RNA")
DoHeatmap(Vis, features = top10$gene,assay = "RNA") + NoLegend()
#}
```

EOF

open OUT, "> ClusterandMarker.rmd";
print OUT $script;
close OUT;

runCommand("Rscript -e 'rmarkdown::render(\\"ClusterandMarker.rmd\\",\\"html_document\\", output_file = \\"Final_Report.html\\",
params = list(SamplePath=\\"!{seurat_object}\\",minRes=as.numeric(!{minRes}),
maxRes=as.numeric(!{maxRes}),npcs=as.numeric(!{npcs})))'");

sub runCommand {
            my ($com) = @_;
            my $error = system($com);
            if   ($error) { die "Command failed: $error $com\\n"; }
            else          { print "Command successful: $com\\n"; }
          }

'''



}


process scRNA_Analysis_Module_seurat_to_sce {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /sce_obj.rds$/) "iSee_Apps/$filename"}
input:
 file seurat_object from g51_19_rdsFile10_g51_25

output:
 file "sce_obj.rds"  into g51_25_rdsFile00_g51_27

label 'scrna_seurat'

script:
"""
#!/usr/bin/env Rscript

library(Seurat)
library(SingleCellExperiment) 

seurat = readRDS("${seurat_object}")
sce = as.SingleCellExperiment(seurat)
saveRDS(sce, file='sce_obj.rds')
"""
}


process scRNA_Analysis_Module_launch_isee {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /launch_iSEE.R$/) "iSee_Apps_and_Script/$filename"}
input:
 file sce_object from g51_25_rdsFile00_g51_27

output:
 file 'launch_iSEE.R'  into g51_27_outputFileOut00


shell:

'''
#!/usr/bin/env perl

my $script = <<'EOF';

library(iSEE)

getPath <- function() {
    cmdArgs <- commandArgs(trailingOnly = FALSE)
    needle <- "--file="
    match <- grep(needle, cmdArgs)
    if (length(match) > 0) {
        path <- dirname(normalizePath(sub(needle, "", cmdArgs[match]))[1])
        return(path)
    } else {
        return(normalizePath(getwd()))
    }
}

path = normalizePath(paste0(getPath()))
sce_file = "!{sce_object}"

sce = readRDS(normalizePath(paste0(path, '/', sce_file)))
app = iSEE(sce)
options(shiny.host = "0.0.0.0", shiny.port = 8789)
shiny::runApp(app)

EOF

open OUT, ">launch_iSEE.R";
print OUT $script;
close OUT;

'''
}


process scRNA_Analysis_Module_Create_h5ad {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.h5ad$/) "H5AD_file/$filename"}
input:
 file seurat_obj from g51_19_rdsFile10_g51_22

output:
 file "*.h5ad"  into g51_22_h5_file00

label 'scrna_seurat'

script:
"""
#!/usr/bin/env Rscript

# libraries
library(Seurat)
library(SeuratDisk)

# read data
seurat_obj <- readRDS("${seurat_obj}")

for (var in colnames(seurat_obj@meta.data)) {
  if (is.factor(seurat_obj@meta.data[,var])) {
    seurat_obj@meta.data[,var]=as.character(seurat_obj@meta.data[,var])
  }
}

# save h5ad file
seu_name <- gsub(".rds","","${seurat_obj}")
SaveH5Seurat(seurat_obj, filename = paste0(seu_name,".h5Seurat"))
Convert(paste0(seu_name,".h5Seurat"), dest = "h5ad")
"""


}


workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
