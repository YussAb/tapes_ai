#!usr/bin/env python3
'''CLI help text and static lists for TAPES.'''

import sys


def help_message():
    class bcolors:
        HEADER = '\033[95m'
        OKBLUE = '\033[94m'
        OKGREEN = '\033[92m'
        WARNING = '\033[93m'
        FAIL = '\033[91m'
        ENDC = '\033[0m'
        BOLD = '\033[1m'
        UNDERLINE = '\033[4m'
        HIGHLIGHT = '\033[7m'
    if sys.stdout.isatty() and 'win' not in sys.platform:
        message = """
{high}---------------------------------------------------
TAPES : a Tool for Assessment and Prioritisation in
                    Exome Studies                  
---------------------------------------------------{end}

python tapes.py function --input --output --options

{blue}---EXAMPLES---{end}                              
python tapes.py {red}sort{end} -i /path/to/input_file.txt -o /path/to/output_folder/ --options

python tapes.py {red}analyse{end} -i /path/to/input_file.csv -o /path/to/output_file.csv --options

python tapes.py {red}decompose{end} -i /path/to/input_file.vcf -o /path/to/output_file.vcf --options

{blue}---Main Function---{end}
{red}sort{end}, {red}decompose{end}, {red}analyse{end}
                    Choose the main function: 
                    sort: use tapes to prioritise variants 
                    decompose: split complex VCF records into simple variants 
                    analyse: use an already analysed file to produce a specific report

{blue}---optional arguments---{end}
-h , --help           Show this help message and exit

-i , --input          Path of the input file annotated by VEP or a preprocessed CSV/TSV file

-o , --output         Path of the sorted output csv file or output folder

-e , --enrichr        Use --enrichr to analyse top mutations (>0.85 in Total
                      score) with EnrichR API. Default is
                      GO_Biological_Process_2018, see
                      http://amp.pharm.mssm.edu/Enrichr/#stats to see all
                      available databases

-d , --disease        Use the "Disease" Column to search for a specific term and
                      create a report, use quotes ' ' to use a multiple words term
                      (eg: "multiple sclerosis") Default = cancer

--BIG [BIG]           If the vcf is too big, exported file remove probably
                      benign variants before exporting

--by_sample           Create a report with the 5 top pathogenic variants per
                      sample 

--list                A txt file containing a list of refGene Genes symbols
                      or a string of refGenes Genes symbol in quotes

-a , --assembly [hg38 or hg19]
                      Name of the assembly, hg19 / hg38
                      Default is hg19

--ref_anno [refGene, knownGene or ensGene]
                      Genes format to use RefSeq 'refGene', ENSEMBL
                     'ensGene' or USCS 'knownGene default is refGene

--acmg                Use acmg preset databases / check presence of all
                      necessary annotations

--trio                Specify pedigree data for trio analysis as .txt file'
                      default is None

--kegg                Similar to --list. Indicate a kegg pathway and
                      tapes will return a spreasheet withgenes only
                      contained in that pathway

--cutoff              Select cutoff for BS1.Frequency for rare disease,
                      default is 0.005

--acmg_db             The location of the databases used to assign ACMG
                      criteria Default is the directory where tapes.py is
                      located

--tab                 Export in tab-separated values format instead of csv
                      format

--by_gene             Create a report with variants grouped by genes with
                      sample informations and gene burden.

-t , --threads        Numbers of threads / NOT OPTIMISED YET   

--pp2_percent         Threshold for PP2, considering PP2 positive if variant
                      is missense in a gene where more than the threshold
                      are pathogenic missense

--pp2_min             Number of minimum pathogenic missense variants in gene
                      to consider PP2

--bp1_percent         Threshold for BP1, considering BP1 positive if variant
                      is missense in a gene where less than the threshold
                      are pathogenic missense
    """.format(blue=bcolors.OKBLUE,
               green=bcolors.OKGREEN,
               red=bcolors.FAIL,
               end=bcolors.ENDC,
               head=bcolors.HEADER,
               high=bcolors.HIGHLIGHT)

    else:
        message = """
        ---------------------------------------------------
        TAPES : a Tool for Assessment and Prioritisation in
                          Exome Studies
        ---------------------------------------------------

        python tapes.py function --input --output --options

        ---EXAMPLES---                              
        python tapes.py sort -i /path/to/input_file.txt -o /path/to/output_folder/ --options

        python tapes.py analyse -i /path/to/input_file.csv -o /path/to/output_file.csv --options

        python tapes.py decompose -i /path/to/input_file.vcf -o /path/to/output_file.vcf --options

        ---Main Function---
        sort, decompose, analyse
                            Choose the main function: 
                            sort: use tapes to prioritise variants 
                            decompose: split complex VCF records into simple variants 
                            analyse: use an already analysed file to produce a specific report

        ---optional arguments---
        -h , --help           Show this help message and exit

        -i , --input          Path of the input file annotated by VEP or a preprocessed CSV/TSV file

        -o , --output         Path of the sorted output csv file or output folder

        -e , --enrichr        Use --enrichr to analyse top mutations (>0.85 in Total
                              score) with EnrichR API. Default is
                              GO_Biological_Process_2018, see
                              http://amp.pharm.mssm.edu/Enrichr/#stats to see all
                              available databases

        -d , --disease        Use the "Disease" Column to search for a specific term and
                              create a report, use quotes ' ' to use a multiple words term
                              (eg: "multiple sclerosis") Default = cancer

        --BIG [BIG]           If the vcf is too big, exported file remove probably
                              benign variants before exporting

        --by_sample           Create a report with the 5 top pathogenic variants per
                              sample 

        --list                A txt file containing a list of refGene Genes symbols
                              or a string of refGenes Genes symbol in quotes

        -a , --assembly [hg38 or hg19]
                              Name of the assembly, hg19 / hg38
                              Default is hg19

        --ref_anno [refGene, knownGene or ensGene]
                              Genes format to use RefSeq 'refGene', ENSEMBL
                             'ensGene' or USCS 'knownGene default is refGene

        --acmg                Use acmg preset databases / check presence of all
                              necessary annotations

        --trio                Specify pedigree data for trio analysis as .txt file'
                              default is None

        --kegg                Similar to --list. Indicate a kegg pathway and
                              tapes will return a spreasheet withgenes only
                              contained in that pathway

        --cutoff              Select cutoff for BS1.Frequency for rare disease,
                              default is 0.005

        --acmg_db             The location of the databases used to assign ACMG
                              criteria Default is the directory where tapes.py is
                              located

        --tab                 Export in tab-separated values format instead of csv
                              format

        --by_gene             Create a report with variants grouped by genes with
                              sample informations and gene burden.

        -t , --threads        Numbers of threads / NOT OPTIMISED YET   

        --pp2_percent         Threshold for PP2, considering PP2 positive if variant
                              is missense in a gene where more than the threshold
                              are pathogenic missense

        --pp2_min             Number of minimum pathogenic missense variants in gene
                              to consider PP2

        --bp1_percent         Threshold for BP1, considering BP1 positive if variant
                              is missense in a gene where less than the threshold
                              are pathogenic missense
            """
    return message


def flags():
    everything = [
        "TTN",
        "MUC16",
        "OBSCN",
        "AHNAK2",
        "SYNE1",
        "FLG",
        "MUC5B",
        "DNAH17",
        "PLEC",
        "DST",
        "SYNE2",
        "NEB",
        "HSPG2",
        "LAMA5",
        "AHNAK",
        "HMCN1",
        "USH2A",
        "DNAH11",
        "MACF1",
        "MUC17",
        "DNAH5",
        "GPR98",
        "FAT1",
        "PKD1",
        "MDN1",
        "RNF213",
        "RYR1",
        "DNAH2",
        "DNAH3",
        "DNAH8",
        "DNAH1",
        "DNAH9",
        "ABCA13",
        "APOB",
        "SRRM2",
        "CUBN",
        "SPTBN5",
        "PKHD1",
        "LRP2",
        "FBN3",
        "CDH23",
        "DNAH10",
        "FAT4",
        "RYR3",
        "PKHD1L1",
        "FAT2",
        "CSMD1",
        "PCNT",
        "COL6A3",
        "FRAS1",
        "FCGBP",
        "DNAH7",
        "RP1L1",
        "PCLO",
        "ZFHX3",
        "COL7A1",
        "LRP1B",
        "FAT3",
        "EPPK1",
        "VPS13C",
        "HRNR",
        "MKI67",
        "MYO15A",
        "STAB1",
        "ZAN",
        "UBR4",
        "VPS13B",
        "LAMA1",
        "XIRP2",
        "BSN",
        "KMT2C",
        "ALMS1",
        "CELSR1",
        "TG",
        "LAMA3",
        "DYNC2H1",
        "KMT2D",
        "BRCA2",
        "CMYA5",
        "SACS",
        "STAB2",
        "AKAP13",
        "UTRN",
        "VWF",
        "VPS13D",
        "ANK3",
        "FREM2",
        "PKD1L1",
        "LAMA2",
        "ABCA7",
        "LRP1",
        "ASPM",
        "MYOM2",
        "PDE4DIP",
        "TACC2",
        "MUC2",
        "TEP1",
        "HELZ2",
        "HERC2",
        "ABCA4"]
    return everything
