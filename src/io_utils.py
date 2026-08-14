#!usr/bin/env python3
'''Input, path, and lightweight CLI utilities for TAPES.'''

import gzip
import os
import sys
from datetime import datetime

import pandas as pd
from pandas import errors
from vcf_parser import VCFParser  # FROM https://github.com/moonso/vcf_parser


def tmp_stmp():
    return str(datetime.now())[:19] + '.....'


def open_csv_file(csv_file, acmg_db_path):
    soft_used = None
    if os.path.isfile(csv_file) and csv_file[-4:] == '.csv':
        try:
            dataframe = pd.read_csv(csv_file, low_memory=False)
            dataframe[['Start', 'End']] = dataframe[['Start', 'End']].astype(int)
            soft_used = 'vep'
        except errors.ParserError:
            tmp_file = csv_file+'_tmp.csv'
            print(tmp_stmp()+'Parser error, processing input file...', end="")
            with open(csv_file, 'r') as infile:
                with open(tmp_file, 'w') as outfile:
                    for line in infile.readlines():
                        nline = line.replace(', ', ' ')
                        outfile.write(nline)
            dataframe = pd.read_csv(tmp_file, low_memory=False)
            dataframe[['Start', 'End']] = dataframe[['Start', 'End']].astype(int)
            soft_used = 'vep'
            os.remove(tmp_file)
            print("Done")
        return dataframe, soft_used
    elif os.path.isfile(csv_file) and (csv_file.endswith('.vcf') or csv_file.endswith('.vcf.gz')):
        soft_used = check_which_soft_used(csv_file)
        if soft_used == 'vep':
            import src.vep_process as vp
            dataframe = vp.vep_process_vcf(csv_file, acmg_db_path)
            dataframe[['Start', 'End']] = dataframe[['Start', 'End']].astype(int)
        else:
            print('|| No VEP annotation found. Checked header for CSQ or ANN annotations. Exiting...')
            sys.exit(1)
        return dataframe, soft_used
    elif os.path.isfile(csv_file) and (os.path.isfile(csv_file) and csv_file[-4:] == '.txt' or os.path.isfile(csv_file) and csv_file[-4:] == '.tsv'):
        dataframe = pd.read_csv(csv_file, sep='\t', low_memory=False) # TODO maybechange that, header=0, engine='python',index_col=False)
        dataframe[['Start', 'End']] = dataframe[['Start', 'End']].astype(int)
        soft_used = 'vep'
        return dataframe, soft_used
    elif os.path.isfile(csv_file) is False:
        print('File does not exist')
        sys.exit(1)
    else:
        print('Could not open {}'.format(csv_file))
        sys.exit(1)


def check_if_data_already_processed(full_stuff):
    if 'Prediction_ACMG_tapes' in full_stuff.columns and 'Probability_Path' in full_stuff.columns:
        print('This file has already been processed by Tapes')
        sys.exit(0)
    else:
        pass
    return


def process_path(entered_path):  # takes relatives or absolute paths and transforms it into absolute path
    processed_path = os.path.abspath(entered_path)
    return processed_path


def replace_dash_by_dots(full_stuff):
    full_stuff['Ref'] = full_stuff['Ref'].replace("-", ".")
    full_stuff['Alt'] = full_stuff['Alt'].replace("-", ".")
    return full_stuff


def counting_number_of_samples(full_stuff):
    try:
        samps = []
        samp_df = full_stuff[['WT count', 'Het count', 'Hom count']]
        if samp_df.shape[0] > 20:
            for line in range(0, 20):
                values_of_line = samp_df.iloc[line].values
                values_of_line = list(map(int, values_of_line))
                samps.append(sum(values_of_line))
            num_of_samps = max(samps)
        else:
            for line in range(0, 1):
                values_of_line = samp_df.iloc[line].values
                samps.append(sum(values_of_line))
            num_of_samps = max(samps)
        print(tmp_stmp()+'{} samples found'.format(num_of_samps))
        return num_of_samps
    except KeyError:
        print('|| No sample data found')
        num_of_samps = 1
        return num_of_samps


def decompose_vcf(vcf_input, decomposed_vcf_output):
    try:
        my_parser = VCFParser(infile=vcf_input, split_variants=True, check_info=True)

        with open(decomposed_vcf_output, 'w') as outfile:
            for line in my_parser.metadata.print_header():
                outfile.write(line + '\n')
            for variant in my_parser:
                outfile.write('\t'.join([variant[head] for head in my_parser.header]))
                outfile.write('\n')
    except ModuleNotFoundError:
        print('|| Cannot decompose vcf, please install vcf_parser'
              'try : pip install vcf_parser')
    return


def reference_used(full_stuff):
    try:
        filter_col = [col for col in full_stuff if col.startswith(('Gene.', 'GeneDetail.'))]
        if filter_col[0].split('.')[1] == filter_col[1].split('.')[1]:
            ref_used = filter_col[0].split('.')[1]
            print(tmp_stmp()+'Gene annotation : '+ref_used)
        else:
            print('Could not determine annotation used, exiting...')
            sys.exit(1)
    except IndexError:
        fest_col = full_stuff['Feature']
        if fest_col[0].startswith('NM_'):
            ref_used = 'refGene'
            print(tmp_stmp() + 'Gene annotation : ' + ref_used)
        elif fest_col[0].startswith('ENST'):
            ref_used = 'ensGene'
            print(tmp_stmp() + 'Gene annotation : ' + ref_used)
        elif fest_col[0].startswith('uc0'):
            ref_used = 'knownGene'
            print(tmp_stmp() + 'Gene annotation : ' + ref_used)
        else:
            print('Could not determine annotation used, exiting...')
            sys.exit(1)
    return ref_used


def check_acmg_tag_requirement(full_table, ref_anno):
    required_annotations = [
        'Func.{}'.format(ref_anno),
        'Gene.{}'.format(ref_anno),
        'GeneDetail.{}'.format(ref_anno),
        'ExonicFunc.{}'.format(ref_anno),
        'AAChange.{}'.format(ref_anno),
        'pLi.{}'.format(ref_anno),
        'pRec.{}'.format(ref_anno),
        'pNull.{}'.format(ref_anno),
        'CLNSIG',
        'Interpro_domain',
        'dbscSNV_ADA_SCORE',
        'dbscSNV_RF_SCORE',
        'gnomAD_genome_ALL',
        "SIFT_score",
        'LRT_pred',
        'MutationTaster_pred',
        'MutationAssessor_pred',
        'FATHMM_pred',
        'PROVEAN_score',
        'MetaSVM_pred',
        'MetaLR_pred',
        'M-CAP_pred',
        'fathmm-MKL_coding_pred',
        'GenoCanyon_score',
        'GERP++_RS'
    ]

    if set(required_annotations) <= set(list(full_table.columns)) and ('ExAC_ALL' in list(full_table.columns) or
                                                                       'gnomAD_exome_ALL' in list(full_table.columns)):
        print(tmp_stmp()+'All required annotations found...')

    else:
        print(tmp_stmp()+'All required annotations not found. '
                         'Try to remove the --acmg tag\n'
                         +tmp_stmp()+'EXITING')
        sys.exit()


def output_type(output_arg):
    if output_arg[-1] == '/':
        if os.path.isdir(output_arg) and len(os.listdir(output_arg)) > 0:
            print(tmp_stmp()+'This directory already exists and is not empty, exiting...')
            sys.exit(1)
        elif os.path.isdir(output_arg) and len(os.listdir(output_arg)) == 0:
            print(tmp_stmp()+'Output type: FOLDER')
            return 'directory'
        elif os.path.isdir(output_arg) is False:
            print(tmp_stmp()+'Output type: FOLDER')
            os.makedirs(output_arg)
            return 'directory'
    elif output_arg[-1] == '\\':
        if os.path.isdir(output_arg) and len(os.listdir(output_arg)) > 0:
            print(tmp_stmp()+'This directory already exists and is not empty, exiting...')
            sys.exit(1)
        elif os.path.isdir(output_arg) and len(os.listdir(output_arg)) == 0:
            print(tmp_stmp()+'Output type: FOLDER')
            return 'directory'
        elif os.path.isdir(output_arg) is False:
            print(tmp_stmp()+'Output type: FOLDER')
            os.makedirs(output_arg)
            return 'directory'
    elif output_arg[-4:] == '.csv':
        print(tmp_stmp()+'Output type: CSV + XLSX')
        return 'csv'
    elif output_arg[-4:] == '.txt' or output_arg[-4:] == '.tsv':
        print(tmp_stmp()+'Output type: TXT/TSV + XLSX')
        return 'txt'
    else:
        print(tmp_stmp()+'Could not determine output type. Exiting...')
        sys.exit(1)


def process_df_for_trio(tup_databases, full_stuff):
    list_healthy = []
    list_affected = []

    for key, value in tup_databases[12].items():
        list_healthy.append(tup_databases[12][key]['m'])
        list_healthy.append(tup_databases[12][key]['f'])
        list_affected.append(tup_databases[12][key]['o'])

    list_healthy = list(set(list_healthy))
    list_affected = list(set(list_affected))

    for affected in list_affected:
        if affected in list_healthy:
            list_healthy.remove(affected)

    healthy_df = full_stuff[list_healthy]
    full_stuff.drop(list_healthy, axis=1, inplace=True)
    full_stuff.drop(['WT count', 'Het count', 'Hom count'], axis=1, inplace=True)

    hom_list = []
    het_list = []
    norm_list = []

    for line in range(0, full_stuff.shape[0]):
        values_of_line = full_stuff.iloc[line].values
        hom_count = 0
        het_count = 0
        normal_count = 0
        for i in values_of_line:
            if i in ["1/1", "2/2", "1|1", "2|2", '1/2', '1|2', '2|1']:
                hom_count = hom_count + 1
            elif i in ['0/1', '0/2', '0|1', '0|2', '1|0', '2|0']:
                het_count = het_count + 1
            elif i == '0/0' or i == '0|0':
                normal_count = normal_count + 1
        hom_list.append(hom_count)
        het_list.append(het_count)
        norm_list.append(normal_count)

    norm_in_df = pd.Series(norm_list)
    het_in_df = pd.Series(het_list)
    hom_in_df = pd.Series(hom_list)

    full_stuff['WT count'] = norm_in_df.values
    full_stuff['Het count'] = het_in_df.values
    full_stuff['Hom count'] = hom_in_df.values

    full_stuff = pd.concat([full_stuff, healthy_df], axis=1, sort=False)
    return full_stuff, list_healthy


def check_which_soft_used(vcf_input):
    soft_used = None
    open_func = gzip.open if vcf_input.endswith('.gz') else open
    with open_func(vcf_input, 'rt') as input_vcf:
        for line in input_vcf.readlines():
            if line.startswith('##'):
                if "ID=CSQ," in line:
                    soft_used = 'vep'
                    break
            else:
                break
    return soft_used
