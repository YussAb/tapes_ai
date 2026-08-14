#!usr/bin/env python3
'''
    Name: tapes.py
    Author: Alexandre Xavier
    Version; 0.1
    Contact: alexandre.xavier@uon.edu.au
    Python Version: 3.x
    from https://github.com/a-xavier/tapes
    Licence: MIT
'''
import subprocess
import sys
import os
import requests
import json
from xlsxwriter import utility
from numpy import ceil
import gzip
from math import sqrt, log1p, exp
from datetime import datetime
from vcf_parser import VCFParser  # FROM https://github.com/moonso/vcf_parser
import pandas as pd
from pandas import errors
from scipy.stats import fisher_exact
import matplotlib
matplotlib.use('Agg')
from difflib import get_close_matches
if 'win' not in sys.platform:
    from pysam import VariantFile


def tmp_stmp():
    return str(datetime.now())[:19] + '.....'


def add_list_to_df(full_table, user_list, name_of_column):
    user_list_in_df = pd.Series(user_list)  # transform the vector in pandas series
    full_table[name_of_column] = user_list_in_df.values
    return full_table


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


def seg_dup_check(full_stuff):
    # THEN LET's FILTER OUT SEGMENTAL DUPLICATION

    superdup_string = full_stuff['genomicSuperDups']
    superdup_contrib = []

    for superdup_pred in superdup_string:
        if 'Score=' in superdup_pred:
            superdup_contrib.append(-250)
        else:
            superdup_contrib.append(0)

    superdup_in_df = pd.Series(superdup_contrib)
    full_stuff['Genomic_SuperDup_Coef'] = superdup_in_df.values

    return full_stuff


def sort_by_pathogenicity(export_dataframe):
    path_df = export_dataframe.loc[export_dataframe['Prediction_ACMG_tapes'] == 'Pathogenic'].sort_values(
        by=['Probability_Path'], ascending=False)

    like_path_df = export_dataframe.loc[
        export_dataframe['Prediction_ACMG_tapes'] == 'Likely Pathogenic'].sort_values(by=['Probability_Path'],
                                                                                         ascending=False)

    VUS_df = export_dataframe.loc[export_dataframe['Prediction_ACMG_tapes'] == 'VUS'].sort_values(
        by=['Probability_Path'], ascending=False)

    like_ben_df = export_dataframe.loc[export_dataframe['Prediction_ACMG_tapes'] == 'Likely Benign'].sort_values(
        by=['Probability_Path'], ascending=False)

    ben_df = export_dataframe.loc[
        export_dataframe['Prediction_ACMG_tapes'].isin(['Benign', 'Benign auto'])].sort_values(
        by=['Probability_Path'], ascending=False)

    frames = [path_df, like_path_df, VUS_df, like_ben_df, ben_df]
    final_df = pd.concat(frames)

    return final_df


def export_sorted_csv(export_dataframe, export_filepath, tab_flag):
    if tab_flag is True or export_filepath[-4:] == '.txt' or export_filepath[-4:] == '.tsv':
        separator = '\t'
    else:
        separator = ','
    export_dataframe.to_csv(path_or_buf=export_filepath, index=False, sep=separator)
    return


def process_path(entered_path):  # takes relatives or absolute paths and transforms it into absolute path
    processed_path = os.path.abspath(entered_path)
    return processed_path


def check_proportion_of_transcripts_affected(full_table, acmg_db_path, ref_anno):
    transcript_file = os.path.join(os.path.join(process_path(acmg_db_path), 'acmg_db'),
                                   'transcripts_per_genes.txt')

    # Create dictionary with number of transcripts per genes with gene names as key
    with open(transcript_file, 'r') as file:
        transcript_dict = {}
        for line in file.readlines():
            if 'number_of_transcripts' in line:
                pass  # Skip header
            else:
                gene = line.split('\t')[0]
                number_temp = line.split('\t')[1]
                number = number_temp.replace('\n', '')
                transcript_dict[gene] = int(number)
    ordered_list = []

    gene_series = full_table['Gene.{}'.format(ref_anno)]

    # Make list for number of trancripts actually affected using NM reference sequence
    transcript_affected_list = []
    transcripts_affected = full_table['AAChange.{}'.format(ref_anno)]
    for line in transcripts_affected:
        count = line.count('NM_')
        transcript_affected_list.append(count)

    # Make list of number of transcript per gene present
    for gene in gene_series:
        try:
            sep = ';'
            gene_name_split = gene.split(sep, 1)[0]
            ordered_list.append(transcript_dict[gene_name_split])
        except KeyError:
            ordered_list.append('Nan')  # gene not found in dictionary

    proportional_tuple = list(zip(transcript_affected_list, ordered_list))

    # now do the thang and calculate proportion

    transcripts_affected_contrib = []

    for affect, total in proportional_tuple:
        try:

            if affect / total > 1:
                transcripts_affected_contrib.append(5)
            elif affect / total >= 0.66:
                transcripts_affected_contrib.append(5)
            elif affect / total > 0:
                transcripts_affected_contrib.append(-5)
            elif affect / total == 0:
                transcripts_affected_contrib.append(0)
        except TypeError:
            transcripts_affected_contrib.append(0)

    transcript_proportion_in_df = pd.Series(transcripts_affected_contrib)
    print(transcript_proportion_in_df)
    full_table['Transcripts_proportion_Coef'] = transcript_proportion_in_df.values

    return full_table


def pathway_analysis(full_table, path_db, ref_anno):
    try:
        global pathway_db_used
        pathway_db_used = path_db

        print('|| Using EnrichR to do pathway analysis with {}'.format(pathway_db_used))

        full_table = full_table[full_table["Probability_Path"] >= 0.80]
        gene_name_list = set(list(full_table["Gene.{}".format(ref_anno)]))

        if len(gene_name_list) <= 0:
            print('|| No Potentially Pathogenic variants detected, skipping EnrichR analysis...')
            return

        ENRICHR_URL = 'http://amp.pharm.mssm.edu/Enrichr/addList'
        genes_str = '\n'.join(gene_name_list)
        description = 'Tapes gene list'
        payload = {
            'list': (None, genes_str),
            'description': (None, description)
        }

        response = requests.post(ENRICHR_URL, files=payload)
        if not response.ok:
            print('Error analyzing gene list: Upload failed')
            return

        data_enrichr = json.loads(response.text)

        ENRICHR_URL = 'http://amp.pharm.mssm.edu/Enrichr/enrich'
        query_string = '?userListId=%s&backgroundType=%s'
        user_list_id = data_enrichr['userListId']
        gene_set_library = pathway_db_used
        response = requests.get(
            ENRICHR_URL + query_string % (user_list_id, gene_set_library)
        )
        if not response.ok:
            print('Error fetching enrichment results: Analysis failed')
            return

        data_res = json.loads(response.text)
        data_res = data_res[pathway_db_used][0:11]

        global pathways_results
        pathways_results = pd.DataFrame.from_dict(data_res)
        column_names = ["Rank", "Name", "P-value", "Z-score", "Combined score", "Genes", "Adjusted p-value", "7", "8"]
        pathways_results.columns = column_names
        pathways_results = pathways_results[["Name", "P-value", "Z-score", "Combined score", "Genes", "Adjusted p-value"]]
        pathways_results.sort_values(by='Adjusted p-value', ascending=True)
    except TimeoutError:
        print('|| EnrichR : TimeoutError')
    return


def create_cancer_dataframe(full_stuff, disease, ref_anno):
    global cancer_df
    global disease_name
    disease_name = disease
    print("|| Creating {}-genes only spreadsheet".format(disease_name))
    cancer_df = full_stuff[full_stuff["Disease_description.{}".format(ref_anno)].str.contains(disease)]
    return


def individual_reports(full_stuff, ref_anno):
    global df_list
    full_stuff = full_stuff[full_stuff['Probability_Path'] >= 0.85]
    column_sample_list = []
    df_list = []

    for column in full_stuff.columns:
        if ('0/0' and "0/1") in list(full_stuff[column]):
            column_sample_list.append(column)

    for sample in column_sample_list:
        hom_for_samp = full_stuff.loc[full_stuff[sample] == '1/1']
        het_for_samp = full_stuff.loc[full_stuff[sample] == '0/1']
        all_for_samp = pd.concat([hom_for_samp, het_for_samp])
        all_for_samp = all_for_samp.sort_values(by='Probability_Path', ascending=False).head(5)
        all_for_samp_tuple = (sample, all_for_samp)
        df_list.append(all_for_samp_tuple)
    return


def export_to_formatted_xlsx(full_stuff, output_file, number_of_samples, ref_anno):
    print(tmp_stmp()+"Writing xlsx file...")
    number_of_rows = str(int(full_stuff.shape[0]) + 1)
    number_of_columns = int(full_stuff.shape[1]) + 1

    # IF THERE IS SAMPLE DATA
    # Find starting column of sample data
    try:
        print("|| Found sample data, proceeding accordingly...")
        column_sample_start = utility.xl_col_to_name(full_stuff.columns.get_loc('FORMAT') + 1)
        column_sample_stop = utility.xl_col_to_name(full_stuff.columns.get_loc('FORMAT') + 1 + number_of_samples)
    except KeyError:
        print("|| No Sample genotyping data, continuing without...")

    # Name of the column where our own annotation stops (NAME OF THE TOTAL COLUMN)
    col_total = utility.xl_col_to_name(number_of_columns - 2)
    col_prob = utility.xl_col_to_name(full_stuff.columns.get_loc('Probability_Path'))

    total_range = col_prob+"2:"+col_prob+str(full_stuff.shape[0]+1)

    # Start working with pandas and xlsxwriter
    writer = pd.ExcelWriter(output_file, engine='xlsxwriter')  # create the writer pandas to excel
    full_stuff.to_excel(writer, sheet_name='Data', index=False) # pd.dataframe to excel without index

    workbook = writer.book    # Create Workbook
    worksheet = writer.sheets['Data']   # Create Worksheet

    # DO conditional formating of the coef data and total


    worksheet.conditional_format(total_range, {'type': '2_color_scale',
                                             'min_color': "#89FE14",
                                             'max_color': "#F26243",
                                             'mid_type': "num"})

    col_name_to_hide = utility.xl_col_to_name(full_stuff.columns.get_loc('BA_1_contrib'))

    try:
        column_to_hide_with_sample = utility.xl_col_to_name(full_stuff.columns.get_loc('FORMAT'))
        worksheet.set_column('I:' + column_sample_stop, None, None, {'hidden': True})  # HIDE MOST COLUMNS
    except (UnboundLocalError, KeyError):
        worksheet.set_column('I:' + col_name_to_hide, None, None, {'hidden': True})  # HIDE MOST COLUMNS



    # ADD A 2ND SHEET FOR GRAPHS (TODO ADD MORE GRAPHS)
    wot_wot = full_stuff['Func.{}'.format(ref_anno)].value_counts()
    number_of_types = str(int(wot_wot.shape[0])+1)
    wot_wot.to_excel(writer, sheet_name='Charts')
    worksheet_chart = writer.sheets['Charts']

    # CHART 1
    chart_location = workbook.add_chart({'type': 'column'})
    chart_location.add_series({'values': '=Charts!$B$2:$B$'+number_of_types,
                               'categories': '=Charts!$A$2:$A$'+number_of_types,
                               'name':       '=Charts!$B$1'
                               })
    chart_location.set_y_axis({'name': 'Number of Variants'})
    chart_location.set_x_axis({'name': 'Genomic location'})
    worksheet_chart.insert_chart('D2', chart_location)
    chart_location.set_size({'width': 720, 'height': 576})

    # TRY CYTOBAND GRAPH
    try:
        path_cyto = full_stuff.loc[full_stuff['Prediction_ACMG_tapes'].isin(['Pathogenic', 'Likely Pathogenic'])]
        cyto_series = path_cyto['cytoBand'].value_counts()
        cyto_series.to_excel(writer, sheet_name='Charts', startrow=31, startcol=0, index=True)
        number_of_cyto = str(int(cyto_series.shape[0]) + 1)

        chart_cyto= workbook.add_chart({'type': 'column'})
        chart_cyto.add_series({'values': '=Charts!$B$33:$B$' + number_of_cyto,
                                   'categories': '=Charts!$A$33:$A$' + number_of_cyto,
                                   'name': '=Charts!$B$32'
                                   })
        chart_cyto.set_y_axis({'name': 'Number of Path/L_Path Variants'})
        chart_cyto.set_x_axis({'name': 'Genomic location'})
        worksheet_chart.insert_chart('D31', chart_cyto)
        chart_cyto.set_size({'width': 720, 'height': 576})
    except KeyError:
        pass

    # ADD A 3rd spreadsheet fo pathway analysipathways_resultss

    try:
        pathways_results.to_excel(writer, sheet_name=pathway_db_used, index=False)
        worksheet_pathways = writer.sheets[pathway_db_used]
    except NameError:
        pass

    # ADD 4th spreadsheet if cancer flag
    try:
        cancer_df.to_excel(writer, sheet_name=disease_name, index=False)
        worksheet_cancer = writer.sheets[disease_name]

        worksheet_cancer.conditional_format(total_range, {'type': '2_color_scale',
                                                   'min_color': "#89FE14",
                                                   'max_color': "#F26243",
                                                   'mid_type': "num"})
    except NameError:
        pass
    # ADD 5th spreadsheet to do individual report for each sample
    try:
        df_list
        col_minus_one = utility.xl_col_to_name(full_stuff.columns.get_loc('Probability_Path') - 1)
        print("|| Writing per sample 5 most pathigenic genes spreadsheet...")
        worksheet_sample = workbook.add_worksheet('Samples')
        writer.sheets['Samples'] = worksheet_sample
        bold = workbook.add_format({'bold': True})

        x_row = 1
        y_eow = 1
        for sample, df in df_list:
            worksheet_sample.write('A'+str(y_eow), sample, bold)
            df.to_excel(writer, sheet_name='Samples', startrow=x_row, startcol=0, index=False)
            x_row = x_row + 7
            y_eow = y_eow + 7
        worksheet_sample.set_column('Q:' + col_minus_one, None, None, {'hidden': True})
    except NameError:
        pass

    # ADD 5.5th spreadsheet to do per-gene report

    try:
        whole
        print("|| Writing per_genes spreadsheet...")
        worksheet_genes = workbook.add_worksheet('Per-Gene')
        writer.sheets['Per-Gene'] = worksheet_genes
        bold = workbook.add_format({'bold': True})
        x_row = 1
        y_eow = 1
        for tup in whole:
            if tup[6] is True:
                worksheet_genes.write('A'+str(y_eow), tup[0], bold)
                worksheet_genes.write('B' + str(y_eow), tup[3], bold)
                worksheet_genes.write('C' + str(y_eow), "FLAGS GENE", bold)
            elif int(tup[4]) > 250000:
                worksheet_genes.write('A'+str(y_eow), tup[0], bold)
                worksheet_genes.write('B' + str(y_eow), tup[3], bold)
                worksheet_genes.write('C' + str(y_eow), "LONG GENE", bold)
            elif tup[5] is True:
                worksheet_genes.write('A'+str(y_eow), tup[0], bold)
                worksheet_genes.write('B' + str(y_eow), tup[3], bold)
                worksheet_genes.write('C' + str(y_eow), "SAMPLE NUMBER WARNING", bold)
            else:
                worksheet_genes.write('A' + str(y_eow), tup[0], bold)
                worksheet_genes.write('B' + str(y_eow), tup[3], bold)
            tup[1].to_excel(writer, sheet_name='Per-Gene', startrow=x_row, startcol=0, index=False)
            x_row = x_row + tup[1].shape[0]+ 2
            y_eow = y_eow + tup[1].shape[0] +2
    except NameError:
        pass

    # ADD 6th spreadsheet to show user list of genes
    try:
        list_of_genes_df
        print('|| Writing user gene-list spreadsheet...')
        worksheet_list = workbook.add_worksheet('Gene List')
        writer.sheets['Gene List'] = worksheet_list
        list_of_genes_df.to_excel(writer, sheet_name='Gene List')
    except NameError:
        pass

    # ADD 7th spreadsheet to show keeg pathway reverse search
    try:
        kegg_df
        print("|| Writing spreadsheet for {}...".format(name_of_pathway_to_report))
        worksheet_kegg = workbook.add_worksheet(name_of_pathway_to_report)
        writer.sheets[name_of_pathway_to_report] = worksheet_kegg
        kegg_df.to_excel(writer, sheet_name=name_of_pathway_to_report)
    except (NameError, UnboundLocalError) as e:
        pass
    # SAVES THE EXCEL FILE
    writer.save()
    return


def check_for_acmg_databases(acmg_db_path):
    acmg_db_path = process_path(acmg_db_path)
    list_of_db = [
        'BS2_hom_het.hg19',
        'BS2_hom_het.hg38',
        'BS2_rec_dom_ad.txt',
        'clinvar.PS1.hg19.txt',
        'clinvar.PS1.hg38.txt',
        'final_PVS1.txt',
        'PM1_domains_with_benigns.hg19',
        'PM1_domains_with_benigns.hg38',
        'PP2_BP1.txt',
        'PS4.variants.hg19',
        'PS4.variants.hg38',
        'REK_canon.hg19',
        'REK_canon.hg38',
        'repeat_dict.hg19.gz',
        'repeat_dict.hg38.gz',
        'transcripts_per_genes.txt'
    ]
    if os.path.isdir(acmg_db_path):
        for db_file in list_of_db:
            if os.path.isfile(os.path.join(acmg_db_path, db_file)):
                pass
            else:
                print('{} is missing, please download it from https://github.com/a-xavier/tapes'.format(db_file))
                sys.exit(1)
        print(tmp_stmp()+'All acmg_db files found')
    else:
        print("|| 'acmg_db' folder not found at {}, exiting...".format(acmg_db_path))
        sys.exit(1)


def find_list_of_genes(full_stuff, list_of_genes, ref_anno):
    global list_of_genes_df
    list_of_genes_df = full_stuff[full_stuff['Gene.{}'.format(ref_anno)].isin(list_of_genes)]
    return


def reg_anno():
    return ['genomicSuperDups', 'wgRna', 'cytoBand', 'tfbsConsSites', 'targetScanS', 'dgvMerged', 'gwasCatalog', 'phastConsElements46way']


def db_type_bank(): # as of 21-11-1018
    gene_base = [
        'refGene', 'knownGene', 'ensGene'
    ]

    filter_base = [
        'abraom',
        'AFR.sites.2012_04', 'ALL.sites.2010_11', 'ALL.sites.2011_05', 'ALL.sites.2012_02', 'ALL.sites.2012_04',
        'AMR.sites.2012_04', 'ASN.sites.2012_04', 'avgwas_20150121',
        'avsift',
        'avsnp138',
        'avsnp142',
        'avsnp144',
        'avsnp147',
        'avsnp150',
        'cadd13gt10',
        'cadd13gt20',
        'cadd13',
        'caddgt10',
        'caddgt20',
        'caddindel',
        'cadd',
        'cg46',
        'cg69',
        'clinvar_20130905',
        'clinvar_20131105',
        'clinvar_20140211',
        'clinvar_20140303',
        'clinvar_20140702',
        'clinvar_20140902',
        'clinvar_20140929',
        'clinvar_20150330',
        'clinvar_20150629',
        'clinvar_20151201',
        'clinvar_20160302',
        'clinvar_20161128',
        'clinvar_20170130',
        'clinvar_20170501',
        'clinvar_20170905',
        'clinvar_20180603',
        'cosmic64',
        'cosmic65',
        'cosmic67',
        'cosmic67wgs',
        'cosmic68',
        'cosmic68wgs',
        'cosmic70',
        'dann',
        'dbnsfp30a',
        'dbnsfp31a_interpro',
        'dbnsfp33a',
        'dbscsnv11',
        'eigen',
        'esp5400_aa',
        'esp5400_all',
        'esp5400_ea',
        'esp6500_aa',
        'esp6500_all',
        'esp6500_ea',
        'esp6500si_aa',
        'esp6500si_all',
        'esp6500si_ea',
        'esp6500siv2_aa',
        'esp6500siv2_all',
        'esp6500siv2_ea',
        'EUR.sites.2012_04',
        'exac01',
        'exac02',
        'exac03nonpsych',
        'exac03nontcga',
        'exac03',
        'fathmm',
        'gerp++elem',
        'gerp++gt2',
        'gerp++',
        'gme',
        'gnomad_exome',
        'gnomad_genome',
        'gwava',
        'hrcr1',
        'icgc21',
        'intervar_20170202',
        'intervar_20180118',
        'kaviar_20150923',
        'kgXref',
        'ljb23_fathmm',
        'ljb23_gerp++',
        'ljb23_lrt',
        'ljb23_ma',
        'ljb23_metalr',
        'ljb23_metasvm',
        'ljb23_mt',
        'ljb23_phylop',
        'ljb23_pp2hdiv',
        'ljb23_pp2hvar',
        'ljb23_sift',
        'ljb23_siphy',
        'ljb26_all',
        'ljb26_cadd',
        'ljb26_fathmm',
        'ljb26_gerp++',
        'ljb26_lrt',
        'ljb26_ma',
        'ljb26_metalr',
        'ljb26_metasvm',
        'ljb26_mt',
        'ljb26_phylop100way_vertebrate',
        'ljb26_phylop46way_placental',
        'ljb26_pp2hdiv',
        'ljb26_pp2hvar',
        'ljb26_sift',
        'ljb26_siphy',
        'ljb26_vest',
        'ljb2_fathmm',
        'ljb2_gerp++',
        'ljb2_lrt',
        'ljb2_ma',
        'ljb2_mt',
        'ljb2_phylop',
        'ljb2_pp2hdiv',
        'ljb2_pp2hvar',
        'ljb2_sift',
        'ljb2_siphy',
        'ljb_gerp++',
        'ljb_lrt',
        'ljb_mt',
        'ljb_phylop',
        'ljb_pp2',
        'ljb_sift',
        'mcap',
        'mitimpact24',
        'mitimpact2',
        'nci60',
        'popfreq_all_20150413',
        'popfreq_max_20150413',
        'refLink',
        'regsnpintron',
        'revel',
        'snp129NonFlagged',
        'snp129',
        'snp130NonFlagged',
        'snp130',
        'snp131NonFlagged',
        'snp131',
        'snp132NonFlagged',
        'snp132',
        'snp135NonFlagged',
        'snp135',
        'snp137NonFlagged',
        'snp137',
        'snp138NonFlagged',
        'snp138',
        'snp142',
        '1000g2010nov',
        '1000g2011may',
        '1000g2012apr',
        '1000g2012feb',
        '1000g2014aug',
        '1000g2014oct',
        '1000g2014sep',
        '1000g2015aug',
        'spidex'
    ]

    region_base = reg_anno()

    gene_based_tup = []
    for db in gene_base:
        gene_based_tup.append((db, 'gx'))

    filter_based_tup = []
    for db in filter_base:
        filter_based_tup.append((db, 'f'))

    region_based_tup = []
    for db in region_base:
        region_based_tup.append((db, 'r'))

    all_list_db_type = gene_based_tup + filter_based_tup + region_based_tup
    all_list_db_type_dict = dict(all_list_db_type)
    return all_list_db_type_dict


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


def open_file_in_os(path):
    subprocess.call(('xdg-open', path))
    return


def kegg_inverted_patway(name_of_pathway, full_stuff, ref_anno, acmg_db_path):
    with open(os.path.join(acmg_db_path, 'kegg_dict.json'), "r") as dj:
        kegg_dict = json.load(dj)
    list_of_keys = [x for x in kegg_dict]
    global name_of_pathway_to_report
    name_of_pathway_to_report = name_of_pathway
    lower = name_of_pathway.lower()
    try:
        lower = get_close_matches(lower, list_of_keys, cutoff=0.7)[0]
        name_of_pathway_to_report = lower
        gene_kegg_list = kegg_dict[lower]
        global kegg_df
        kegg_df = full_stuff.loc[full_stuff['Gene.{}'.format(ref_anno)].isin(gene_kegg_list)]
    except KeyError:
        print(tmp_stmp()+'{} is not a usable KEGG pathway, Skipping...'.format(name_of_pathway_to_report))
    return


def chr_num():
    return ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13','14','15', '16', '17', '18', '19', '20',
            '21', '22', 'X', 'Y', 'M']


def calculate_probability(dataframe_acmg):
    PVS = dataframe_acmg['PVS1_contrib']
    PS = dataframe_acmg['PS1_contrib'] + dataframe_acmg['PS2_contrib_merged'] + dataframe_acmg['PS3_contrib'] + dataframe_acmg['PS4_contrib']
    PM = dataframe_acmg['PM1_contrib'] + dataframe_acmg['PM2_contrib'] + dataframe_acmg['PM4_contrib'] + dataframe_acmg['PM5_contrib']
    PP = dataframe_acmg['PP2_contrib'] + dataframe_acmg['PP3_contrib'] + dataframe_acmg['PP5_contrib']
    BS = dataframe_acmg['BS1_contrib'] + dataframe_acmg['BS2_contrib'] + dataframe_acmg['BS3_contrib']
    BP = dataframe_acmg['BP1_contrib'] + dataframe_acmg['BP3_contrib'] + dataframe_acmg['BP4_contrib'] + dataframe_acmg['BP6_contrib'] + dataframe_acmg['BP7_contrib']
    BA1 = dataframe_acmg['BA_1_contrib']

    pc = 0.10 # Prior C
    X = 2
    probability_list = []
    for pvs, ps, pm, pp, bs, bp, ba1 in zip(PVS, PS, PM, PP, BS, BP, BA1):
        if ba1 != 1:
            odds_path = 350**((pp/(X**3)) + (pm/X**2) + (ps/X) + (pvs/1) - (bp/X**3) - (bs/X)) # ODDs pathogenicity equation

            proba = (odds_path * pc) / (((odds_path - 1) * pc) +1)  # Probability equation

            probability_list.append(float("%.4f" % proba))  # 4 significant digits
        elif ba1 == 1:
            probability_list.append(0)

    prediction_list= []
    for pvs, ps, pm, pp, bs, bp, ba1 in zip(PVS, PS, PM, PP, BS, BP, BA1):

        if ba1 == 1:
            prediction_list.append('Benign auto')
        elif bs >= 2:
            prediction_list.append('Benign')
        elif (bs == 1 and bp >= 1) or (bp >=2):
            prediction_list.append('Likely Benign')
        elif (pvs == 1 and (ps >= 1 or pm >= 2 or (pm == 1 and pp == 1) or pp >= 2)) or (ps >= 2) or (ps == 1 and (pm >= 3 or (pm == 2 and pp >=2) or (pm == 1 and pp >= 4))):
            prediction_list.append('Pathogenic')
        elif (pvs == 1 and pm == 1) or (ps == 1 and pm >= 1) or (ps == 1 and pp >= 2) or (pm >= 3) or (pm >= 2 and pp >= 2) or (pm == 1 and pp >= 4):
            prediction_list.append('Likely Pathogenic')
        else:
            prediction_list.append('VUS')
    return (probability_list, prediction_list)


def list_to_dataframe(list_of_lists, list_name_of_columns):
    scale = len(list_of_lists[0])
    for item in list_of_lists:
        if len(item) != scale:
            print('Inconsistencies in contribution list, exiting')
            sys.exit(1)
    data = {}
    for list_user, name in zip(list_of_lists, list_name_of_columns):
        data[name] = list_user
    new_dataframe = pd.DataFrame.from_dict(data)
    return new_dataframe


def or_check(n_1, n_2, n_3, n_4):
    try:
        #OR =(n_1 * n_4) / (n_3 * n_2)
        fish_test = fisher_exact([[n_1, n_2], [n_3, n_4]], alternative='greater') # Only testing for enrichment so one-sided test
        OR = fish_test[0]
        OR_sig = float("%.2f" % OR)
        SE_lnOR = sqrt((1 / n_1) + (1 / n_2) + (1 / n_3) + (1 / n_4))
        confidence_interval = (exp(log1p(OR) - (1.96 * SE_lnOR)), exp(log1p(OR) + (1.96 * SE_lnOR)))
        # Down to 2 decimal digits
        confidence_interval_sig = (float("%.2f" % confidence_interval[0]), float("%.2f" % confidence_interval[1]))
        p_value = fish_test[1]
        p_value = float("%.3e" % p_value)
        
        # Calculate another Odds ration with lower n_3 to approach normal calculation values
        # ASSIGN MODIFIED n_3 and n_4
        n_3 = ceil(n_3/3) * 10 # Divide by 3 number of affected individuals in general pop and multiply by 10
        n_4 = (n_4 * 10) - n_3 # Multiply by 10 and remove n_3

        # This would transform a n_3 = 2 and n_4 = 1998 (0.001001001001)
        # into a
        # n_3 = 7 and n_3 = 19973  (0.000350473138737) minimizing the presence of the variant in the general population
        # using the mean between these odds ratio calculations can offset the overly stringent OR calculation to something closer to reality

        fish_test2 = fisher_exact([[n_1, n_2], [n_3, n_4]], alternative='greater')
        OR2= fish_test2[0]
        OR_sig2 = float("%.2f" % OR2)
        SE_lnOR2 = sqrt((1 / n_1) + (1 / n_2) + (1 / (n_3)) + (1 / (n_4)))
        confidence_interval2 = (exp(log1p(OR2) - (1.96 * SE_lnOR2)), exp(log1p(OR2) + (1.96 * SE_lnOR2)))
        # Down to 2 decimal digits
        confidence_interval_sig2 = (float("%.2f" % confidence_interval2[0]), float("%.2f" % confidence_interval2[1]))
        p_value2 = fish_test2[1]
        p_value2= float("%.4f" % p_value2)

        # Make the mean of the 2 different OR calculations
        OR_sig = (OR_sig + OR_sig2) / 2
        confidence_interval_sig = ((confidence_interval_sig[0] + confidence_interval_sig2[0])/2 , (confidence_interval_sig[1] + confidence_interval_sig2[1])/2)
        p_value = (fish_test[1] + fish_test2[1])/2
        p_value = float("%.4f" % p_value)
        
        
    except ZeroDivisionError:
        OR_sig = float('nan')
        confidence_interval_sig = float('nan')
        p_value = float('nan')
    return [OR_sig, confidence_interval_sig, p_value]


def get_population_frequency_columns(full_stuff):
    return [
        col for col in full_stuff.columns
        if col.startswith(('gnomAD', 'gnomADe', 'gnomADg', 'ExAC'))
    ]


def get_max_population_frequency(full_stuff):
    frequency_columns = get_population_frequency_columns(full_stuff)
    if not frequency_columns:
        raise KeyError('No gnomAD or ExAC frequency columns found')

    max_freq_series = full_stuff[frequency_columns].replace('.', 0)
    for column in max_freq_series.columns:
        max_freq_series[column] = pd.to_numeric(max_freq_series[column], errors='coerce')
    return max_freq_series.fillna(0).max(axis=1)


def get_max_population_frequency_from_series(full_stuff, freq_geno_series, freq_exo_series):
    try:
        return get_max_population_frequency(full_stuff)
    except KeyError:
        freq_geno_series = pd.to_numeric(freq_geno_series, errors='coerce').fillna(0)
        freq_exo_series = pd.to_numeric(freq_exo_series, errors='coerce').fillna(0)
        return pd.concat([freq_geno_series, freq_exo_series], axis=1).max(axis=1)


def get_max_observed_population_frequency_from_series(full_stuff, freq_geno_series, freq_exo_series):
    try:
        frequency_columns = get_population_frequency_columns(full_stuff)
        if not frequency_columns:
            raise KeyError('No gnomAD or ExAC frequency columns found')

        max_freq_series = full_stuff[frequency_columns].replace('.', pd.NA)
        for column in max_freq_series.columns:
            max_freq_series[column] = pd.to_numeric(max_freq_series[column], errors='coerce')
        return max_freq_series.max(axis=1, skipna=True)
    except KeyError:
        freq_geno_series = pd.to_numeric(freq_geno_series, errors='coerce')
        freq_exo_series = pd.to_numeric(freq_exo_series, errors='coerce')
        return pd.concat([freq_geno_series, freq_exo_series], axis=1).max(axis=1, skipna=True)


def check_BA1(full_stuff_or_freq_geno_series, freq_exo_series=None):
    BA1_contrib = []
    if freq_exo_series is None:
        max_freq_series = get_max_population_frequency(full_stuff_or_freq_geno_series)
    else:
        freq_geno_series = pd.to_numeric(full_stuff_or_freq_geno_series, errors='coerce').fillna(0)
        freq_exo_series = pd.to_numeric(freq_exo_series, errors='coerce').fillna(0)
        max_freq_series = pd.concat([freq_geno_series, freq_exo_series], axis=1).max(axis=1)

    for freq in max_freq_series:
        if freq >= 0.05:
            BA1_contrib.append(1)
        else:
            BA1_contrib.append(0)
    return BA1_contrib


def check_PS4(full_stuff, freq_geno_series, freq_exo_series, PS4_df, number_of_samples):
    if ('WT count' and 'Het count' and 'Hom count') in full_stuff.columns and number_of_samples >= 15:
        print(tmp_stmp()+"Calculating Odd ratios for mutation enrichment", end=' ', flush=True)
        PS4_contrib = []
        o_ratio_list = []
        conf_inter_list = []
        p_value_list = []

        hom_col = pd.to_numeric(full_stuff['Hom count'], errors='coerce')
        het_col = pd.to_numeric(full_stuff['Het count'], errors='coerce')
        wt_col = pd.to_numeric(full_stuff['WT count'], errors='coerce')

        max_freq_series = get_max_population_frequency_from_series(full_stuff, freq_geno_series, freq_exo_series)

        fish = pd.concat([hom_col, het_col, wt_col, max_freq_series], axis=1, sort=False)

        tuple_for_fish = (list(fish.itertuples(index=False, name=None)))

        # print(full_stuff['Het count'], full_stuff['Hom count'], full_stuff['WT count'], freq_col)
        for het, hom, wt, freq in tuple_for_fish:

            # print('het: ', het, 'hom :', hom, 'wt :', wt, 'freq : ', freq)

            #########################################################
            #                   # With variant    #  Without variant
            #########################################################
            # cancer(our data)   #   n_1           #       n_3
            ##########################################################
            # no cancer(gnomad)  #   n_2           #      n_4
            ##########################################################

            # OR = BAD OUTCOME (Our data) group = n_1 control = n_2 GOOD OUTCOME (gnomad) group = n_3 control = n_4
            # Calculation OR = (n_1/n_3)/(n_2/n_4) = (n_1 * n_4)/(n_3 * n_2)
            # SE{ln(OR)} = sqrt( (1/n_1) + (1/n_2) + (1/n_3) + (1/n_4)
            #  95% CI = range( log1p(OR) - (1.96 * SE{ln(OR)}), log1p(OR) + (1.96 * SE{ln(OR)}))
            n_1 = int(het + hom)

            n_2 = int(wt)

            # Frequency is MAF so allele frequency rather than individuals so total allele divided
            # By 2 represents total individuals and since most are heterzygours n_3 is kept as is
            # ONLY WORKS IF WE ASSUME VARIANT IS HETEROZYGOUS
            if freq <= 0.001 and freq != 0 and n_1 >= 2:
                sci = '{:.1e}'.format(freq)

                power = int(str(sci.split("e-")[1]))

                n_3 = ceil(float(sci.split("e-")[0]))

                n_4 = ((10 ** power) / 2) - n_3
                fish_test = or_check(n_1, n_2, n_3, n_4)
                odd = fish_test[0]
                o_ratio_list.append(odd)
                ci = fish_test[1]
                conf_inter_list.append(ci)
                p_val = fish_test[2]
                p_value_list.append(p_val)

                if odd > 20 and not (ci[0] <= 1 <= ci[1]) and p_val <= 0.01:
                    PS4_contrib.append(1)
                else:
                    PS4_contrib.append(0)

            elif 0.001 < freq <= 0.05 and n_1 >= 2:
                sci = '{:.1e}'.format(freq)

                power = int(str(sci.split("e-")[1]))
                n_3 = (ceil(float(sci.split("e-")[0]))) * 100
                n_4 = (((10 ** power) / 2) * 100) - n_3

                fish_test = or_check(n_1, n_2, n_3, n_4)
                odd = fish_test[0]
                o_ratio_list.append(odd)
                ci = fish_test[1]
                conf_inter_list.append(ci)
                p_val = fish_test[2]
                p_value_list.append(p_val)
                if odd > 20 and not (ci[0] <= 1 <= ci[1]) and p_val <= 0.01:
                    PS4_contrib.append(1)
                else:
                    PS4_contrib.append(0)
            elif freq > 0.01:
                o_ratio_list.append('.')
                conf_inter_list.append('.')
                p_value_list.append('.')
                PS4_contrib.append(0)
            else:
                o_ratio_list.append('.')
                conf_inter_list.append('.')
                p_value_list.append('.')
                PS4_contrib.append(0)
        print("Done")
        return PS4_contrib, o_ratio_list, conf_inter_list, p_value_list

    elif not {'WT count', 'Het count', 'Hom count'}.issubset(full_stuff.columns) or number_of_samples < 15:
        PS4_contrib = []
        snp_col = 'Existing_variation'
        try:
            rs_number_series = full_stuff[snp_col].str.split("&", n=1, expand=False).str[0]
            list_of_rsid = PS4_df['SNPID'].tolist()
            max_freq_series = get_max_population_frequency_from_series(full_stuff, freq_geno_series, freq_exo_series)
            for rsid, freq in zip(rs_number_series, max_freq_series):
                if rsid in list_of_rsid and freq < 0.05:
                    PS4_contrib.append(1)
                else:
                    PS4_contrib.append(0)
        except KeyError:
            print('|| Could not find SNP id column to assign PS4')
            sys.exit(1)
        return PS4_contrib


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


def test_if_decomposed(vcf_file):
    process_path(vcf_file)
    decomposed = True
    # Test the first 2000 entries in vcf to see if there is multi allelic sites
    with open(vcf_file, 'r') as vcf:
        for i in range(1, 2000):
            try:
                line = vcf.readline().split('\t')
                if len(line[4].split(',')) > 1:
                    decomposed = False
                    break
                else:
                    pass
            except IndexError:
                pass
    if not decomposed:
        print(tmp_stmp()+'Decomposing vcf', end=' ', flush=True)
        outfile = vcf_file.replace('.vcf', '_decomposed.vcf')
        decompose_vcf(vcf_file, outfile)
        print("Done")
    elif decomposed:
        outfile = vcf_file
        print(tmp_stmp()+'Vcf already decomposed')
    # Return both the name of the vcf output and the state (if the input was decomposed or not)
    return outfile, decomposed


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


def csv_report(full_stuff, output_path, suffix, ref_anno, tab_output):

    if tab_output is True:
        separator = '\t'
        extension = '.txt'
    else:
        separator = ','
        extension = '.csv'

    try:
        wot_wot = full_stuff['Func.{}'.format(ref_anno)].value_counts()
        plot_loc = wot_wot.plot(kind='pie', figsize=(15, 12), legend=False, fontsize=12, rot=15,
                                title='Genomic Location of all variants', labels = None)
        plot_loc.legend(loc='best', bbox_to_anchor=(0, 0., 0.5, 0.5), labels=wot_wot.index)
        fig_loc = plot_loc.get_figure()
        fig_loc.savefig(os.path.join(output_path, (suffix + '_location')))
        fig_loc.clear()

        type_series = full_stuff['ExonicFunc.{}'.format(ref_anno)].value_counts()
        plot_type = type_series.plot(kind='pie', figsize=(15, 12), legend=False, fontsize=12, rot=15,
                                     title='Type of variants', labels = None)
        plot_type.legend(loc='lower left', bbox_to_anchor=(0, 0), labels=type_series.index)
        fig_type = plot_type.get_figure()
        fig_type.savefig(os.path.join(output_path, (suffix + '_type')))
        fig_type.clear()

        pred_series = full_stuff['Prediction_ACMG_tapes'].value_counts()
        plot_pred = pred_series.plot(kind='pie', figsize=(15, 12), legend=False, fontsize=12, rot=15,
                                     title='Tapes prediction', labels = None)
        plot_pred.legend(bbox_to_anchor=(0, 0., 0.5, 0.5),labels=pred_series.index)
        fig_pred = plot_pred.get_figure()
        fig_pred.savefig(os.path.join(output_path, (suffix + '_prediction')))
        fig_pred.clear()
    except ModuleNotFoundError as e:
        print('|| {} Module not found, try installing tkinter or matplotlib to generate charts'.format(e.name))
        pass

    try:
        path_cyto = full_stuff.loc[full_stuff['Prediction_ACMG_tapes'].isin(['Pathogenic', 'Likely Pathogenic'])]
        cyto_series = path_cyto['cytoBand'].value_counts()
        plot_cyto = cyto_series.plot(kind='bar', figsize=(15, 12), legend=False, fontsize=10, rot=35,
                                     title='Genomic Location of pathogenic variants by cytoband')
        fig_cyto = plot_cyto.get_figure()
        fig_cyto.savefig(os.path.join(output_path, (suffix + '_cytoband')))
        fig_cyto.clear()
    except (KeyError, TypeError) as e:
        pass

    try:
        pathways_results.to_csv((os.path.join(output_path, (suffix + '_' + pathway_db_used+extension))), index=False, sep=separator)
    except NameError:
        pass

    try:
        cancer_df.to_csv((os.path.join(output_path, (suffix + '_' + disease_name+extension))), index=False, sep=separator)
    except NameError:
        pass

    try:
        df_list
        print("|| Exporting most pathogenic variants per sample")
        for sample, df in df_list:
            with open((os.path.join(output_path, (suffix + '_by_sample'+extension))), 'a') as out_csv:
                out_csv.write(sample+'\n')
            df.to_csv((os.path.join(output_path, (suffix + '_by_sample'+extension))), mode='a', header=True, index=False, sep=separator)
            with open((os.path.join(output_path, (suffix + '_by_sample'+extension))), 'a') as out_csv:
                out_csv.write('\n')
    except NameError:
        pass

    try:
        list_of_genes_df.to_csv((os.path.join(output_path, (suffix + '_gene_list'+extension))), index=False, sep=separator)
        print("|| Exporting file for user supplied gene list")
    except NameError:
        pass

        # ADD 7th spreadsheet to show keeg pathway reverse search
    try:
        kegg_df
        print("|| Exporting file for {}...".format(name_of_pathway_to_report))
        kegg_df.to_csv((os.path.join(output_path, (suffix + '_' + name_of_pathway_to_report + extension))), index=False, sep=separator)
    except (NameError, UnboundLocalError) as e:
        pass

    try:
        whole
        print('|| Exporting per gene report...')
        for tup in whole:
            with open((os.path.join(output_path, (suffix + '_' + 'per_gene' + extension))), 'a') as outfile:
                if tup[6] is True:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "FLAGS GENE" + '\n')
                elif int(tup[4]) > 250000:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "LONG GENE" + '\n')
                elif tup[5] is True:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "SAMPLE NUMBER WARNING" + '\n')
                else:
                    outfile.write(tup[0] + separator + str(tup[3]) + '\n')
            tup[1].to_csv((os.path.join(output_path, (suffix + '_' + 'per_gene' + extension))), mode='a', index=False, sep=separator)
            with open((os.path.join(output_path, (suffix + '_' + 'per_gene' + extension))), 'a') as outfile:
                outfile.write('\n')
    except (NameError, UnboundLocalError) as e:
        pass

    return


def process_input_variant_file(variant_file_path):
    path = process_path(variant_file_path)
    if not path.endswith('.vcf'):
        try:
            bcf_in = VariantFile(path)  # auto-detect input format
            print(tmp_stmp()+'Converting to vcf...')
            with VariantFile(path+'_tmp.vcf', 'w', header=bcf_in.header) as bcf_out:
                for rec in bcf_in.fetch():
                    bcf_out.write(rec)
            return path+'_tmp.vcf'

        except NotImplementedError:
            my_parser = VCFParser(infile=path, split_variants=True, check_info=True)
            print(tmp_stmp()+'Converting to vcf...')
            with open(path+'_tmp.vcf', 'w') as outfile:
                for line in my_parser.metadata.print_header():
                    outfile.write(line + '\n')
                for variant in my_parser:
                    outfile.write('\t'.join([variant[head] for head in my_parser.header]))
                    outfile.write('\n')
            return path + '_tmp.vcf'
    elif path.endswith('.vcf'):
        return path
    else:
        print(tmp_stmp()+"Input does not seem to be a vcf file. Exiting...")
        sys.exit(1)


def process_annotated_vcf(input_path):
    '''outfile_path = input_path + '_tmp.vcf'

    # REMOVE HEADER AND WRITE TEMP FILE
    with open(outfile_path, 'w') as outfile:
        with open(input_path, 'r') as input_vcf:
            for line in input_vcf.readlines():
                if line.startswith('##'):
                    pass
                else:
                    outfile.write(line)'''
    print(tmp_stmp()+'Processing vcf...', end=' ', flush=True)
    header_row = 0
    with open(input_path, 'r') as input_vcf:
        for line in input_vcf.readlines():
            if line.startswith('##'):
                header_row = header_row + 1
            else:
                break

    df = pd.read_csv(input_path, delimiter='\t',header=header_row)
    df.rename(columns={'#CHROM': 'CHROM'}, inplace=True)  # REPLACE FIRST COLUMN NAME

    # Check if vcf is actually annotated
    if 'ANNOVAR_DATE=' in str(df['INFO'].iloc[0]):
        pass
    else:
        print('|| This vcf does not seem to be annotated, please use :\n || python tapes.py annotate')
        sys.exit(1)

    # Extract genotyping data

    geno_df = df.drop(df.columns[[0,1,2,3,4,5,6,7]], axis=1)
    number_of_samples_anno = geno_df.shape[1] - 1   # -1 To account for format column
    if number_of_samples_anno > 1:
        # SPLIT THE GENOTYPE OF EACH SAMPLES
        sep = ':'
        for column in geno_df.columns:
            value = geno_df[column].str.split(sep, n=1, expand=True)
            geno_df[column] = value[0]

        hom_list = []
        het_list = []
        norm_list = []

        for line in range(0, geno_df.shape[0]):
            values_of_line = geno_df.iloc[line].values
            hom_count = 0
            het_count = 0
            normal_count = 0
            for i in values_of_line:
                if i in ["1/1", "2/2", "1|1", "2|2", '1/2', '1|2', '2|1']:
                    hom_count = hom_count + 1
                elif i in ['0/1', '0/2', ' 0|1', '0|2', '1|0', '2|0']:
                    het_count = het_count + 1
                elif i == '0/0' or i == '0|0':
                    normal_count = normal_count + 1
            hom_list.append(hom_count)
            het_list.append(het_count)
            norm_list.append(normal_count)

        norm_in_df = pd.Series(norm_list)
        het_in_df = pd.Series(het_list)
        hom_in_df = pd.Series(hom_list)

        geno_df['WT count'] = norm_in_df.values
        geno_df['Het count'] = het_in_df.values
        geno_df['Hom count'] = hom_in_df.values

    else:
        print(tmp_stmp() + 'Only one sample found in vcf')

    # PROCESS VCF TO COLUMNS LOOKING LIKE  ANNO=VALUE
    info_df = df['INFO']
    info_df = info_df.str.split('ALLELE_END', n=1, expand=True)
    info_df = info_df[0].str.split('ANNOVAR_DATE=', n=1, expand=True)
    info_df = info_df[1].str.split(';', n=1, expand=True)
    info_df = info_df[1].str.split(';', n=-1, expand=True)
    info_df.drop(info_df.columns[len(info_df.columns) - 1], axis=1, inplace=True)  # TO REMOVE EMPTY LAST COLUMN

    # GET NAMES OF COLUMNS USING THE FIRST LINE (EVERYTHING BEFORE THE = SIGN)
    columns_tmp = list(info_df.iloc[0])
    column_list = []
    for thingy in columns_tmp:
        item = thingy.split('=')[0]
        column_list.append(item)
    #  CREATE A DICTIONARY TO EASILY TRANSFORM INTO DATAFRAME
    df_dict = {}
    for index, value in enumerate(column_list):
        df_dict[value] = list(info_df[index])
    # REPLACE ALL ITEMS IN LIST BY ONLY THE VALUE
    for key in df_dict:
        new_list = []
        for item in df_dict[key]:
            item = item.split('=')[1]
            new_list.append(item)
        df_dict[key] = new_list

    new_df = pd.DataFrame.from_dict(df_dict)
    basic_info_df = df[['CHROM', 'POS', 'REF', 'ALT']].copy()  #  Use .copy() to remove SettingWithCopyWarning

    pos_series = basic_info_df['POS']
    ref_series = basic_info_df['REF']
    end_list = []

    for pos, ref in zip(pos_series, ref_series):
        end = int(pos) + len(ref) - 1
        end_list.append(end)

    end_in_df = pd.Series(end_list)
    basic_info_df['End'] = end_in_df.values
    basic_info_df.columns = ['Chr', 'Start', 'Ref', 'Alt', 'End']
    basic_info_df = basic_info_df[['Chr', 'Start', 'End', 'Ref', 'Alt']]

    if basic_info_df.shape[0] == new_df.shape[0]:
        full_stuff_tmp = pd.concat([basic_info_df, new_df], axis=1, sort=False)

        if full_stuff_tmp.shape[0] == geno_df.shape[0]:
            full_stuff = pd.concat([full_stuff_tmp, geno_df], axis=1, sort=False)
        else:
            print('|| Dataframes shapes not matching during vcf processing, exiting...')
            sys.exit(1)
        print('Done')
        return full_stuff

    else:
        print('|| Dataframes shapes not matching during vcf processing, exiting...')
        sys.exit(1)


def gene_grouped_report(full_stuff, ref_anno, acmg_db_path, number_of_samples):
    global whole
    length_dict = {}
    with open(os.path.join(acmg_db_path, "gene_length.txt"), 'r') as infile:
        for line in infile.readlines():
            gene = line.split('\t')[2].strip()
            length = line.split('\t')[1].strip()
            length_dict[gene] = length

    full_stuff = full_stuff[full_stuff['Probability_Path'] >= 0.80]  # Remove non pathogenic variants
    grouped = full_stuff.groupby('Gene.{}'.format(ref_anno))  # GROUP BY GENES
    whole = []
    #  LOOP OVER ALL GENES TO remove columns/samples that only contains 0/0

    for truc in grouped:
        gene_df = truc[1]  # iterate over individual df for each gene
        list_cols = list(gene_df.columns)  # get list of columns
        try: # IF SAMPLE ARE PRESENT
            format_index = list_cols.index("FORMAT")  # get index of format column
            wt_index = list_cols.index("WT count")  # get index of wt count column
            samp_list = list_cols[format_index + 1:wt_index]  # make the list of sample columns based on indexes
            samp_df = gene_df[samp_list]
            for column in samp_df.columns:  # make df of only genotyping matrix
                #  Remove all columns with no variants
                if ("0/1" or '0/2' or "1/1" or "1/2" or "2/2" or "1|0" or "0|2" or "0|1" or "2|0" or "1|1" or "2|2" or "1|2" or "2|1") \
                        not in list(samp_df[column]):
                    samp_df.pop(column)
            list_samp_per_var = []
            for line in range(0, samp_df.shape[0]):  # for each variant of each gene
                serie = samp_df.iloc[line]
                for column in serie.index:
                    if serie[column] == '0/0' or serie[column] == './.':
                        serie.drop(index=column, inplace=True)
                list_samp_per_var.append(", ".join(serie.axes[0].tolist()))
            del list_cols[7:-2]  # Remove all columns unless required
            gene_df = gene_df[list_cols].copy()
            gene_df['Samples'] = pd.Series(list_samp_per_var).values
            longueur = gene_df.shape[0]
            proba_series = gene_df['Probability_Path']
            samp_series = gene_df['Samples']
            score_top = 0
            for proba, samp in zip(proba_series, samp_series):
                score_top = score_top + (proba * (len(samp.split(','))))
            try:
                gene_length = length_dict[truc[0].strip()]
            except KeyError:
                gene_length = 0
        except (KeyError, ValueError) as e: # IF SAMPLE DATA IS NOT PRESENT
            longueur = gene_df.shape[0]
            proba_series = gene_df['Probability_Path']
            score_top = 0
            for proba in proba_series:
                score_top = score_top + proba
            try:
                gene_length = length_dict[truc[0].strip()]
            except KeyError:
                gene_length = 0
            del list_cols[7:-2]  # Remove all columns unless required
            gene_df = gene_df[list_cols].copy()

        # Creates a warning if :
        # -at least half of the variants in any gene are affecting half or more of the total cohort
        # Suspicious because too abundant

        warning_sample_count = 0 # To raise warning about too many samples affected by variants in gene
        for line in range(0, gene_df.shape[0]):  # for each variant of each gene
            try:
                samp_affected = len(gene_df.iloc[line]['Samples'].split(','))
            except KeyError:
                samp_affected = 0
            if samp_affected >= number_of_samples/2:
                warning_sample_count = warning_sample_count + 1
        if warning_sample_count >= gene_df.shape[0]: # if more than half of the variant in this gene are suspicious
            suspicious_number_of_samples = True
        else:
            suspicious_number_of_samples = False

        #  truc[0] is the name of the gene
        # Setting up FLAGS warning
        if truc[0] in flags():
            flag_warning = True
        else:
            flag_warning = False

        tup = (truc[0], gene_df, longueur, score_top, int(gene_length), suspicious_number_of_samples, flag_warning)
        whole.append(tup)
    whole = sorted(whole, key=lambda key: key[3], reverse=True)
    return


def csv_report_reanalyse(output_path, tab_output):

    if tab_output is True:
        separator = '\t'
    else:
        separator = ','

    try:
        pathways_results.to_csv(output_path, index=False, sep=separator)
    except NameError:
        pass

    try:
        cancer_df.to_csv(output_path, index=False, sep=separator)
    except NameError:
        pass

    try:
        df_list
        print("|| Exporting most pathogenic variants per sample")
        for sample, df in df_list:
            with open(output_path, 'a') as out_csv:
                out_csv.write(sample+'\n')
            df.to_csv(output_path, mode='a', header=True, index=False, sep=separator)
            with open(output_path, 'a') as out_csv:
                out_csv.write('\n')
    except NameError:
        pass

    try:
        list_of_genes_df.to_csv(output_path, index=False, sep=separator)
        print("|| Exporting file for user supplied gene list")
    except NameError:
        pass

        # ADD 7th spreadsheet to show keeg pathway reverse search
    try:
        kegg_df
        print("|| Exporting file for {}...".format(name_of_pathway_to_report))
        kegg_df.to_csv(output_path, index=False, sep=separator)
    except (NameError, UnboundLocalError) as e:
        pass

    try:
        whole
        print('|| Exporting per gene report...')
        if os.path.isfile(output_path):
            os.remove(output_path)
        for tup in whole:
            with open(output_path, 'a') as outfile:
                if tup[6] is True:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "FLAGS GENE" + '\n')
                elif int(tup[4]) > 250000:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "LONG GENE" + '\n')
                elif tup[5] is True:
                    outfile.write(tup[0] + separator + str(tup[3]) + separator + "SAMPLE NUMBER WARNING" + '\n')
                else:
                    outfile.write(tup[0] + separator + str(tup[3]) + '\n')
            tup[1].to_csv(output_path, mode='a', index=False, sep=separator)
            with open(output_path, 'a') as outfile:
                outfile.write('\n')
    except (NameError, UnboundLocalError) as e:
        pass
    return


# Load all databases and then do the analysis (takes around 30 sec to load) TODO optimise libaries format/loagind time
def load_databases(acmg_db_path, ref_anno, assembly, trio_data, pp2_percent, pp2_min, bp1_percent):
    acmg_db_path = process_path(acmg_db_path)
    print(tmp_stmp()+'Loading databases...', end=" ", flush=True)

    ##### PVS1 LIST ########
    PVS1_list = []
    with open(os.path.join(acmg_db_path, "final_PVS1.txt"), 'r') as pvs1_file:
        for line in pvs1_file:
            new_line = line.replace('\n', '')
            PVS1_list.append(new_line)
    #####  rek dict ########
    rek_df = pd.read_csv(os.path.join(acmg_db_path, "REK_canon.{}".format(assembly)), sep='\t')
    if ref_anno == 'refGene':
        rek_custom = rek_df[['refgene', 'end']]
        rek_custom.columns = ['ref_anno', 'end']
        rek_custom = rek_custom[rek_custom['ref_anno'] != '.']
    elif ref_anno == 'knownGene':
        rek_custom = rek_df[['Transcript(ucsc/known)', 'end']]
        rek_custom.columns = ['ref_anno', 'end']
        rek_custom = rek_custom[rek_custom['ref_anno'] != '.']
    elif ref_anno == 'ensGene':
        rek_custom = rek_df[['ensgene', 'end']]
        rek_custom.columns = ['ref_anno', 'end']
        rek_custom = rek_custom[rek_custom['ref_anno'] != '.']
    rek_dict = dict(zip(rek_custom['ref_anno'], rek_custom['end']))

    ##### PS1 dict ########
    PS1_dict = {}
    PS1_df = pd.read_csv(open(os.path.join(acmg_db_path, 'clinvar.PS1.{}.txt'.format(assembly)), 'r'),
                         sep='\t',
                         header=0,
                         names=['Chr', 'Start', 'Stop', 'Ref', 'Alt', 'Pred', 'AA_change', 'AA_ref', 'AA_alt'],
                         dtype={'Chr': str, 'Start': int, 'Stop': int, 'Ref': str, 'Alt': str, 'AA_ref': str,
                                'AA_alt': str, 'AA_change': str, 'Pred': str})
    for chr, start, stop, aref, aalt in zip(PS1_df['Chr'], PS1_df['Start'], PS1_df['Stop'], PS1_df['AA_ref'], PS1_df['AA_alt']):
        PS1_dict[chr, start, stop] = {'AA_ref': aref, 'AA_alt': aalt}

    ##### BS2 whole thing ########

    BS2_hom_het_dict = {"het": {'1': {},
                                '2': {},
                                '3': {},
                                '4': {},
                                '5': {},
                                '6': {},
                                '7': {},
                                '8': {},
                                '9': {},
                                '10': {},
                                '11': {},
                                '12': {},
                                '13': {},
                                '14': {},
                                '15': {},
                                '16': {},
                                '17': {},
                                '18': {},
                                '19': {},
                                '20': {},
                                '21': {},
                                '22': {},
                                'X': {},
                                'Y': {},
                                'M': {},
                                'MT': {}},
                        "hom": {'1': {},
                                '2': {},
                                '3': {},
                                '4': {},
                                '5': {},
                                '6': {},
                                '7': {},
                                '8': {},
                                '9': {},
                                '10': {},
                                '11': {},
                                '12': {},
                                '13': {},
                                '14': {},
                                '15': {},
                                '16': {},
                                '17': {},
                                '18': {},
                                '19': {},
                                '20': {},
                                '21': {},
                                '22': {},
                                'X': {},
                                'Y': {},
                                'M': {},
                                'MT': {}}
                        }

    with gzip.open(os.path.join(acmg_db_path, "BS2_hom_het.{}".format(assembly)), 'rt') as bs2_file:
        for line in bs2_file.readlines():
            chr = line.split(' ')[0].strip()
            pos = line.split(' ')[1].strip()
            ref = line.split(' ')[2].strip()
            alt = line.split(' ')[3].strip()
            hom = line.split(' ')[4].strip()
            het = line.split(' ')[5].strip()
            if str(het) == '1':
                # bs2_het_list.append(str(chr) + '_' + str(pos) + '_' + ref + '_' + alt)
                BS2_hom_het_dict["het"][chr][pos] = ref + '_' + alt
            if str(hom) == '1':
                # bs2_hom_list.append(str(chr) + '_' + str(pos) + '_' + ref + '_' + alt)
                BS2_hom_het_dict["hom"][chr][pos] = ref + '_' + alt

    bs2_hom_het_ad_df = pd.read_csv(os.path.join(acmg_db_path, 'BS2_rec_dom_ad.txt'), sep='\t')

    rec_list = []
    dom_list = []
    adult_list = []
    for gene, rec, dom, adult in zip(bs2_hom_het_ad_df['gene'], bs2_hom_het_ad_df['recessive'],
                                     bs2_hom_het_ad_df['dominant'], bs2_hom_het_ad_df['adult_onset']):
        if rec == 1:
            rec_list.append(gene)
        if dom == 1:
            dom_list.append(gene)
        if adult == 1:
            adult_list.append(gene)

    ##### wholde dict for trio ########
    if trio_data is not None: # IF there is trio data provided
        fam_df = pd.read_csv(trio_data, sep='\t', header=None, names=['role', 'fam_id', 'samp_id'])
        # Import trio data as dataframe
        fam_id_series = fam_df['fam_id']
        family_list = fam_id_series.value_counts().index.values.tolist() # Detect all the unique family IDs
        whole_dict = {}
        for famid_from_list in family_list: # For each family ID do a dictionary
            tmp_df = fam_df[fam_df['fam_id'] == famid_from_list]
            tmp_df = tmp_df[['role', 'samp_id']]
            famid_from_list_dict = {
                'm' : tmp_df[tmp_df['role'] == 'm']['samp_id'].to_string(index=False),
                'f': tmp_df[tmp_df['role'] == 'f']['samp_id'].to_string(index=False),
                'o': tmp_df[tmp_df['role'] == 'o']['samp_id'].to_string(index=False)
            }
            whole_dict[famid_from_list] = famid_from_list_dict
    else:
        whole_dict = None

    ##### PS4 df  ########
    PS4_df = pd.read_csv(open(os.path.join(acmg_db_path, "PS4.variants.{}".format(assembly)), 'r'), sep='\t',
                         dtype={"CHR": str, 'POS_hg19': int, 'SNPID': str, 'REF': str, 'ALT': str})
    ##### repeat dict ########

    with gzip.open(os.path.join(acmg_db_path, 'repeat_dict.{}.gz'.format(assembly)), "rt") as dj:
        repeat_dict = json.load(dj)

    ##### PP2 BP1 ########

    pp2_bp1_path = os.path.join(acmg_db_path, "PP2_BP1.txt")
    pp2_bp1_df = pd.read_csv(pp2_bp1_path, sep='\t')
    pathogenic_80 = pp2_bp1_df.loc[pp2_bp1_df['Percent_Missense_Path'] >= pp2_percent]
    pathogenic_80_two = pathogenic_80.loc[pathogenic_80['Missense_Path'] >= pp2_min]

    PP2_list = list(pathogenic_80_two['Gene'])
    benign_10 = pp2_bp1_df.loc[pp2_bp1_df['Percent_Missense_Path'] <= bp1_percent]
    BP1_list = list(benign_10['Gene'])

    ###### PM1 BENIGN DICT ######

    with open(os.path.join(acmg_db_path, "PM1_domains_with_benigns.{}".format(assembly)), 'r') as pm1_file:
        list_chr = []
        list_gene = []
        list_domain = []
        for line in pm1_file:
            chr = line.split(" ")[0]
            gene = line.split(" ")[1]
            domain = " ".join(list(line.split(" ")[2:])).replace('\n', '')

            list_chr.append(chr)
            list_gene.append(gene)
            list_domain.append(domain)

        data_pm1 = {'Chr': list_chr, 'Gene': list_gene, 'Domain': list_domain}

    print("Done")

    tup_database = (PVS1_list
    , rek_dict
    , PS1_dict
    , BS2_hom_het_dict
    , rec_list
    , dom_list
    , adult_list
    , PS4_df
    , repeat_dict
    , PP2_list
    , BP1_list
    , data_pm1
    , whole_dict)

    return tup_database


def amcg_db_download(folder_path):
    if os.path.isdir(folder_path):
        pass
    else:
        os.mkdir(folder_path)

    list_db = ['BS2_hom_het.hg19',
               'BS2_hom_het.hg38',
               'BS2_rec_dom_ad.txt',
               'clinvar.PS1.hg19.txt',
               'clinvar.PS1.hg38.txt',
               'final_PVS1.txt',
               'gene_length.txt',
               'kegg_dict.json',
               'PM1_domains_with_benigns.hg19',
               'PM1_domains_with_benigns.hg38',
               'PP2_BP1.txt',
               'PS4.variants.hg19',
               'PS4.variants.hg38',
               'REK_canon.hg19',
               'REK_canon.hg38',
               'repeat_dict.hg19.gz',
               'repeat_dict.hg38.gz',
               'transcripts_per_genes.txt']

    sizes = [21648,
             21642,
             63,
             298,
             295,
             14,
             382,
             59,
             32,
             32,
             25,
             13,
             13,
             621,
             1005,
             40759,
             40489,
             74
             ]

    for db_name, size in zip(list_db, sizes):

        if os.path.isfile(os.path.join(folder_path, db_name)):
            pass
        else:
            url = 'https://github.com/a-xavier/tapes/blob/master/acmg_db/{}?raw=true'.format(db_name)
            r = requests.get(url, allow_redirects=True, stream=True)
            if r.status_code == 200:
                with open(os.path.join(folder_path, db_name), 'wb') as f:
                    x = 0
                    for chunk in r.iter_content(chunk_size=1024):
                        x = x + 1
                        per = str(x)
                        print('{} downloading, {}/{}kb'.format(db_name, per, size), end='\r')
                        if chunk:  # filter out keep-alive new chunks
                            f.write(chunk)
                    print('')
            else:
                print('Failed to download {}'.format(db_name))
    return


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
