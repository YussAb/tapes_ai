#!usr/bin/env python3
'''Report generation and export helpers for TAPES.'''

import json
import os

import matplotlib
matplotlib.use('Agg')
import pandas as pd
import requests
from difflib import get_close_matches
from xlsxwriter import utility

from src.cli_text import flags
from src.io_utils import tmp_stmp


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


def find_list_of_genes(full_stuff, list_of_genes, ref_anno):
    global list_of_genes_df
    list_of_genes_df = full_stuff[full_stuff['Gene.{}'.format(ref_anno)].isin(list_of_genes)]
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
