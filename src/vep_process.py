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

import pandas as pd
import src.t_func as tf
import src.acmg_scoring as acmg
import json
import sys
import os
import gzip

def vep_process_vcf(vcf_path, acmg_db_path):

    head_line = 0
    print(tf.tmp_stmp()+"VEP vcf processing", end=' ', flush=True)

    open_func = gzip.open if vcf_path.endswith('.gz') else open
    with open_func(vcf_path, 'rt') as in_vcf:
        for line in in_vcf.readlines():
            if line.startswith('##') and "ID=CSQ" not in line and "ID=ANN" not in line:
                head_line = head_line + 1
            elif line.startswith('##') and "ID=CSQ" in line:
                csq_line = line
                csq_line = csq_line.replace('">', '')
                head_line = head_line + 1
            elif line.startswith('##') and "ID=ANN" in line:
                csq_line = line
                csq_line = csq_line.replace('">', '')
                head_line = head_line + 1
            else:
                break
    tp = pd.read_csv(vcf_path, sep='\t', header=head_line, iterator=True, chunksize=1000)
    df = pd.concat(tp, ignore_index=True)
    # df = pd.read_csv(vcf_path, sep='\t', header=head_line)
    df.rename(columns={'#CHROM': 'CHROM'}, inplace=True)
    df['CHROM'] = df['CHROM'].astype(str)
    df['CHROM'] = df['CHROM'].str.replace('chr', '')

    try:
        csq_list = csq_line.split('Format: ')[1].split('|')
        csq_list = [x.strip() for x in csq_list]
    except UnboundLocalError:
        print(' WARNING: No annotation found from VCF header. Exiting...')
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
        print(tf.tmp_stmp() + 'Only one sample found in vcf')

    ## Process info column

    info_df = df['INFO']

    info_df = info_df.str.split('CSQ=', n=1, expand=True)

    info_df = info_df[1].str.split(',', n=1, expand=True)

    info_df = info_df[0]

    info_df = info_df.str.split('|', n=-1, expand=True)

    info_df.columns = csq_list

    info_df = info_df.replace('', '.')

    ## ADD PLI IF NOT THERE
    pli_dict_path = os.path.join(acmg_db_path, "pli_dict.json")
    with open(pli_dict_path, 'r') as cf:
        pli_dict = json.load(cf)

    pli_list = []
    prec_list = []
    pnull_list = []

    for gene in info_df['SYMBOL']:
        try:
            pli_list.append(pli_dict[gene]['pli'])
            prec_list.append(pli_dict[gene]['prec'])
            pnull_list.append(pli_dict[gene]['pnull'])
        except KeyError:
            pli_list.append('.')
            prec_list.append('.')
            pnull_list.append('.')

    if str(info_df['Feature'][0]).startswith('ENST'):
        ref_anno = 'ensGene'
    elif str(info_df['Feature'][0]).startswith('NM_'):
        ref_anno = 'refGene'
    elif str(info_df['Feature'][0]).startswith('uc0'):
        ref_anno = 'knownGene'
    else:
        print('|| Cannot determine reference annotation used...')
        sys.exit(1)

    info_df['pLi'] = pli_list
    info_df['pRec'] = prec_list
    info_df['pNull'] = pnull_list

    ## ADD DISEASE Column

    dis_dict_path = os.path.join(acmg_db_path, 'Dis_dict.json')

    with open(dis_dict_path, "r") as dj:
        dis_dict = json.load(dj)

    dis_list = []
    for gene in info_df['SYMBOL']:
        try:
            dis_list.append(dis_dict[gene])
        except KeyError:
            dis_list.append('.')
    info_df['Disease_description.{}'.format(ref_anno)] = dis_list

    #info_df.to_csv('/home/alex/Desktop/info_df.txt', sep='\t', index=False)

    basic_info_df = df[['CHROM', 'POS', 'REF', 'ALT']].copy()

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


    if basic_info_df.shape[0] == info_df.shape[0]:
        full_stuff_tmp = pd.concat([basic_info_df, info_df], axis=1, sort=False)
        if full_stuff_tmp.shape[0] == geno_df.shape[0]:
            full_stuff = pd.concat([full_stuff_tmp, geno_df], axis=1, sort=False)
            print('Done')
            # FOR TESTING PURPOSE full_stuff.to_csv('/home/alex/Desktop/processedVEP.txt', sep='\t', index=False)
            return full_stuff
        else:
            print('|| Dataframes shapes not matching during vcf processing, exiting...')
            sys.exit(1)


def load_vep_databases(acmg_db_path, assembly, ref_anno, trio_data, pp2_percent, pp2_min, bp1_percent):
    acmg_db_path = tf.process_path(acmg_db_path)
    print(tf.tmp_stmp()+'Loading databases...', end=" ", flush=True)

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
    for chr, start, stop, aref, aalt in zip(PS1_df['Chr'], PS1_df['Start'], PS1_df['Stop'], PS1_df['AA_ref'],
                                            PS1_df['AA_alt']):
        PS1_dict[chr, start, stop] = {'AA_ref': aref, 'AA_alt': aalt}

    #####  PS2 wholde dict for trio ########
    if trio_data is not None:  # IF there is trio data provided
        fam_df = pd.read_csv(trio_data, sep='\t', header=None, names=['role', 'fam_id', 'samp_id'])
        # Import trio data as dataframe
        fam_id_series = fam_df['fam_id']
        family_list = fam_id_series.value_counts().index.values.tolist()  # Detect all the unique family IDs
        whole_dict = {}
        for famid_from_list in family_list:  # For each family ID do a dictionary
            tmp_df = fam_df[fam_df['fam_id'] == famid_from_list]
            tmp_df = tmp_df[['role', 'samp_id']]
            famid_from_list_dict = {
                'm': tmp_df[tmp_df['role'] == 'm']['samp_id'].to_string(index=False).strip(),
                'f': tmp_df[tmp_df['role'] == 'f']['samp_id'].to_string(index=False).strip(),
                'o': tmp_df[tmp_df['role'] == 'o']['samp_id'].to_string(index=False).strip()
            }
            whole_dict[famid_from_list] = famid_from_list_dict
    else:
        whole_dict = None

    ##### PS4 df  ########
    PS4_df = pd.read_csv(open(os.path.join(acmg_db_path, "PS4.variants.{}".format(assembly)), 'r'), sep='\t',
                         dtype={"CHR": str, 'POS_hg19': int, 'SNPID': str, 'REF': str, 'ALT': str})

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

    ##### repeat dict ########

    with gzip.open(os.path.join(acmg_db_path, 'repeat_dict.{}.gz'.format(assembly)), "r") as dj:
        repeat_dict = json.load(dj)

    ##### PP2 BP1 ########

    pp2_bp1_path = os.path.join(acmg_db_path, "PP2_BP1.txt")
    pp2_bp1_df = pd.read_csv(pp2_bp1_path, sep='\t')
    pathogenic_80 = pp2_bp1_df.loc[pp2_bp1_df['Percent_Missense_Path'] >= pp2_percent]
    pathogenic_80_two = pathogenic_80.loc[pathogenic_80['Missense_Path'] >= pp2_min]

    PP2_list = list(pathogenic_80_two['Gene'])
    benign_10 = pp2_bp1_df.loc[pp2_bp1_df['Percent_Missense_Path'] <= bp1_percent]
    BP1_list = list(benign_10['Gene'])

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

    print("Done")

    tup_databases = (PVS1_list,
    rek_dict,
    PS1_dict,
    BS2_hom_het_dict ,
    rec_list,
    dom_list,
    adult_list,
    PS4_df,
    repeat_dict,
    PP2_list,
    BP1_list,
    data_pm1,
    whole_dict)

    return tup_databases


def process_data(full_stuff, ref_anno, number_of_samples, tup_database, cutoff):
    return acmg.process_data(full_stuff, ref_anno, number_of_samples, tup_database, cutoff)


check_vep_PVS1_criteria = acmg.check_vep_PVS1_criteria
check_vep_PS1_criteria = acmg.check_vep_PS1_criteria
check_vep_PS2_criteria = acmg.check_vep_PS2_criteria
check_vep_PS3 = acmg.check_vep_PS3
check_vep_PS4 = acmg.check_vep_PS4
check_vep_PM1_criteria = acmg.check_vep_PM1_criteria
check_vep_PM2 = acmg.check_vep_PM2
check_vep_PM4_and_BP3_repeat_region = acmg.check_vep_PM4_and_BP3_repeat_region
check_vep_PM5_criteria = acmg.check_vep_PM5_criteria
check_vep_PP2 = acmg.check_vep_PP2
check_vep_PP5 = acmg.check_vep_PP5
check_vep_BA1 = acmg.check_vep_BA1
check_vep_BS1 = acmg.check_vep_BS1
check_vep_BS2 = acmg.check_vep_BS2
check_vep_BS3 = acmg.check_vep_BS3
check_vep_BP1 = acmg.check_vep_BP1
check_vep_BP6 = acmg.check_vep_BP6
check_vep_BP7 = acmg.check_vep_BP7
check_vep_PP3_and_BP4_dbnsfp = acmg.check_vep_PP3_and_BP4_dbnsfp


def rename_columns(full_stuff, ref_anno):
    dict_rename = {
        'SYMBOL': "Gene.{}".format(ref_anno),
        "BIOTYPE": "Func.{}".format(ref_anno),
        "Consequence": "ExonicFunc.{}".format(ref_anno),
    }

    full_stuff.rename(columns= dict_rename, inplace=True)

    return full_stuff
