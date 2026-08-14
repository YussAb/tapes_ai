#!usr/bin/env python3
'''Shared ACMG scoring utilities.'''

import sys
from math import exp, log1p, sqrt

import pandas as pd
from numpy import ceil
from scipy.stats import fisher_exact

from src.io_utils import tmp_stmp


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
