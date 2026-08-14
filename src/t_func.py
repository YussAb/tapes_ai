#!usr/bin/env python3
'''Compatibility facade for TAPES helper modules.

New code should import from the focused modules directly. This module keeps the
legacy `import src.t_func as tf` call sites working while the codebase is
refactored.
'''

import pandas as pd
from numpy import ceil

from src.acmg_shared import (
    calculate_probability,
    check_PS4,
    chr_num,
    list_to_dataframe,
    or_check,
)
from src.cli_text import flags, help_message
from src.io_utils import (
    check_acmg_tag_requirement,
    check_if_data_already_processed,
    check_which_soft_used,
    counting_number_of_samples,
    decompose_vcf,
    open_csv_file,
    output_type,
    process_df_for_trio,
    process_path,
    reference_used,
    replace_dash_by_dots,
    tmp_stmp,
)
from src.reports import (
    create_cancer_dataframe,
    csv_report,
    csv_report_reanalyse,
    export_sorted_csv,
    export_to_formatted_xlsx,
    find_list_of_genes,
    gene_grouped_report,
    individual_reports,
    kegg_inverted_patway,
    pathway_analysis,
    sort_by_pathogenicity,
)

__all__ = [
    'calculate_probability',
    'check_PS4',
    'check_acmg_tag_requirement',
    'check_if_data_already_processed',
    'check_which_soft_used',
    'chr_num',
    'counting_number_of_samples',
    'create_cancer_dataframe',
    'csv_report',
    'csv_report_reanalyse',
    'decompose_vcf',
    'export_sorted_csv',
    'export_to_formatted_xlsx',
    'find_list_of_genes',
    'flags',
    'gene_grouped_report',
    'help_message',
    'individual_reports',
    'kegg_inverted_patway',
    'list_to_dataframe',
    'open_csv_file',
    'or_check',
    'output_type',
    'pathway_analysis',
    'pd',
    'ceil',
    'process_df_for_trio',
    'process_path',
    'reference_used',
    'replace_dash_by_dots',
    'sort_by_pathogenicity',
    'tmp_stmp',
]
