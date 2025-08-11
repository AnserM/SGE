#!/usr/bin/env python
# coding: utf-8


import pandas as pd
import gzip
import re
import numpy as np
import os
import glob
import argparse

def remove_rows_before_chrom(vcf_file_path):
    try:
        if vcf_file_path.endswith('.gz'):
            with gzip.open(vcf_file_path, 'rt') as f:
                lines = f.readlines()
        else:
            with open(vcf_file_path, 'rt') as f:
                lines = f.readlines()
                
    except FileNotFoundError:
        print("Error: File not found.")
        return

    chrom_index = None
    for i, line in enumerate(lines):
        if line.strip().startswith('#CHROM'):
            chrom_index = i
            break

    if chrom_index is None:
        print("Error: #CHROM not found in VCF file.")
        return

    # Extract lines from #CHROM onwards
    filtered_lines = lines[chrom_index:]

    # Strip lines after the 7th tab (8th column)
    filtered_lines = [
        '\t'.join(line.strip().split('\t')[:9]) for line in filtered_lines
    ]

    columns = filtered_lines.pop(0).strip().split('\t')

    # Create a DataFrame from the filtered lines with the extracted column names
    df = pd.DataFrame([line.strip().split('\t') for line in filtered_lines], columns=columns)

    # function to split and concat columns
    def split_and_concat_columns(df, column_name, separator=','):
        split_columns = df[column_name].str.split(separator, expand=True)
        split_columns.columns = [f"{column_name}{i+1}" for i in range(split_columns.shape[1])]
        return pd.concat([df, split_columns], axis=1).drop(columns=[column_name])

    # Split and concatenate 'INFO' and 'ALT' columns
    df = split_and_concat_columns(df, 'INFO')
    df = split_and_concat_columns(df, 'ALT')

    return df


def remove_modifier_values(df):
    # Get a list of INFO columns
    info_columns = [col for col in df.columns if col.startswith("INFO")]

    # Loop through each INFO column
    for col in info_columns:
        # Replace "MODIFIER", "LOW", and values not containing ".1.Wm82.a2.v1" with missing in the INFO column
        df[col] = df[col].apply(lambda x: ",".join(["." if (x is None) or pd.isna(x) or ("MODIFIER" in v) or ("LOW" in v) or (".1.Wm82.a2.v1" not in v) else v for v in str(x).split(",")]))

    # Remove "ANN=" from the start of each value in column "INFO1"
    if "INFO1" in df.columns:
        df["INFO1"] = df["INFO1"].str.replace("^ANN=", "", regex=True)

    # Extract desired information from INFO columns
    for col in info_columns:
        df[col] = df[col].apply(lambda x: ",".join(["|".join(v.split("|")[:2]) + "|" + "".join(v.split("|")[10:11]) if "|" in v else v for v in str(x).split(",")]))

    for col in info_columns:
        df[col] = df[col].str.replace('p.', '', regex=False)   # Remove 'p.'
        #df[col] = df[col].str.replace('missense_variant|', '', regex=False)  # Remove 'missense'
        #df[col] = df[col].str.replace('stop_gained|', '', regex=False)  # Remove 'stopgained'
        df[col] = df[col].str.rstrip('|')  # Remove trailing '|'
    
    # Drop columns containing only "."
    df = df.drop(columns=[col for col in df.columns if df[col].eq(".").all()])

    return df


def replace_alt_with_info(df, output):
    # Get a list of ALT columns
    alt_columns = [col for col in df.columns if col.startswith("ALT")]

    # Get a list of INFO columns
    info_columns = [col for col in df.columns if col.startswith("INFO")]

    # Iterate over each ALT column
    for alt_col in alt_columns:
        # Iterate over each INFO column
        for info_col in info_columns:
            # Extract value before the first bar in the INFO column
            info_values = df[info_col].str.split("|").str[0]

            # Replace ALT values with corresponding INFO values
            df[alt_col] = df.apply(lambda row: row[info_col] if row[alt_col] == info_values[row.name] else row[alt_col], axis=1)

    columns_to_drop = info_columns + ['FORMAT'] + ['FILTER']
    df = df.drop(columns=columns_to_drop)

    # Move ALT columns to the 3rd position
    for alt_col in alt_columns:
        df.insert(3, alt_col, df.pop(alt_col))

    substitution_dict = {
        'Gly': 'G', 'Pro': 'P', 'Val': 'V', 'Leu': 'L', 'Met': 'M', 'Cys': 'C',
        'Phe': 'F', 'Tyr': 'Y', 'Trp': 'W', 'His': 'H', 'Lys': 'K', 'Arg': 'R',
        'Gln': 'Q', 'Asp': 'D', 'Ser': 'S', 'Thr': 'T', 'Asn': 'N', 'Ile': 'I',
        'Glu': 'E', 'Ala': 'A', 'missense_variant': 'miss', 'frameshift_variant': 'fs',
        'exon_loss_variant': 'exon_loss'
    }

    
    df.iloc[:, 3:] = df.iloc[:, 3:].replace(substitution_dict, regex=True)
    df = df.rename(columns={
        '#CHROM': 'Chromosome',
        'POS': 'Position',
        'REF': 'Ref'
    })
    df.to_csv(output, sep="\t", index=None)


def final(vcf_file_path, output):
    df = remove_rows_before_chrom(vcf_file_path)
    df = remove_modifier_values(df)
    vcf_df = replace_alt_with_info(df, output)


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 3:
        print("Usage: python integrate_files.py vcf_file_path output")
        sys.exit(1)

    vcf_file_path = sys.argv[1]
    output = sys.argv[2]
    

    final(vcf_file_path, output)