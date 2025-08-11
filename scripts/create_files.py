

#!/usr/bin/env python3
# coding: utf-8

import os
import sys
import gzip
import argparse
import pandas as pd

def remove_rows_before_chrom(vcf_file_path):
    if not os.path.isfile(vcf_file_path):
        sys.stderr.write(f"Error: File not found: {vcf_file_path}\n")
        sys.exit(1)
    try:
        if vcf_file_path.endswith(".gz"):
            with gzip.open(vcf_file_path, "rt") as f:
                lines = f.readlines()
        else:
            with open(vcf_file_path, "rt") as f:
                lines = f.readlines()
    except Exception as e:
        sys.stderr.write(f"Error reading VCF file '{vcf_file_path}': {e}\n")
        sys.exit(1)

    chrom_index = None
    for i, line in enumerate(lines):
        if line.startswith("#CHROM"):
            chrom_index = i
            break
    if chrom_index is None:
        sys.stderr.write("Error: #CHROM not found in VCF file.\n")
        sys.exit(1)

    # Keep only header + the rows after it
    filtered = lines[chrom_index:]
    # Truncate to first 9 columns
    filtered = ["\t".join(row.rstrip("\n").split("\t")[:9]) for row in filtered]
    header = filtered.pop(0).split("\t")
    data = [row.split("\t") for row in filtered]
    df = pd.DataFrame(data, columns=header)

    # helper to split INFO/ALT into INFO1, INFO2... / ALT1, ALT2...
    def split_and_concat(df, col, sep=","):
        parts = df[col].str.split(sep, expand=True)
        parts.columns = [f"{col}{i+1}" for i in range(parts.shape[1])]
        return pd.concat([df.drop(columns=[col]), parts], axis=1)

    df = split_and_concat(df, "INFO")
    df = split_and_concat(df, "ALT")
    return df

def remove_modifier_values(df):
    info_cols = [c for c in df.columns if c.startswith("INFO")]
    for col in info_cols:
        df[col] = df[col].apply(lambda x: ",".join(
            ["." if (v is None)
                  or pd.isna(v)
                  or "MODIFIER" in v
                  or "LOW" in v
                  or ".1.Wm82.a2.v1" not in v
             else v
             for v in str(x).split(",")]))
    if "INFO1" in df.columns:
        df["INFO1"] = df["INFO1"].str.replace("^ANN=", "", regex=True)

    for col in info_cols:
        df[col] = df[col].apply(lambda x: ",".join(
            ["|".join(v.split("|")[:2]) + "|" + "".join(v.split("|")[10:11])
             if "|" in v else v
             for v in str(x).split(",")]))
        df[col] = df[col].str.replace("p.", "", regex=False)
        df[col] = df[col].str.rstrip("|")

    # drop any INFO column that's entirely "."
    drop_cols = [c for c in info_cols if df[c].eq(".").all()]
    df = df.drop(columns=drop_cols)
    return df

def replace_alt_with_info(df, output_path):
    alt_cols  = [c for c in df.columns if c.startswith("ALT")]
    info_cols = [c for c in df.columns if c.startswith("INFO")]

    for alt in alt_cols:
        for info in info_cols:
            info0 = df[info].str.split("|").str[0]
            df[alt] = df.apply(
                lambda r: r[info] if r[alt] == info0[r.name] else r[alt],
                axis=1
            )

    to_drop = info_cols + ["FORMAT", "FILTER"]
    df = df.drop(columns=[c for c in to_drop if c in df.columns], errors="ignore")

    # bring all ALT columns to position 3
    for alt in alt_cols:
        df.insert(3, alt, df.pop(alt))

    subs = {
        "Gly":"G","Pro":"P","Val":"V","Leu":"L","Met":"M","Cys":"C",
        "Phe":"F","Tyr":"Y","Trp":"W","His":"H","Lys":"K","Arg":"R",
        "Gln":"Q","Asp":"D","Ser":"S","Thr":"T","Asn":"N","Ile":"I",
        "Glu":"E","Ala":"A","missense_variant":"miss",
        "frameshift_variant":"fs","exon_loss_variant":"exon_loss"
    }
    df.iloc[:, 3:] = df.iloc[:, 3:].replace(subs, regex=True)

    df = df.rename(columns={"#CHROM":"Chromosome", "POS":"Position", "REF":"Ref"})

    try:
        df.to_csv(output_path, sep="\t", index=False)
    except Exception as e:
        sys.stderr.write(f"Error writing output CSV '{output_path}': {e}\n")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description="Extract gene-effect keys from a SnpEff-annotated VCF"
    )
    parser.add_argument("vcf_input", help="VCF file (gzipped or plain)")
    parser.add_argument("csv_output", help="Output key CSV path")
    args = parser.parse_args()

    df = remove_rows_before_chrom(args.vcf_input)
    df = remove_modifier_values(df)
    replace_alt_with_info(df, args.csv_output)
    sys.exit(0)

if __name__ == "__main__":
    main()

