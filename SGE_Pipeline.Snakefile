
import os

# ─── LOAD CONFIG ───────────────────────────────────────────────────────────────
configfile: "config/config.yaml"

# input & tool paths (tools is top‐level in your config now)
INPUT  = config["paths"]["input_dir"]
SNPEFF = config["tools"]["snpeff"]
BEAGLE = config["tools"]["beagle"]
ANNOT  = config["annotation"]
GFF    = config["gff"]

# naming convention
PREFIX = config["prefix"]
SUFFIX = config["input_suffix"]

# output dirs
OUT_GENE = config["paths"]["outputs"]["gene_ids"]
OUT_SUB  = config["paths"]["outputs"]["subset"]
OUT_IMP  = config["paths"]["outputs"]["imputed"]
OUT_SNP  = config["paths"]["outputs"]["snpeff"]
OUT_KEY  = config["paths"]["outputs"]["key"]

# ─── DISCOVER SAMPLES ───────────────────────────────────────────────────────────
def extract_samples():
    samples = []
    for fn in os.listdir(INPUT):
        if fn.startswith(PREFIX + "_") and fn.endswith(SUFFIX):
            # strip off PREFIX_ and _SUFFIX to get {name}
            samples.append(fn[len(PREFIX) + 1 : -len(SUFFIX)])
    return samples

SAMPLES = extract_samples()
if not SAMPLES:
    print(f"[WARNING] No files matching {PREFIX}_*{SUFFIX} in {INPUT}")

# ─── ALL ────────────────────────────────────────────────────────────────────────
rule all:
    input:
        expand(f"{OUT_SNP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp_Eff.vcf.gz",
               name=SAMPLES),
        expand(f"{OUT_KEY}/{PREFIX}_{{name}}_Key.csv",
               name=SAMPLES)

# ─── GENE ID EXTRACTION ─────────────────────────────────────────────────────────
rule gene_ids:
    input:
        vcf = f"{INPUT}/{PREFIX}_{{name}}{SUFFIX}"
    output:
        vcf = f"{OUT_GENE}/{PREFIX}_{{name}}_GeneIDs.vcf.gz"
    params:
        chr = lambda wc: wc.name.rsplit("_", 1)[0]
    threads: 5
    resources:
        mem_mb = 5000
    shell:
        """
        awk -v chr={params.chr} '$1==chr && $3=="gene" {{ match($9,/Name=([^;]+)/,a); print $1,$4-1,$5,a[1],$7 }}' \
            OFS='\t' {GFF} \
          > {OUT_GENE}/{params.chr}.bed

        sort -k1,1 -k2,2n {OUT_GENE}/{params.chr}.bed \
          | bgzip > {OUT_GENE}/{params.chr}.bed.gz

        tabix -p bed {OUT_GENE}/{params.chr}.bed.gz

        bcftools annotate \
          -a {OUT_GENE}/{params.chr}.bed.gz \
          -c CHROM,FROM,TO,GENE,STRAND \
          -h <(echo '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene name">' ; \
              echo '##INFO=<ID=STRAND,Number=1,Type=String,Description="Strand information">') \
          {input.vcf} -Oz -o {output.vcf}

        bcftools index -t {output.vcf}
        """

# ─── SUBSET TO PROMOTERS ───────────────────────────────────────────────────────
rule subset:
    input:
        vcf = f"{OUT_GENE}/{PREFIX}_{{name}}_GeneIDs.vcf.gz"
    output:
        vcf = f"{OUT_SUB}/{PREFIX}_{{name}}_GeneIDs_Subset.vcf.gz" 
    params:
        chrom = lambda wc: wc.name.rsplit("_", 1)[0]
    threads: 5
    resources:
        mem_mb = 5000
    shell:
        """
        awk -v chr={params.chrom} '$1==chr && $3=="gene" {{ match($9,/Name=([^;]+)/,a); print $1,$4-1,$5,$7,a[1] }}' \
            OFS='\t' {GFF} \
          | awk '{{ if ($4=="-") $3+=2000; else $2-=2000; if ($2<0) $2=0; print $1,$2,$3 }}' \
            OFS='\t' \
          | sort -k1,1 -k2,2n \
          | bedtools merge -i - \
          > {OUT_SUB}/{params.chrom}_promoters.bed

        bgzip {OUT_SUB}/{params.chrom}_promoters.bed
        tabix -p bed {OUT_SUB}/{params.chrom}_promoters.bed.gz

        bcftools view -R {OUT_SUB}/{params.chrom}_promoters.bed.gz \
            {input.vcf} -Ou \
          | bcftools annotate -x ^INFO/AC,^INFO/GENE,^INFO/STRAND \
            -Oz -o {output.vcf}

        bcftools index -t {output.vcf}
        """

# ─── IMPUTATION ────────────────────────────────────────────────────────────────
rule impute:
    input:
        vcf = f"{OUT_SUB}/{PREFIX}_{{name}}_GeneIDs_Subset.vcf.gz"
    output:
        vcf = f"{OUT_IMP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp.vcf.gz"
    threads: 20
    resources:
        mem_mb = 40000
    shell:
        """
        java -Xmx35G -jar {BEAGLE} gt={input.vcf} out={output.vcf} gp=true nthreads={threads}
        mv {output.vcf}.vcf.gz {output.vcf}
        """

# ─── SNPEFF ANNOTATION ────────────────────────────────────────────────────────
rule snpeff:
    input:
        vcf = f"{OUT_IMP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp.vcf.gz"
    output:
        temp(f"{OUT_SNP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp_Eff.vcf"),
        f"{OUT_SNP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp_Eff.vcf.gz"
    threads: 30
    resources:
        mem_mb = 80000
    shell:
        """
        java -Xmx35G -jar {SNPEFF} -v Wm82.a2.v1 {input.vcf} > {output[0]}
        bgzip {output[0]} -o {output[1]}
        bcftools index -t {output[1]}
        """

# ─── CREATE KEY CSV ───────────────────────────────────────────────────────────
rule create_key:
    input:
        vcf = f"{OUT_SNP}/{PREFIX}_{{name}}_GeneIDs_Subset_Imp_Eff.vcf.gz"
    output:
        key = f"{OUT_KEY}/{PREFIX}_{{name}}_Key.csv"
    log:
        f"logs/create_key_{{name}}.log"
    threads: 30
    resources:
        mem_mb = 1000000
    shell:
        "python scripts/create_files.py {input.vcf} {output.key}"

