import csv
from pathlib import Path

rows = list(csv.DictReader(open("./data/filtered_amr_records.csv")))
seen, accs = set(), []
for r in rows:
    a = r["phenotype-SRA_accession"].strip().strip('"')
    if a and a not in seen:
        seen.add(a); accs.append(a)

with open("./config/samples.tsv", "w") as f:
    f.write("sample\tfastq_1\tfastq_2\n")
    for a in accs:
        f.write(f"{a}\t{a}_1.fastq.gz\t{a}_2.fastq.gz\n")
