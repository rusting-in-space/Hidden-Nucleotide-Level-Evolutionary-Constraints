"""
Curated dataset: QC, deduplication and per-year cap (milestone 1).

Run from the project root:  python3 scripts/curate_dataset.py

Reads  data/raw/<SEG>/{cds.fasta,metadata.csv}, results/vadr/<SEG>.pass.list
Writes data/processed/<SEG>_cds.fasta, data/processed/metadata_final.tsv
"""

# %%
import csv
import os
import random


# %%
def read_cds(path):
    sequences = {}
    accession = None
    chunks = []

    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if accession is not None:
                    sequences[accession] = "".join(chunks)
                accession = line[1:].split(":")[0]
                chunks = []
            elif line:
                chunks.append(line.upper())

    if accession is not None:
        sequences[accession] = "".join(chunks)

    return sequences


# %%
def parse_year(value):
    year = value[:4]
    if len(year) == 4:
        return year
    return "NA"


# %%
def check_cds(sequence):
    problems = []

    if len(sequence) % 3 != 0:
        problems.append("not_divisible_by_3")

    # NCBI's "Ambiguous Characters = 0" filter only applies if it was set in
    # the query. Checking locally makes that visible: if this count is 0, the
    # filter did its job.
    if set(sequence) - set("ACGT"):
        problems.append("ambiguous_bases")

    if not sequence.startswith("ATG"):
        problems.append("no_start_codon")

    stop_codons = ["TAA", "TAG", "TGA"]

    if len(sequence) >= 3:
        last_codon = sequence[-3:]
        if last_codon not in stop_codons:
            problems.append("no_stop_codon")

    position = 0
    while position < len(sequence) - 3:
        codon = sequence[position:position + 3]
        if codon in stop_codons:
            problems.append("internal_stop")
            break
        position = position + 3

    return problems


# %%

# Read a VADR pass list into a set of accessions.
# A set is used rather than a list because the only question asked later is
# "is this accession in there?", which a set answers instantly.
def read_pass_list(path):
    accessions = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                accessions.add(line)
    return accessions


# %%
segments = ["HA", "NP", "NA"]

rows = []
all_sequences = {}

for segment in segments:
    sequences = read_cds("data/raw/" + segment + "/cds.fasta")

    vadr_pass = read_pass_list("results/vadr/" + segment + ".pass.list")
    vadr_failed = 0

    kept = 0
    wrong_year = 0
    missing_cds = 0

    path = "data/raw/" + segment + "/metadata.csv"
    with open(path, newline="") as f:
        reader = csv.DictReader(f)

        for row in reader:
            accession = row["Accession"]
            year = parse_year(row["Collection_Date"])

            if year not in ["2023", "2024", "2025"]:
                wrong_year += 1
                continue

            if accession not in sequences:
                missing_cds += 1
                continue

            if accession not in vadr_pass:
                vadr_failed += 1
                continue

            sequence = sequences[accession]
            record_id = accession + "|" + segment

            rows.append({
                "record_id": record_id,
                "accession": accession,
                "segment": segment,
                "collection_date": row["Collection_Date"],
                "collection_year": year,
                "isolate": row["Isolate_Strain"],
                "cds_len": len(sequence),
            })

            all_sequences[record_id] = sequence

            kept = kept + 1

    print(f"{segment} kept {kept} wrong_year {wrong_year} "
          f"missing_cds {missing_cds} vadr_failed {vadr_failed}")

print()
print("total rows", len(rows))


# %%
# Structural CDS quality check over all joined records.
problem_counts = {}
clean_ids = []

for record_id in all_sequences:
    problems = check_cds(all_sequences[record_id])

    if not problems:
        clean_ids.append(record_id)
        continue

    for problem in problems:
        if problem in problem_counts:
            problem_counts[problem] = problem_counts[problem] + 1
        else:
            problem_counts[problem] = 1

print("clean:", len(clean_ids))
print("with problems:", len(all_sequences) - len(clean_ids))
print()
for problem in sorted(problem_counts):
    print(problem, problem_counts[problem])


# %%
# Collapse records whose CDS sequence is byte-identical.
# Among duplicates, the first one encountered is kept.
seen_sequences = {}
unique_ids = []
duplicate_count = 0

for record_id in clean_ids:
    sequence = all_sequences[record_id]

    if sequence in seen_sequences:
        duplicate_count = duplicate_count + 1
        continue

    seen_sequences[sequence] = record_id
    unique_ids.append(record_id)

print("unique:", len(unique_ids))
print("duplicates removed:", duplicate_count)


# %%
# How many clean and unique sequences per segment?
clean_per_segment = {}
unique_per_segment = {}

for record_id in clean_ids:
    segment = record_id.split("|")[1]
    if segment in clean_per_segment:
        clean_per_segment[segment] = clean_per_segment[segment] + 1
    else:
        clean_per_segment[segment] = 1

for record_id in unique_ids:
    segment = record_id.split("|")[1]
    if segment in unique_per_segment:
        unique_per_segment[segment] = unique_per_segment[segment] + 1
    else:
        unique_per_segment[segment] = 1

for segment in segments:
    clean = clean_per_segment[segment]
    unique = unique_per_segment[segment]
    print(f"{segment}  clean {clean}  unique {unique}  ({unique / clean:.1%})")


# %%

# Cap the dataset at 50 records per segment per year.
#
# Records are grouped by (segment, year) and a fixed random seed is used, so
# that re-running the script selects exactly the same records every time.
#
# The seed only fixes the choice for a GIVEN pool. A fresh download from NCBI
# returns a different pool, because records collected in 2023-2025 keep being
# deposited. What makes the dataset reproducible is the accession list in
# data/raw/, not the seed.

year_by_record = {}
for row in rows:
    year_by_record[row["record_id"]] = row["collection_year"]

groups = {}
for record_id in unique_ids:
    segment = record_id.split("|")[1]
    year = year_by_record[record_id]

    key = (segment, year)
    if key in groups:
        groups[key].append(record_id)
    else:
        groups[key] = [record_id]

random.seed(20261027)

selected_ids = []

for key in sorted(groups):
    members = groups[key]
    if len(members) > 50:
        chosen = random.sample(members, 50)
    else:
        chosen = members
    selected_ids.extend(chosen)
    print(f"{key[0]} {key[1]}  available {len(members)}  selected {len(chosen)}")

print()
print(f"final dataset: {len(selected_ids)} records")


# %%

# Write the final dataset: one metadata table and one FASTA per segment.

os.makedirs("data/processed", exist_ok=True)

selected_set = set(selected_ids)

final_rows = []
for row in rows:
    if row["record_id"] in selected_set:
        final_rows.append(row)

with open("data/processed/metadata_final.tsv", "w", newline="") as f:
    fieldnames = list(final_rows[0].keys())
    writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    for row in final_rows:
        writer.writerow(row)

print(f"wrote {len(final_rows)} rows to data/processed/metadata_final.tsv")

# One FASTA per segment, because milestone 2 aligns each segment separately.
for segment in segments:
    path = "data/processed/" + segment + "_cds.fasta"
    written = 0
    with open(path, "w") as f:
        for record_id in selected_ids:
            if record_id.split("|")[1] != segment:
                continue
            sequence = all_sequences[record_id]
            f.write(">" + record_id + "\n")
            position = 0
            while position < len(sequence):
                f.write(sequence[position:position + 60] + "\n")
                position = position + 60
            written = written + 1
    print(f"wrote {written} sequences to {path}")

# %%
