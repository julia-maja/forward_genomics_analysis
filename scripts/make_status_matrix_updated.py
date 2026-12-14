
import pandas as pd
import argparse
from pathlib import Path

# --------------------------------------------------
# 1. Define command-line arguments
# --------------------------------------------------

parser = argparse.ArgumentParser(
    description="Update gene matrix using TOGA2 loss summaries."
)

parser.add_argument(
    "--matrix",
    required=True,
    help="Path to the input gene matrix TSV file"
)

parser.add_argument(
    "--toga",
    required=True,
    help="Path to the directory containing TOGA2_* species folders"
)

parser.add_argument(
    "--output",
    default=None,
    help="Path for the output matrix (optional)"
)

args = parser.parse_args()

matrix_file = Path(args.matrix)
toga_dir = Path(args.toga)

# If no output is specified, create a new filename automatically
if args.output:
    output_file = Path(args.output)
else:
    output_file = matrix_file.with_name(
        matrix_file.stem + "_updated" + matrix_file.suffix
    )

# Column names in loss_summary.tsv
gene_column = "entry" 
status_column = "status"


# --------------------------------------------------
# 2. Read the gene matrix
# --------------------------------------------------

matrix = pd.read_csv(
    matrix_file,
    sep="\t",
    index_col=0,
    na_values=["NA"]
)

#change the column data type to string from numeric
matrix = matrix.astype('string')

# --------------------------------------------------
# 3. Iterate through each species
# --------------------------------------------------

for species in matrix.columns:

    print(f"Processing {species}...")

    # Scan ALL genes in the matrix
    all_genes = matrix.index.tolist()

    # --------------------------------------------------
    # 4. Find corresponding TOGA2 folder
    # --------------------------------------------------

    matching_folders = [
        folder for folder in toga_dir.iterdir()
        if folder.is_dir() and species in folder.name
    ]

    if not matching_folders:
        print(f"  WARNING: No folder found containing '{species}'")
        continue

    if len(matching_folders) > 1:
        print(f"  WARNING: Multiple folders found for '{species}':")
        for folder in matching_folders:
            print(f"    {folder.name}")
        

    species_folder = matching_folders[0]

    # --------------------------------------------------
    # 5. Read loss summary
    # ------ -------------------------------------------
    loss_summary = pd.read_csv(
        species_folder / "loss_summary.tsv",
        sep="\t"
    )
    
    #from the loss_summary file, change the entry column to only take the gene name
    #expected structure: transcript#gene#chain
    for index, row in loss_summary.iterrows():
        gene_id = row[gene_column]
        parts = gene_id.split("#")
      
        if len(parts) < 2:
            print(f"WARNING: Could not parse projection '{projection}' "
                    f"in {meta_file}")
            continue
      
        gene_id = parts[1]
        row[gene_column] = gene_id
    

    loss_dict = dict(zip(
        loss_summary[gene_column],
        loss_summary[status_column]
    ))

    # --------------------------------------------------
    # 6. Update matrix based on loss status
    # --------------------------------------------------

    updated_count = 0

    for gene in all_genes:

        loss_status = loss_dict.get(gene)

        if loss_status == "M":
            matrix.loc[gene, species] = "M"
            updated_count += 1

        if loss_status == "L":
            matrix.loc[gene, species] = "L"
            updated_count += 1

        if loss_status == "FI":
            matrix.loc[gene, species] = "FI"
            updated_count += 1

        if loss_status == "I":
            matrix.loc[gene, species] = "I"
            updated_count += 1

        if loss_status == "PG":
            matrix.loc[gene, species] = "PG"
            updated_count += 1

        if loss_status == "PP":
            matrix.loc[gene, species] = "PP"
            updated_count += 1

        if loss_status == "UL":
            matrix.loc[gene, species] = "UL"
            updated_count += 1

        if loss_status == "PI":
            matrix.loc[gene, species] = "PI"
            updated_count += 1
        

    print(f"  Updated {updated_count} genes")


# --------------------------------------------------
# 7. Save updated matrix
# --------------------------------------------------

matrix.to_csv(output_file, sep="\t", na_rep="NA")

print("\nDone!")
print(f"Updated matrix saved to: {output_file}")

