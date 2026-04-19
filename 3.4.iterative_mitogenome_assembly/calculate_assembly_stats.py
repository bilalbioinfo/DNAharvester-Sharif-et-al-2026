import sys
from Bio import AlignIO

def calculate_stats(aligned_fasta_path):
    # Load the aligned FASTA file
    try:
        alignment = AlignIO.read(aligned_fasta_path, "fasta")
    except Exception as e:
        print(f"Error reading alignment: {e}")
        sys.exit(1)

    # The first sequence is the True Reference
    true_record = alignment[0]
    true_seq = str(true_record.seq).upper()

    print(f"{'Sample':<15} | {'True Size':<10} | {'Assembled':<10} | {'Completeness':<12} | {'Errors':<6} | {'Accuracy':<10}")
    print("-" * 75)

    # Loop through all the other assembled sequences
    for i in range(1, len(alignment)):
        sim_record = alignment[i]
        sim_seq = str(sim_record.seq).upper()

        true_valid_bases = 0
        assembled_valid_bases = 0
        errors = 0

        # Compare column by column
        for ref_base, sim_base in zip(true_seq, sim_seq):
            # Check if the reference has a real base here
            if ref_base in ['A', 'C', 'G', 'T']:
                true_valid_bases += 1

                # Check if the assembly has a real base here
                if sim_base in ['A', 'C', 'G', 'T']:
                    assembled_valid_bases += 1

                    # If they are both real bases but don't match, it's a SNP error
                    if sim_base != ref_base:
                        errors += 1

        # Calculate percentages
        completeness = (assembled_valid_bases / true_valid_bases) * 100 if true_valid_bases > 0 else 0
        accuracy = ((assembled_valid_bases - errors) / assembled_valid_bases) * 100 if assembled_valid_bases > 0 else 0

        # Print row for the table
        sample_name = sim_record.id
        print(f"{sample_name:<15} | {true_valid_bases:<10} | {assembled_valid_bases:<10} | {completeness:>6.2f}%      | {errors:<6} | {accuracy:>6.2f}%")

if __name__ == "__main__":
    # You can pass the aligned fasta file as a command line argument
    if len(sys.argv) != 2:
        print("Usage: python calculate_assembly_stats.py aligned_assemblies.fasta")
    else:
        calculate_stats(sys.argv[1])
