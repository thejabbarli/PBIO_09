# s31522_2026.py
# 2026-05-12
# Random DNA sequence generator in FASTA format
# Additional features:
# 1. Batch mode - multiple sequences with unique IDs in one multi-FASTA file
# 2. Configurable nucleotide distribution with validation
# 3. Motif searching with 1-based position reporting
# 4. Complementary and reverse complementary strands
# 5. In silico transcription (T -> U)

import random

# ──────────────────────────────────────────────
# Core functions
# ──────────────────────────────────────────────

def generate_sequence(length: int) -> str:
    """Returns a random DNA sequence of the specified length.
    Uses uniform distribution across nucleotides A, C, G, T."""
    return ''.join(random.choice('ACGT') for _ in range(length))


def calculate_stats(sequence: str) -> dict:
    """Returns a dictionary of sequence statistics.
    Keys: 'A', 'C', 'G', 'T' (float values, %),
          'GC' (float value, %)."""
    length = len(sequence)
    counts = {nuc: sequence.count(nuc) for nuc in 'ACGT'}
    stats = {nuc: round(counts[nuc] / length * 100, 2) for nuc in 'ACGT'}
    # GC content as a percentage
    stats['gc_ratio_A'] = round((counts['G'] + counts['C']) / length * 100, 2)
    return stats


def insert_name(sequence: str, name: str) -> str:
    """Inserts a name at a random position in the sequence.
    Name is written in lowercase letters so it's visually
    distinguishable from the uppercase nucleotides."""
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name.lower() + sequence[pos:]


def format_fasta(seq_id: str, description: str,
                 sequence: str, line_width: int = 80) -> str:
    """Returns a formatted FASTA record as a string.
    Header line starts with '>' and contains the ID and description
    separated by a space. Sequence is broken into lines of exactly
    line_width characters (last line may be shorter)."""
    # Build header: >ID description (description may be empty)
    header = f">{seq_id}"
    if description:
        header += f" {description}"

    # Break the sequence into fixed-width lines
    lines = [sequence[i:i + line_width]
             for i in range(0, len(sequence), line_width)]

    return header + '\n' + '\n'.join(lines)


def validate_positive_int(prompt: str,
                          min_val: int = 1,
                          max_val: int = 100_000) -> int:
    """Gets an integer from the user in a range [min_val, max_val].
    In case of an error (non-integer or out of range), repeats
    the question instead of raising an exception."""
    while True:
        user_input = input(prompt)
        try:
            value = int(user_input)
            if min_val <= value <= max_val:
                return value
            print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")
        except ValueError:
            print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")


def validate_seq_id(prompt: str) -> str:
    """Gets a sequence ID from the user.
    Validates that the ID is non-empty and contains no whitespace."""
    while True:
        seq_id = input(prompt)
        if seq_id and not any(c.isspace() for c in seq_id):
            return seq_id
        print("Error: sequence ID cannot be empty or contain whitespace.")


# ──────────────────────────────────────────────
# Additional feature 1: Batch mode
# ──────────────────────────────────────────────

def get_batch_count() -> int:
    """Asks the user how many sequences to generate.
    Returns 1 for single mode, >1 for batch mode."""
    return validate_positive_int(
        "How many sequences to generate? (1 for single): ",
        min_val=1, max_val=1000
    )


# ──────────────────────────────────────────────
# Additional feature 2: Configurable nucleotide distribution
# ──────────────────────────────────────────────

def get_nucleotide_weights() -> dict:
    """Prompts the user for custom nucleotide percentages.
    Validates that all values are non-negative and sum to 100."""
    while True:
        try:
            print("Enter the percentage for each nucleotide (must sum to 100):")
            weights = {}
            for nuc in 'ACGT':
                val = float(input(f"  {nuc} (%): "))
                if val < 0:
                    raise ValueError("Percentages must be non-negative")
                weights[nuc] = val
            total = sum(weights.values())
            if abs(total - 100) > 0.01:
                print(f"Error: percentages sum to {total}, must be 100. Try again.")
                continue
            return weights
        except ValueError:
            print("Error: please enter valid numbers. Try again.")


def generate_sequence_weighted(length: int, weights: dict) -> str:
    """Returns a random DNA sequence using weighted nucleotide probabilities.
    weights: dict with keys A, C, G, T and percentage values summing to 100."""
    nucleotides = list(weights.keys())
    probabilities = [weights[n] / 100 for n in nucleotides]
    return ''.join(random.choices(nucleotides, weights=probabilities, k=length))


# ──────────────────────────────────────────────
# Additional feature 3: Motif searching
# ──────────────────────────────────────────────

def search_motif(sequence: str, motif: str) -> list:
    """Searches for all occurrences of a motif in the sequence.
    Returns a list of 1-based positions (biological convention).
    Uses overlapping search."""
    motif = motif.upper()
    positions = []
    start = 0
    while True:
        idx = sequence.find(motif, start)
        if idx == -1:
            break
        positions.append(idx + 1)  # 1-based indexing
        start = idx + 1
    return positions


def run_motif_search(sequence: str):
    """Interactive motif search: asks the user for a motif and
    prints all positions where it occurs in the sequence."""
    motif = input("\nEnter a motif to search for (or press Enter to skip): ").strip()
    if not motif:
        return
    positions = search_motif(sequence, motif)
    if positions:
        print(f"Motif '{motif.upper()}' found at {len(positions)} position(s): "
              f"{', '.join(map(str, positions))}")
    else:
        print(f"Motif '{motif.upper()}' not found in the sequence.")


# ──────────────────────────────────────────────
# Additional feature 4: Complementary & reverse complementary
# ──────────────────────────────────────────────

def complementary_strand(sequence: str) -> str:
    """Returns the complementary DNA strand.
    Base pairing: A<->T, C<->G."""
    complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
    return ''.join(complement_map[nuc] for nuc in sequence)


def reverse_complementary_strand(sequence: str) -> str:
    """Returns the reverse complement of a DNA sequence.
    This is the complementary strand read in the 3'->5' direction."""
    return complementary_strand(sequence)[::-1]


# ──────────────────────────────────────────────
# Additional feature 5: In silico transcription
# ──────────────────────────────────────────────

def transcribe_to_mrna(sequence: str) -> str:
    """Transcribes a DNA sequence to mRNA by replacing
    thymine (T) with uracil (U)."""
    return sequence.replace('T', 'U')


# ──────────────────────────────────────────────
# Helper: printing statistics
# ──────────────────────────────────────────────

def print_stats(stats: dict, length: int):
    """Prints formatted nucleotide statistics to the console."""
    print(f"\nSequence statistics (n={length}):")
    for nuc in 'ACGT':
        print(f"  {nuc}: {stats[nuc]:.2f}%")
    print(f"  GC-content: {stats['gc_ratio_A']:.2f}%")


# ──────────────────────────────────────────────
# Main program
# ──────────────────────────────────────────────

def main():
    """Main entry point. Orchestrates user input, sequence generation,
    statistical analysis, and output in FASTA format."""

    # --- Batch mode (feature 1) ---
    num_sequences = get_batch_count()
    batch_mode = num_sequences > 1

    # --- Nucleotide distribution (feature 2) ---
    custom_dist = input("Use custom nucleotide distribution? (y/n): ").strip().lower()
    weights = None
    if custom_dist == 'y':
        weights = get_nucleotide_weights()

    # Sequence length (shared across all sequences in batch mode)
    length = validate_positive_int("Enter sequence length: ")

    # Sequence ID and description
    if batch_mode:
        base_id = validate_seq_id("Enter base sequence ID (e.g. Seq): ")
        description = input("Enter a description of the sequences: ")
    else:
        seq_id = validate_seq_id("Enter sequence ID: ")
        description = input("Enter a description of the sequence: ")

    # User name for insertion into sequence
    name = input("Enter your name: ")

    # Storage for all FASTA records and raw sequences
    all_records = []
    all_sequences = []

    for i in range(num_sequences):
        # Determine the current sequence ID
        current_id = f"{base_id}_{i + 1:03d}" if batch_mode else seq_id

        # Generate the DNA sequence
        if weights:
            sequence = generate_sequence_weighted(length, weights)
        else:
            sequence = generate_sequence(length)

        all_sequences.append(sequence)

        # Calculate and print statistics on the pure sequence
        stats = calculate_stats(sequence)
        if batch_mode:
            print(f"\n--- {current_id} ---")
        print_stats(stats, length)

        # Insert name at a random position (lowercase, visual only)
        sequence_with_name = insert_name(sequence, name)

        # Main FASTA record (with embedded name)
        all_records.append(
            format_fasta(current_id, description, sequence_with_name)
        )

        # --- Complementary & reverse complementary (feature 4) ---
        comp = complementary_strand(sequence)
        rev_comp = reverse_complementary_strand(sequence)
        all_records.append(
            format_fasta(f"{current_id}_complement",
                         "Complementary strand", comp)
        )
        all_records.append(
            format_fasta(f"{current_id}_revcomp",
                         "Reverse complement", rev_comp)
        )

        # --- In silico transcription (feature 5) ---
        mrna = transcribe_to_mrna(sequence)
        all_records.append(
            format_fasta(f"{current_id}_mRNA",
                         "In silico transcription (T->U)", mrna)
        )

    # Write all records to a single FASTA file
    if batch_mode:
        filename = f"{base_id}_batch.fasta"
    else:
        filename = f"{seq_id}.fasta"

    with open(filename, 'w') as f:
        f.write('\n'.join(all_records))
        f.write('\n# EOF_1\n')

    print(f"\nSequence saved to file: {filename}")

    # --- Motif searching (feature 3) ---
    # Search across the last generated sequence (or only sequence)
    run_motif_search(all_sequences[-1])


if __name__ == "__main__":
    main()
