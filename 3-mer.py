import itertools

# 1. Define your sequence globally first
seq = "AGGGGUGGUGUUGGGACAGCUCCGU"

def extract_3mer_frequencies(sequence):
    # Standardise to uppercase and ensure RNA 'U' base
    clean_seq = sequence.upper().replace('T', 'U')
    
    # 2. Generate all 64 possible 3-mer patterns
    bases = ['A', 'C', 'G', 'U']
    kmers_64 = {''.join(p): 0 for p in itertools.product(bases, repeat=3)}
    
    # 3. Calculate the total number of sliding windows
    total_windows = len(clean_seq) - 3 + 1
    if total_windows <= 0:
        return "Sequence is too short for 3-mer extraction."
        
    # 4. Count occurrences using a sliding window
    for i in range(total_windows):
        window = clean_seq[i:i+3]
        if window in kmers_64:
            kmers_64[window] += 1
            
    # 5. Compute normalized frequencies
    return {kmer: count / total_windows for kmer, count in kmers_64.items()}

# --- Run the function ---
frequencies = extract_3mer_frequencies(seq)

# Print results
for kmer, freq in frequencies.items():
    if freq > 0:
        print(f"{kmer}: {freq:.4f}")
