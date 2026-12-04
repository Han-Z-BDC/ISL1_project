from itertools import islice
import gzip  # Import gzip for handling gzipped files
import regex  # Import regex instead of re
import sys
from multiprocessing import Pool, cpu_count
import gc

# Motif patterns with up to 1 base pair mismatches
start_motif = "GTTTTAGAGCTAGAAATAGCA"
front_motif = "GGAAAGGACGAAACACCG"
# Fixed UMI lengths after trimming (choose conservatively)
FRONT_UMI_LEN = 5   # bases immediately upstream of front_motif
START_UMI_LEN = 5   # bases immediately downstream of start_motif
# UMI extraction patterns with mismatches
front_pattern = regex.compile(f"([ATGCNRY]{{5,8}}){front_motif}{{e<=1}}")
start_pattern = regex.compile(f"{start_motif}{{e<=1}}([ATGCNRY]{{5,9}})")

def process_chunk(chunk):
    """
    Process a chunk of the FASTQ file and extract UMIs.
    """
    results = []
    for i in range(0, len(chunk), 4):  # Each read is 4 lines
        header = chunk[i].strip()
        seq = chunk[i + 1].strip()
        plus = chunk[i + 2].strip()
        qual = chunk[i + 3].strip()
        # Detect and trim the front UMI
        front_match = front_pattern.search(seq)
        front_umi_trimmed = None
        if front_match:
            front_umi = front_match.group(1)
            if len(front_umi) >= FRONT_UMI_LEN:
                front_umi_trimmed = front_umi[-FRONT_UMI_LEN:]
        # Detect and trim the start UMI
        start_match = start_pattern.search(seq)
        start_umi_trimmed = None
        if start_match:
            start_umi = start_match.group(1)
            if len(start_umi) >= START_UMI_LEN:
                start_umi_trimmed = start_umi[:START_UMI_LEN]
        if front_umi_trimmed and start_umi_trimmed:
            # Combine both UMIs with a "+"
            combined_umi = f"{front_umi_trimmed}+{start_umi_trimmed}"
            # Insert the combined UMI into the header
            header_parts = header.split(' ', 1)
            if len(header_parts) > 1:
                new_header = f"{header_parts[0]}_{combined_umi} {header_parts[1]}\n"
            else:
                new_header = f"{header}_{combined_umi}\n"
            results.append(f"{new_header}{seq}\n{plus}\n{qual}\n")
    return results

def chunk_generator(file, chunk_size):
    """
    Generator to yield fixed-size chunks of lines from the FASTQ file.
    """
    while True:
        chunk = list(islice(file, chunk_size))
        if not chunk:
            break
        yield chunk

def open_file(file_path, mode):
    """
    Open a file with gzip or regular open based on file extension.
    """
    if file_path.endswith(".gz"):
        return gzip.open(file_path, mode)
    else:
        return open(file_path, mode)

def main(input_fastq, output_fastq, log_file, num_threads=4):
    chunk_size = 1200000  # Process 300,000 reads (4 lines per read) per chunk
    total_reads = 0
    reads_with_umi = 0
    with open_file(input_fastq, "rt") as infile, open_file(output_fastq, "wt") as outfile:
        chunks = chunk_generator(infile, chunk_size)
        with Pool(num_threads) as pool:
            for chunk_results in pool.imap(process_chunk, chunks):
                # Write results and update counts incrementally
                outfile.writelines(chunk_results)
                total_reads += len(chunk_results) // 4  # Each read has 4 lines
                reads_with_umi += len(chunk_results) // 4
                # Explicitly free memory for processed chunks
                del chunk_results
                gc.collect()
    # Write log file
    with open(log_file, "w") as log:
        log.write(f"Total reads processed: {total_reads}\n")
        log.write(f"Reads with UMI: {reads_with_umi}\n")

if __name__ == "__main__":
    input_fastq = sys.argv[1]  # Input gzipped or uncompressed FASTQ file
    output_fastq = sys.argv[2]  # Output gzipped or uncompressed FASTQ file
    log_file = sys.argv[3]  # Log file path
    num_threads = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    main(input_fastq, output_fastq, log_file, num_threads)
