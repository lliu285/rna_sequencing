#!/usr/bin/env python3

import gzip

r1 = 'P0_R1_trimmed.fastq'
r2 = 'P0_R2_untrimmed_rc.fastq' # r2 should already be reverse complemented
CHUNK = 10000

merged_buf = []
unmerged_r1_buf = []
unmerged_r2_buf = []

merged_out = open('merged.fastq', 'w')
unmerged_r1 = open('unmerged_R1.fastq', 'w')
unmerged_r2 = open('unmerged_R2.fastq', 'w')

merged_count = 0
unmerged_count = 0

def open_fastq(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt') # need 'rt' for text mode, otherwise 'r' defaults to binary
    else:
        return open(path, 'r') # for standard, uncompressed files

def read_fastq(fh):
    while True:
        header = fh.readline().strip() # gets Read ID of sequence
        if not header:
            break
        seq = fh.readline().strip() # gets DNA sequence
        fh.readline() # skip the '+' line
        qual = fh.readline().strip() # gets quality scores
        yield header, seq, qual 

# IMPORTANT: r2 should already be reverse complemented
def find_overlap(r1, r2, min_overlap=10, max_error_rate=0.1):
    max_ov = min(len(r1), len(r2)) 

    for ov_len in range(max_ov, min_overlap-1, -1): # try overlap sizes from largest to smallest
        mismatches = 0
        max_errors = int(ov_len * max_error_rate)

        # compare base by base
        for i in range(ov_len):
            if r1[-ov_len+i] != r2[i]:
                mismatches += 1
                if mismatches > max_errors:
                    break
        
        if mismatches <= max_errors:
            return ov_len
    
    return 0

def flush(buf, fh):
    fh.write(''.join(buf)) # writes buffered reads to file
    buf.clear() # clears memory

with open_fastq(r1) as f1, open_fastq(r2) as f2:
    for (h1, s1, q1), (h2, s2, q2) in zip(read_fastq(f1), read_fastq(f2)):
        ov_len = find_overlap(s1, s2)
        if ov_len:
            merged_buf.append(f'{h1}\n{s1}{s2[ov_len:]}\n+\n{q1}{q2[ov_len:]}\n')
            merged_count += 1
        else:
            unmerged_r1_buf.append(f'{h1}\n{s1}\n+\n{q1}\n')
            unmerged_r2_buf.append(f'{h2}\n{s2}\n+\n{q2}\n')
            unmerged_count += 1

        if merged_count % CHUNK == 0:
            flush(merged_buf, merged_out)
        if unmerged_count % CHUNK == 0:
            flush(unmerged_r1_buf, unmerged_r1)
            flush(unmerged_r2_buf, unmerged_r2)

flush(merged_buf, merged_out)
flush(unmerged_r1_buf, unmerged_r1)
flush(unmerged_r2_buf, unmerged_r2)

total = merged_count + unmerged_count

print(f'Merged:   {merged_count} ({merged_count / total * 100:.1f}%)')
print(f'Unmerged: {unmerged_count} ({unmerged_count / total * 100:.1f}%)')

# Merged:   12726 (54.9%)
# Unmerged: 10450 (45.1%)

